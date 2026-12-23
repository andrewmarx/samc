# The expected row sums: one entry per non-NA cell plus the extra absorbing row
# of the p matrix, each summing to 1.
expected_rowsums <- rep(1, sum(!is.na(as.vector(testlist[[1]]$res))) + 1)

test_that("samc p matrix row sums equal 1 without fidelity data", {

  # Create the samc object (no fidelity) and get the row sums of the p matrix
  samc_obj <- samc(testlist[[1]]$res, testlist[[1]]$abs, model = list(fun = function(x) 1/mean(x), dir = 8, sym = TRUE))
  rs <- Matrix::rowSums(samc_obj$p_matrix)

  # Verify equality
  expect_equal(rs, expected_rowsums, check.names = FALSE)
})

test_that("samc p matrix row sums equal 1 with fidelity data", {

  # The shared fixture is built with fidelity data, so reuse it here
  rs <- Matrix::rowSums(testlist[[1]]$samc$p_matrix)

  # Verify equality
  expect_equal(rs, expected_rowsums, check.names = FALSE)
})

test_that("samc objects built from P matrices do not share a cache", {

  # Two absorbing chains with the same structure but different transition
  # probabilities. Solving one must not affect the results of the other.
  make_p <- function(q) {
    p <- matrix(0, 3, 3)
    p[1, ] <- c(0, q, 1 - q)
    p[2, ] <- c(q, 0, 1 - q)
    p[3, 3] <- 1
    methods::as(methods::as(Matrix::Matrix(p, sparse = TRUE), "CsparseMatrix"), "generalMatrix")
  }

  samc_a = suppressMessages(samc(make_p(0.5)))
  samc_b = suppressMessages(samc(make_p(0.9)))

  expect_false(identical(samc_a@.cache, samc_b@.cache))

  # Solve a first so that a shared cache would hold its factorization
  vis_a <- visitation(samc_a, origin = 1)
  vis_b <- visitation(samc_b, origin = 1)

  expect_equal(vis_a, as.vector(solve(diag(2) - as.matrix(samc_a$q_matrix))[1, ]), tolerance = 1e-10)
  expect_equal(vis_b, as.vector(solve(diag(2) - as.matrix(samc_b$q_matrix))[1, ]), tolerance = 1e-10)
})

test_that("SpatRasters without a CRS work with the convolution and CRW paths", {

  # `terra::is.lonlat()` returns NA (with a warning) when a raster has no CRS.
  # That must not break the lonlat checks in samc().
  res = matrix(seq(1, 2, length.out = 100), 10, 10)
  abs = matrix(0.01, 10, 10)
  res_r = terra::rast(res)
  abs_r = terra::rast(abs)
  expect_true(is.na(suppressWarnings(terra::is.lonlat(res_r))))

  rw_model = list(fun = "1/mean(x)", dir = 8)
  conv_opts = list(method = "conv", threads = 1)

  conv_r = suppressWarnings(samc(res_r, abs_r, model = rw_model, options = conv_opts))
  conv_m = samc(res, abs, model = rw_model, options = conv_opts)
  expect_equal(mortality(conv_r, init = res_r, time = 5),
               mortality(conv_m, init = res, time = 5),
               tolerance = 1e-12)

  crw_model = list(name = "CRW", fun = "1/mean(x)", dir = 8, dist = "vonMises", kappa = 1)
  expect_no_error(suppressWarnings(samc(res_r, abs_r, model = crw_model)))
})

test_that("lonlat warnings still fire for the convolution and CRW paths", {

  res_r = terra::rast(matrix(seq(1, 2, length.out = 100), 10, 10),
                      extent = terra::ext(0, 10, 0, 10), crs = "EPSG:4326")
  abs_r = terra::rast(matrix(0.01, 10, 10),
                      extent = terra::ext(0, 10, 0, 10), crs = "EPSG:4326")

  collect_warnings = function(expr) {
    msgs = character(0)
    withCallingHandlers(expr, warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    msgs
  }

  conv_warnings = collect_warnings(samc(res_r, abs_r, model = list(fun = "1/mean(x)", dir = 8),
                                        options = list(method = "conv", threads = 1)))
  expect_true(any(grepl("Convolution method currently does not properly correct directions for lonlat", conv_warnings)))

  crw_warnings = collect_warnings(samc(res_r, abs_r, model = list(name = "CRW", fun = "1/mean(x)", dir = 8,
                                                                  dist = "vonMises", kappa = 1)))
  expect_true(any(grepl("CRW does not properly adjust turning angles for lonlat", crw_warnings)))
})

test_that("disconnected regions give a warning and connected inputs do not", {

  rw_model = list(fun = "1/mean(x)", dir = 8)

  res = matrix(1, 5, 5)
  abs = matrix(0.01, 5, 5)
  expect_no_warning(samc(res, abs, model = rw_model))

  # A column of NA cells splits the map into two regions
  res[, 3] = NA
  abs[, 3] = NA
  expect_warning(samc(res, abs, model = rw_model),
                 "Input contains disconnected regions")
})

test_that("P matrix construction gives a message and prints nothing", {

  p = matrix(c(0, 0.5, 0,
               0.5, 0, 0,
               0.5, 0.5, 1), 3, 3)

  expect_message(samc(p), "Some checks for manually created P matrices are still missing")
  expect_output(suppressMessages(samc(p)), NA)
})

test_that("P matrix construction rejects the conv method", {

  p = matrix(c(0, 0.5, 0,
               0.5, 0, 0,
               0.5, 0.5, 1), 3, 3)
  p_sparse = methods::as(methods::as(Matrix::Matrix(p, sparse = TRUE), "CsparseMatrix"), "generalMatrix")

  expect_error(samc(p, options = list(method = "conv")),
               "conv method is not supported for samc objects created from a P matrix")
  expect_error(samc(p_sparse, options = list(method = "conv")),
               "conv method is not supported for samc objects created from a P matrix")
})

test_that("non-square cells only give a warning when there is no CRS", {

  rw_model = list(fun = "1/mean(x)", dir = 8)
  res = matrix(seq(1, 2, length.out = 100), 10, 10)
  abs = matrix(0.01, 10, 10)
  ext = terra::ext(0, 20, 0, 10)

  res_crs = terra::rast(res, extent = ext, crs = "EPSG:32617")
  abs_crs = terra::rast(abs, extent = ext, crs = "EPSG:32617")
  expect_no_warning(samc(res_crs, abs_crs, model = rw_model))

  res_nocrs = terra::rast(res, extent = ext, crs = "")
  abs_nocrs = terra::rast(abs, extent = ext, crs = "")
  expect_warning(samc(res_nocrs, abs_nocrs, model = rw_model),
                 "Raster cells are not square")
})

test_that("negative data values give an error", {

  res = matrix(1, 5, 5)
  res[2, 2] = -1
  abs = matrix(0.01, 5, 5)

  expect_error(samc(res, abs, model = list(fun = "1/mean(x)", dir = 8)),
               "The data must not have negative values")
})

test_that("an invalid dir gives an error naming the argument", {
  res = testlist[[1]]$res
  abs = testlist[[1]]$abs
  msg = "`dir` must be set to either 4 or 8"

  models = list(
    function(dir) list(fun = "1/mean(x)", dir = dir),
    function(dir) list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = 1),
    function(dir) list(name = "SSF", fun = "x[2]", dir = dir, ssc = 1)
  )

  for (model in models) {
    expect_error(samc(res, abs, model = model(5)), msg)
    expect_error(samc(res, abs, model = model(0)), msg)
    expect_error(samc(res, abs, model = model(c(4, 8))), msg)
    expect_error(samc(res, abs, model = model(NA)), msg)
    expect_error(samc(res, abs, model = model(NA_real_)), msg)
    expect_error(samc(res, abs, model = model("8")), msg)
    expect_error(samc(res, abs, model = model(numeric(0))), msg)
    expect_error(samc(res, abs, model = model(NULL)), msg)
    expect_error(samc(res, abs, model = model(list(8))), msg)
    expect_error(samc(res, abs, model = model(TRUE)), msg)
    expect_error(samc(res, abs, model = model(matrix(8))), msg)
  }
})

test_that("missing, unknown, duplicate, and unnamed model arguments are listed in a single message", {
  res = testlist[[1]]$res
  abs = testlist[[1]]$abs

  expect_error(samc(res, abs, model = list(dir = 8, sym = TRUE)), "Missing argument in model: fun$")
  expect_error(samc(res, abs, model = list(sym = TRUE)), "Missing argument in model: fun, dir$")
  expect_error(samc(res, abs, model = list(name = "SSF", fun = "x[2]")), "Missing argument in model: dir, ssc$")
  expect_error(samc(res, abs, model = list(name = "CRW", fun = "1/mean(x)", dir = 8)),
               "Missing argument in model: dist, kappa$")

  expect_error(samc(res, abs, model = list(fun = "1/mean(x)", dir = 8, foo = 1)),
               "Unknown argument in model: foo$")
  expect_error(samc(res, abs, model = list(foo = 1, fun = "1/mean(x)", dir = 8, bar = 2)),
               "Unknown argument in model: foo, bar$")

  expect_error(samc(res, abs, model = list(fun = "1/mean(x)", dir = 8, dir = 4)),
               "Duplicate argument in model: dir$")
  expect_error(samc(res, abs, model = list(fun = "1/mean(x)", dir = 8, dir = 4, dir = 4, sym = TRUE, sym = TRUE)),
               "Duplicate argument in model: dir, sym$")

  expect_error(samc(res, abs, model = list("1/mean(x)", 8, TRUE)), "model: all elements must be named")
  expect_error(samc(res, abs, model = list(fun = "1/mean(x)", 8)), "model: all elements must be named")
})

test_that("the conv method only accepts the 1/mean(x) named function", {
  res = testlist[[1]]$res
  abs = testlist[[1]]$abs
  msg = "Convolution currently only supports the '1/mean\\(x\\)' named function"
  conv = list(method = "conv")

  expect_error(samc(res, abs, model = list(fun = function(x) 1 / mean(x), dir = 8, sym = TRUE), options = conv), msg)
  expect_no_error(suppressWarnings(samc(res, abs, model = list(fun = "1/mean(x)", dir = 8), options = conv)))
})

test_that("an invalid fun gives an error naming the argument and the supported names", {
  res = testlist[[1]]$res
  abs = testlist[[1]]$abs

  rw = function(fun) list(fun = fun, dir = 8, sym = TRUE)
  crw = function(fun) list(name = "CRW", fun = fun, dir = 8, sym = TRUE, dist = "vonMises", kappa = 1)
  ssf = function(fun) list(name = "SSF", fun = fun, dir = 8, sym = FALSE, ssc = 1)

  expect_error(samc(res, abs, model = rw("x[2]")),
               "`fun` = \"x\\[2\\]\" is not a named function supported by the RW model. Supported names: \"1/mean\\(x\\)\"$")
  expect_error(samc(res, abs, model = crw("x[2]")),
               "`fun` = \"x\\[2\\]\" is not a named function supported by the CRW model. Supported names: \"1/mean\\(x\\)\"$")
  expect_error(samc(res, abs, model = ssf("1/mean(x)")),
               "`fun` = \"1/mean\\(x\\)\" is not a named function supported by the SSF model. Supported names: \"x\\[2\\]\"$")
  expect_error(samc(res, abs, model = rw("foo")), "`fun` = \"foo\" is not a named function supported by the RW model")

  # Reported before the method check
  expect_error(samc(res, abs, model = rw("x[2]"), options = list(method = "conv")), "is not a named function supported by the RW model")

  msg = "`fun` must be a function or the name of a supported named function"
  for (model in list(rw, crw, ssf)) {
    expect_error(samc(res, abs, model = model(1)), msg)
    expect_error(samc(res, abs, model = model(NULL)), msg)
    expect_error(samc(res, abs, model = model(NA_character_)), msg)
    expect_error(samc(res, abs, model = model(c("1/mean(x)", "x[2]"))), msg)
    expect_error(samc(res, abs, model = model(list("1/mean(x)"))), msg)
  }
})


test_that("sym is optional in model lists and defaults to FALSE", {
  res = testlist[[1]]$res
  abs = testlist[[1]]$abs

  crw = list(name = "CRW", fun = "1/mean(x)", dir = 8, dist = "vonMises", kappa = 1)
  ssf = list(name = "SSF", fun = "x[2]", dir = 8, ssc = 1)

  for (m in list(crw, ssf)) {
    expect_false(samc:::.validate_model(m, "direct")$sym)
    m_sym = m
    m_sym$sym = FALSE
    a = suppressWarnings(samc(res, abs, model = m))
    b = suppressWarnings(samc(res, abs, model = m_sym))
    expect_equal(a$p_matrix, b$p_matrix, tolerance = 1e-12)
    expect_equal(survival(a), survival(b), tolerance = 1e-12)
  }

  # Missing arguments other than sym are still reported, without sym
  expect_error(samc(res, abs, model = list(name = "SSF", fun = "x[2]")), "Missing argument in model: dir, ssc$")
  expect_error(samc(res, abs, model = list(name = "CRW", fun = "1/mean(x)", dir = 8)), "Missing argument in model: dist, kappa$")

  # A supplied sym is still validated
  expect_error(samc(res, abs, model = c(ssf, sym = NA)), "`sym` must be set to either TRUE or FALSE")
  expect_error(samc(res, abs, model = c(crw, sym = "TRUE")), "`sym` must be set to either TRUE or FALSE")
})


# Cells with no possible movement: no transition values to other cells, so
# that their fidelity and absorption must sum to 1

# A 5 x 7 map with a cell surrounded by NA cells at row 3, column 5
no_move_island = function() {
  res = matrix(seq(1, 3, length.out = 35), 5, 7)
  res[2:4, 4:6] = NA
  res[3, 5] = 2
  res
}

# A 5 x 7 map where the cell at row 2, column 3 has only diagonal neighbors
no_move_diagonal = function() {
  res = matrix(seq(1, 3, length.out = 35), 5, 7)
  res[c(1, 3), 3] = NA
  res[2, c(2, 4)] = NA
  res
}

# Absorption and fidelity layers with the values of `cell` (row and column) set
no_move_layers = function(res, cell, a = 0.01, f = 0.1) {
  abs = matrix(0.02, nrow(res), ncol(res))
  fid = matrix(0.2, nrow(res), ncol(res))
  abs[is.na(res)] = NA
  fid[is.na(res)] = NA
  abs[cell[1], cell[2]] = a
  fid[cell[1], cell[2]] = f
  list(abs = abs, fid = fid)
}

# The state number of the cell at a row and column (states are the non-NA cells in row-major order)
no_move_state = function(res, cell) {
  which(which(!is.na(as.vector(t(res)))) == (cell[1] - 1) * ncol(res) + cell[2])
}

no_move_msg = function(cell) {
  paste0("The cell at row ", cell[1], ", column ", cell[2], " of the map has no possible movement")
}

test_that("a cell with no possible movement must have fidelity + absorption = 1", {
  expect_false(1 - 0.7 - 0.3 == 0) # the 0.7, 0.3 case below sums to 1 only approximately

  cases = list(list(res = no_move_island(), cell = c(3, 5), dirs = c(4, 8)),
               list(res = no_move_diagonal(), cell = c(2, 3), dirs = 4))

  for (cs in cases) {
    for (dir in cs$dirs) {
      model = list(fun = "1/mean(x)", dir = dir)

      l = no_move_layers(cs$res, cs$cell)
      expect_error(suppressWarnings(samc(cs$res, l$abs, l$fid, model = model)), no_move_msg(cs$cell), fixed = TRUE)
      expect_error(suppressWarnings(samc(cs$res, l$abs, l$fid, model = model)),
                   "but its fidelity and absorption do not sum to 1", fixed = TRUE)

      # Without fidelity data
      expect_error(suppressWarnings(samc(cs$res, l$abs, model = model)), no_move_msg(cs$cell), fixed = TRUE)

      # Absorption 1, fidelity and absorption that sum to 1 exactly, and in floating point only approximately
      for (fa in list(c(0, 1), c(0.5, 0.5), c(0.7, 0.3), c(0.9, 0.1))) {
        l = no_move_layers(cs$res, cs$cell, a = fa[2], f = fa[1])
        obj = suppressWarnings(samc(cs$res, l$abs, l$fid, model = model))

        s = no_move_state(cs$res, cs$cell)
        q = obj$q_matrix
        expect_equal(unname(Matrix::rowSums(q)[s]) + obj@data@t_abs[s], 1, tolerance = 1e-12)
        expect_equal(q[s, s], fa[1], tolerance = 1e-12)
        expect_equal(sum(abs(q[s, -s])), 0, tolerance = 1e-12)
        expect_equal(unname(Matrix::rowSums(obj$p_matrix)), rep(1, nrow(obj$p_matrix)), tolerance = 1e-12)
        expect_equal(sum(mortality(obj, origin = s)), 1, tolerance = 1e-12)
      }
    }
  }

  # With 8 directions, the diagonal neighbors are reachable
  res = no_move_diagonal()
  l = no_move_layers(res, c(2, 3))
  expect_no_error(samc(res, l$abs, l$fid, model = list(fun = "1/mean(x)", dir = 8)))
})

test_that("a transition function with no value for any edge out of a cell gives the no movement error", {
  res = matrix(seq(1, 3, length.out = 20), 4, 5)
  abs = matrix(0.02, 4, 5)
  fid = matrix(0.2, 4, 5)

  # No transition values out of cell 9 (row 2, column 4); edges into it are kept
  block9 = function(edge, layers, args) {
    v = 2 / ((layers[[1]][edge$from_cell] + layers[[1]][edge$to_cell]) * edge$distance)
    if (edge$from_cell == 9) NA else v
  }

  for (k in c(4, 8)) {
    model = .rw_model(fun = block9, kernel = k, symmetric = FALSE)
    expect_error(samc(res, abs, fid, model = model), no_move_msg(c(2, 4)), fixed = TRUE)

    abs[2, 4] = 1 - fid[2, 4]
    obj = samc(res, abs, fid, model = model)
    expect_equal(unname(Matrix::rowSums(obj$p_matrix)), rep(1, nrow(obj$p_matrix)), tolerance = 1e-12)
    expect_equal(sum(mortality(obj, origin = 9)), 1, tolerance = 1e-12)
    abs[2, 4] = 0.02
  }
})

test_that("a transition function that gives 0 for every edge out of a cell gives the no movement error", {
  res = matrix(seq(1, 3, length.out = 20), 4, 5)
  n = length(res)

  # Transition values of 0 for every move out of cell 9 (row 2, column 4); the moves into it have non-zero values, and
  # the value of a move differs from that of the reverse move
  zero9 = function(edge, layers, args) {
    v = layers[[1]][edge$from_cell] + 2 * layers[[1]][edge$to_cell]
    v[edge$from_cell == 9] = 0
    v
  }

  for (k in c(4, 8)) {
    model = .rw_model(fun = zero9, kernel = k, symmetric = FALSE, vectorized = TRUE)
    steps = if (k == 4) rbind(c(-1, 0), c(0, -1), c(0, 1), c(1, 0)) else as.matrix(expand.grid(-1:1, -1:1))[-5, ]

    abs = matrix(0.02, 4, 5)
    fid = matrix(0.2, 4, 5)
    expect_error(samc(res, abs, fid, model = model), no_move_msg(c(2, 4)), fixed = TRUE)

    # Fidelity and absorption that sum to 1 exactly, and in floating point only approximately
    for (fa in list(c(0.2, 0.8), c(0.7, 0.3))) {
      fid[2, 4] = fa[1]
      abs[2, 4] = fa[2]
      obj = samc(res, abs, fid, model = model)
      expect_false(anyNA(obj@data@f@x))

      # Reference Q, with the cells in row-major order
      v = as.vector(t(res))
      a = as.vector(t(abs))
      f = as.vector(t(fid))
      q = diag(f)
      for (s in seq_len(n)) {
        r = (s - 1) %/% 5 + 1
        cl = (s - 1) %% 5 + 1
        nb = cbind(r + steps[, 1], cl + steps[, 2])
        nb = nb[nb[, 1] >= 1 & nb[, 1] <= 4 & nb[, 2] >= 1 & nb[, 2] <= 5, , drop = FALSE]
        p = (nb[, 1] - 1) * 5 + nb[, 2]
        w = if (s == 9) rep(0, length(p)) else v[s] + 2 * v[p]
        q[s, p] = if (sum(w) == 0) 0 else (1 - f[s] - a[s]) * w / sum(w)
      }

      expect_equal(as.matrix(obj$q_matrix), q, tolerance = 1e-12, ignore_attr = TRUE)
      nmat = solve(diag(n) - q)
      expect_equal(survival(obj), rowSums(nmat), tolerance = 1e-10, ignore_attr = TRUE)
      expect_equal(mortality(obj, origin = 9), nmat[9, ] * a, tolerance = 1e-10, ignore_attr = TRUE)
      expect_equal(mortality(obj, origin = 3), nmat[3, ] * a, tolerance = 1e-10, ignore_attr = TRUE)
    }
  }
})


test_that("metrics give the same results for an init with integer values as for one with numeric values", {
  res = matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3, 6, 4, 2, 7, 3, 5, 8, 1), 4, byrow = TRUE)
  abs = res * 0 + 0.05
  fid = res * 0 + 0.1
  init_int = matrix(c(3L, 0L, 1L, 4L, 0L, 2L, 5L, 1L, 0L, 2L, 3L, 1L, 0L, 4L, 2L, 1L, 0L, 3L, 2L, 1L), 4, byrow = TRUE)
  init_num = init_int + 0
  model = list(fun = "1/mean(x)", dir = 8)

  forms = list(
    function(s, i) distribution(s, init = i, time = 3),
    function(s, i) distribution(s, init = i, dest = 5, time = 3),
    function(s, i) visitation(s, init = i, time = 3),
    function(s, i) visitation(s, init = i),
    function(s, i) visitation(s, init = i, dest = 5),
    function(s, i) mortality(s, init = i, time = 3),
    function(s, i) mortality(s, init = i, dest = 5, time = 3),
    function(s, i) mortality(s, init = i),
    function(s, i) mortality(s, init = i, dest = 5),
    function(s, i) dispersal(s, init = i, dest = 5, time = 3),
    function(s, i) dispersal(s, init = i, dest = 5),
    function(s, i) survival(s, init = i))

  # The values of a result, whatever the type of the maps
  vals = function(x) if (inherits(x, "SpatRaster")) terra::values(x) else if (is.list(x)) lapply(x, vals) else x

  rast_int = terra::rast(init_num)
  terra::values(rast_int) = as.vector(t(init_int))
  expect_true(is.integer(terra::values(rast_int)))

  s_mat = suppressWarnings(samc(res, abs, fid, model = model))
  s_rast = suppressWarnings(samc(terra::rast(res), terra::rast(abs), terra::rast(fid), model = model))

  for (solver in c("direct", "iter")) {
    s_mat$solver = solver
    s_rast$solver = solver

    for (f in forms) {
      expect_identical(vals(f(s_mat, init_int)), vals(f(s_mat, init_num)))
      expect_identical(vals(f(s_rast, rast_int)), vals(f(s_rast, terra::rast(init_num))))
      expect_identical(vals(f(s_rast, as.vector(t(init_int)))), vals(f(s_rast, as.vector(t(init_num)))))
    }
  }
})
