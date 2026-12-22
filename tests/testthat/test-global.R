# Tests for global lonlat rasters, where terra::focalValues() wraps columns
# across the antimeridian. Edges built from those values must wrap within the
# same row.

global_r = terra::rast(nrows = 6, ncols = 12, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "EPSG:4326")
terra::values(global_r) = 1

global_abs = global_r
terra::values(global_abs) = 0.01

global_nc = terra::ncol(global_r)

# Row/col steps for each direction, in .tr_vals() order
global_steps = list(
  "4" = list(dr = c(-1, 0, 0, 1), dc = c(0, -1, 1, 0)),
  "8" = list(dr = c(-1, -1, -1, 0, 0, 1, 1, 1), dc = c(-1, 0, 1, -1, 1, -1, 0, 1))
)

test_that("neighbor offsets do not wrap on non-global rasters", {
  r = terra::rast(nrows = 4, ncols = 5, crs = "local")

  expect_equal(.nb_offsets(r, 4), matrix(c(-5, -1, 1, 5), 5, 4, byrow = TRUE))
  expect_equal(.nb_offsets(r, 8), matrix(c(-6, -5, -4, -1, 1, 4, 5, 6), 5, 8, byrow = TRUE))

  regional = terra::rast(nrows = 4, ncols = 5, xmin = -20, xmax = 20, ymin = 30, ymax = 60, crs = "EPSG:4326")
  expect_equal(.nb_offsets(regional, 8), matrix(c(-6, -5, -4, -1, 1, 4, 5, 6), 5, 8, byrow = TRUE))
})

for (dir in c(4, 8)) {
  steps = global_steps[[as.character(dir)]]

  test_that(paste("neighbor offsets wrap on global lonlat rasters for dir =", dir), {
    off = .nb_offsets(global_r, dir)
    row = 3

    for (col in c(1, 2, global_nc - 1, global_nc)) {
      cell = terra::cellFromRowCol(global_r, row, col)
      expected = terra::cellFromRowCol(global_r, row + steps$dr, (col + steps$dc - 1) %% global_nc + 1)
      expect_equal(cell + off[col, ], expected)
    }
  })

  test_that(paste("global lonlat samc wraps edges at the antimeridian for dir =", dir), {
    invisible(utils::capture.output(
      samc_obj <- samc(global_r, global_abs, model = list(fun = "1/mean(x)", dir = dir))
    ))
    q = as.matrix(samc_obj$q_matrix)

    # Every cell's edges point at its wrapped neighbors, including the top and bottom rows
    nr = terra::nrow(global_r)
    for (row in c(1, 3, nr)) {
      for (col in c(1, global_nc)) {
        cell = terra::cellFromRowCol(global_r, row, col)
        nb_rows = row + steps$dr
        keep = nb_rows >= 1 & nb_rows <= nr
        nbs = terra::cellFromRowCol(global_r, nb_rows[keep], (col + steps$dc[keep] - 1) %% global_nc + 1)

        expect_setequal(which(q[cell, ] > 0), nbs)
      }
    }

    expect_equal(unname(rowSums(q)), rep(0.99, nrow(q)), tolerance = 1e-12)
    expect_true(isSymmetric(1 * (q > 0)))

    # A uniform global raster is invariant to rotation in longitude, so results
    # from a seam cell must match those from an interior cell shifted by half
    # the columns
    half = global_nc / 2
    v_seam = visitation(samc_obj, origin = terra::cellFromRowCol(global_r, 3, 1))
    v_mid = visitation(samc_obj, origin = terra::cellFromRowCol(global_r, 3, 1 + half))

    m_seam = matrix(v_seam, ncol = global_nc, byrow = TRUE)
    m_mid = matrix(v_mid, ncol = global_nc, byrow = TRUE)

    expect_equal(m_seam, m_mid[, c((half + 1):global_nc, 1:half)], tolerance = 1e-10)
  })
}

test_that("global lonlat CRW builds an edge for every wrapped RW edge", {
  invisible(utils::capture.output(
    rw <- samc(global_r, global_abs, model = list(fun = "1/mean(x)", dir = 8))
  ))

  crw = suppressWarnings(samc(global_r, global_abs,
    model = list(name = "CRW", fun = "1/mean(x)", dir = 8, dist = "vonMises", kappa = 1)))

  expect_equal(nrow(crw$q_matrix), sum(rw$q_matrix > 0))
  expect_equal(unname(Matrix::rowSums(crw$q_matrix)), rep(0.99, nrow(crw$q_matrix)), tolerance = 1e-10)
})


# Global lonlat rasters with two columns, where the W and E neighbors of a cell are the same cell (as are the NW and
# NE, and the SW and SE neighbors). The probabilities of the steps to the same cell add.

# 8 x 2 with NA cells
global_two = matrix(seq(1, 5, length.out = 16), 8, 2)
global_two[3, 1] = NA
global_two[6, 2] = NA
global_two_rast = function(m) terra::rast(m, extent = terra::ext(-180, 180, -90, 90), crs = "EPSG:4326")

# A non-symmetric function, with different values for the W and E steps to the same cell
global_two_asym = function(edge, layers, args) {
  res = layers[[1]]
  (res[edge$from_cell] + 2 * res[edge$to_cell] + edge$row_offset + 0.5 * edge$col_offset) / edge$distance
}

# Dense Q matrix from first principles: for each step from a cell to a non-NA cell (columns wrapping), the transition
# value `fun(from value, to value, row step, column step) / step length`, with the step length from terra::distance()
# between the cell centers. The probability to each cell is the sum over the steps to it.
global_two_q = function(res, abs, fid, dir, fun) {
  x = global_two_rast(res)
  nc = ncol(res)
  steps = global_steps[[as.character(dir)]]
  v = as.vector(t(res))
  a = as.vector(t(abs))
  f = as.vector(t(fid))
  cells = which(!is.na(v))
  st = integer(length(v))
  st[cells] = seq_along(cells)

  q = matrix(0, length(cells), length(cells))
  for (s in cells) {
    r = (s - 1) %/% nc + 1
    cl = (s - 1) %% nc + 1
    to = integer(0)
    tv = numeric(0)
    for (d in seq_len(dir)) {
      r2 = r + steps$dr[d]
      if (r2 < 1 || r2 > nrow(res)) next
      p = (r2 - 1) * nc + (cl + steps$dc[d] - 1) %% nc + 1
      if (is.na(v[p])) next
      len = terra::distance(terra::xyFromCell(x, s), terra::xyFromCell(x, p), lonlat = TRUE)
      to = c(to, p)
      tv = c(tv, fun(v[s], v[p], steps$dr[d], steps$dc[d]) / as.numeric(len))
    }
    for (k in seq_along(to)) q[st[s], st[to[k]]] = q[st[s], st[to[k]]] + (1 - f[s] - a[s]) * tv[k] / sum(tv)
    q[st[s], st[s]] = f[s]
  }
  q
}

global_two_funs = list(
  "1/mean(x)" = list(model = function(dir) list(fun = "1/mean(x)", dir = dir),
                     fun = function(a, b, dr, dc) 1 / mean(c(a, b))),
  "non-symmetric" = list(model = function(dir) .rw_model(fun = global_two_asym, kernel = dir, symmetric = FALSE),
                         fun = function(a, b, dr, dc) a + 2 * b + dr + 0.5 * dc)
)

for (fn in names(global_two_funs)) {
  for (dir in c(4, 8)) {
    test_that(paste0("RW on a two-column global lonlat map matches a dense solve (", fn, ", dir = ", dir, ")"), {
      mk = ifelse(is.na(global_two), NA, 1)
      abs = matrix(seq(0.01, 0.08, length.out = 16), 8, 2) * mk
      fid = matrix(seq(0.2, 0.05, length.out = 16), 8, 2) * mk

      obj = samc(global_two_rast(global_two), global_two_rast(abs), global_two_rast(fid),
                 model = global_two_funs[[fn]]$model(dir))

      # A valid matrix before any metric uses it
      valid = validObject(obj@data@f, test = TRUE)
      expect_true(valid, label = valid)
      if (isTRUE(valid)) {
        q = global_two_q(global_two, abs, fid, dir, global_two_funs[[fn]]$fun)
        expect_equal(as.matrix(obj$q_matrix), q, tolerance = 1e-12, ignore_attr = TRUE)

        f_mat = solve(diag(nrow(q)) - q)
        expect_equal(survival(obj), rowSums(f_mat), tolerance = 1e-10)
        for (o in c(1, 7, nrow(q))) {
          expect_equal(visitation(obj, origin = o), f_mat[o, ], tolerance = 1e-10)
          expect_equal(visitation(obj, dest = o), f_mat[, o], tolerance = 1e-10)
        }
      }
    })
  }
}

for (dir in c(4, 8)) {
  test_that(paste0("CRW with kappa = 0 gives the RW model's results on a two-column global lonlat map (dir = ", dir, ")"), {
    mk = ifelse(is.na(global_two), NA, 1)
    x = global_two_rast(global_two)
    abs = global_two_rast(matrix(seq(0.01, 0.08, length.out = 16), 8, 2) * mk)
    fid = global_two_rast(matrix(0.1, 8, 2) * mk)
    n = sum(!is.na(global_two))

    rw_obj = samc(x, abs, fid, model = list(name = "RW", fun = "1/mean(x)", dir = dir))
    crw_obj = suppressWarnings(samc(x, abs, fid,
      model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = 0)))

    valid = validObject(rw_obj@data@f, test = TRUE)
    expect_true(valid, label = valid)
    if (isTRUE(valid)) {
      expect_equal(survival(crw_obj), survival(rw_obj), tolerance = 1e-10)
      for (o in c(1, 6, n)) {
        expect_equal(visitation(crw_obj, origin = o), visitation(rw_obj, origin = o), tolerance = 1e-10)
        expect_equal(visitation(crw_obj, dest = o), visitation(rw_obj, dest = o), tolerance = 1e-10)
        expect_equal(mortality(crw_obj, origin = o, time = 4), mortality(rw_obj, origin = o, time = 4), tolerance = 1e-10)
        expect_equal(dispersal(crw_obj, dest = o), dispersal(rw_obj, dest = o), tolerance = 1e-10)
        expect_equal(distribution(crw_obj, origin = o, time = 6), distribution(rw_obj, origin = o, time = 6),
                     tolerance = 1e-10)
      }
    }
  })
}
