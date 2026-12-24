# Tests for the CRW turning kernel. Heading indices in `crw_map[, 2]` follow
# the direction order of the model: dir = 4 is N, W, E, S and dir = 8 is
# NW, N, NE, W, E, SW, S, SE.

crw_r = terra::rast(matrix(1, 5, 5), crs = "local")
crw_abs = terra::rast(matrix(0.01, 5, 5), crs = "local")
crw_kappa = 2

# P(next heading | current heading) for the edges leaving the centre cell,
# restricted to the 4 compass headings (N, W, E, S) and row-normalised.
crw_turn_probs = function(dir) {
  samc_obj = suppressWarnings(samc(crw_r, crw_abs,
    model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = crw_kappa)))

  compass = if (dir == 4) 1:4 else c(2, 4, 5, 7)
  crw_map = samc_obj@crw_map
  q = as.matrix(samc_obj$q_matrix)

  centre = 13
  probs = matrix(NA_real_, 4, 4, dimnames = list(c("N", "W", "E", "S"), c("N", "W", "E", "S")))
  for (i in 1:4) {
    row = q[crw_map[, 1] == centre & crw_map[, 2] == compass[i], ]
    for (j in 1:4) {
      probs[i, j] = sum(row[crw_map[, 2] == compass[j]])
    }
  }

  probs / rowSums(probs)
}

# Von Mises weights over the 4 compass headings: cos = 1 straight, 0 for a side
# turn, -1 for a reversal
crw_cos = matrix(c( 1,  0,  0, -1,
                    0,  1, -1,  0,
                    0, -1,  1,  0,
                   -1,  0,  0,  1), 4, 4, byrow = TRUE)
crw_expected = exp(crw_kappa * crw_cos)
crw_expected = crw_expected / rowSums(crw_expected)
dimnames(crw_expected) = list(c("N", "W", "E", "S"), c("N", "W", "E", "S"))

test_that("CRW turning kernel follows the von Mises distribution for dir = 4", {
  expect_equal(crw_turn_probs(4), crw_expected, tolerance = 1e-10)
})

test_that("CRW turning kernel follows the von Mises distribution for dir = 8", {
  expect_equal(crw_turn_probs(8), crw_expected, tolerance = 1e-10)
})

# P(next heading | current heading) for a walker heading N from cell 8 into the
# top-row cell 3, where heading N is unavailable. Returned over the headings
# that remain, row-normalised.
crw_edge_probs = function(dir, kappa) {
  samc_obj = suppressWarnings(samc(crw_r, crw_abs,
    model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = kappa)))

  north = if (dir == 4) 1 else 2
  nxt = if (dir == 4) c(W = 2, E = 3, S = 4) else c(W = 4, E = 5, SW = 6, S = 7, SE = 8)
  crw_map = samc_obj@crw_map
  q = as.matrix(samc_obj$q_matrix)

  row = q[crw_map[, 1] == 8 & crw_map[, 2] == north, ]
  probs = sapply(nxt, function(h) sum(row[crw_map[, 1] == 3 & crw_map[, 2] == h]))

  probs / sum(probs)
}

crw_edge_expected = function(dir, kappa) {
  cos_turn = if (dir == 4) c(W = 0, E = 0, S = -1) else c(W = 0, E = 0, SW = -sqrt(0.5), S = -1, SE = -sqrt(0.5))
  # Diagonal steps are down-weighted by their length in the transition values
  step_wt = if (dir == 4) c(1, 1, 1) else c(1, 1, sqrt(0.5), 1, sqrt(0.5))
  w = step_wt * exp(kappa * cos_turn)
  w / sum(w)
}

for (dir in c(4, 8)) {
  for (kappa in c(2, 500, 1e5, 1e6)) {
    test_that(paste0("CRW kernel is valid at the map edge (dir = ", dir, ", kappa = ", kappa, ")"), {
      expect_equal(crw_edge_probs(dir, kappa), crw_edge_expected(dir, kappa), tolerance = 1e-10)
    })
  }
}

test_that("CRW with large kappa builds a valid P matrix", {
  for (dir in c(4, 8)) {
    for (kappa in c(500, 5000, 1e5, 1e6)) {
      samc_obj = suppressWarnings(samc(crw_r, crw_abs,
        model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = kappa)))

      expect_false(anyNA(samc_obj@data@f@x))
      expect_equal(as.vector(survival(samc_obj)), rep(100, 25), tolerance = 1e-6)
    }
  }
})

# Long-term dispersal to a dest cell. The reference makes all states of the dest
# cell absorbing and solves for the probability of ever entering them. For the
# dest cell itself the value is the probability of returning to it.
crw_disp_r = terra::rast(matrix(c(3, 7, 1, 9, 4, 2, 8, 5, 6, 1, 4, 9, 2, 7, 3, 5, 1, 6, 8, 2, 9, 3, 7, 4, 6), 5, 5),
                         crs = "local")
crw_disp_fid = terra::rast(matrix(0.1, 5, 5), crs = "local")

# Per state (row of crw_map)
crw_disp_ref_states = function(samc_obj, dest) {
  q = as.matrix(samc_obj$q_matrix)
  S = samc_obj@crw_map[, 1] == dest

  h = numeric(nrow(q))
  h[!S] = solve(diag(sum(!S)) - q[!S, !S], rowSums(q[!S, S, drop = FALSE]))
  h[S] = rowSums(q[S, S, drop = FALSE]) + q[S, !S] %*% h[!S]
  h
}

# Per cell, for a walker whose heading in each cell follows samc_obj@prob_mat
crw_disp_ref = function(samc_obj, dest) {
  pv = samc_obj@prob_mat
  pv = pv[!is.na(pv)]

  as.vector(tapply(pv * crw_disp_ref_states(samc_obj, dest), samc_obj@crw_map[, 1], sum))
}

for (dir in c(4, 8)) {
  for (kappa in c(0, 2, 10)) {
    test_that(paste0("CRW long-term dispersal(samc, dest) is exact (dir = ", dir, ", kappa = ", kappa, ")"), {
      samc_obj = suppressWarnings(samc(crw_disp_r, crw_abs, crw_disp_fid,
        model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = kappa)))

      for (dest in c(1, 8, 13)) {
        ref = crw_disp_ref(samc_obj, dest)

        expect_equal(as.vector(dispersal(samc_obj, dest = dest)), ref, tolerance = 1e-10)

        # Off the dest cell, the long-term result is the limit of the time-step result
        expect_equal(dispersal(samc_obj, dest = dest, time = 20000)[-dest], ref[-dest], tolerance = 1e-10)

        expect_equal(dispersal(samc_obj, origin = 7, dest = dest), ref[7], tolerance = 1e-10)
      }

      # init is per state, with a heading mix that differs from prob_mat
      set.seed(1)
      init = runif(nrow(samc_obj@crw_map))
      expect_equal(dispersal(samc_obj, init = init, dest = 13), sum(init * crw_disp_ref_states(samc_obj, 13)),
                   tolerance = 1e-10)

      samc_obj$solver = "iter"
      expect_equal(as.vector(dispersal(samc_obj, dest = 13)), crw_disp_ref(samc_obj, 13), tolerance = 1e-6)
    })
  }
}

test_that("CRW long-term dispersal() without dest is disabled", {
  samc_obj = suppressWarnings(samc(crw_disp_r, crw_abs, crw_disp_fid,
    model = list(name = "CRW", fun = "1/mean(x)", dir = 4, dist = "vonMises", kappa = 2)))

  expect_error(dispersal(samc_obj, origin = 7), "not currently supported for CRW")
  expect_error(dispersal(samc_obj, init = rep(1, nrow(samc_obj@crw_map))), "not currently supported for CRW")
})

# With kappa = 0 every turn has the same weight, so the walk over cells is the RW model's
for (dir in c(4, 8)) {
  test_that(paste0("CRW with kappa = 0 gives the RW model's visitation (dir = ", dir, ")"), {
    rw_obj = samc(crw_disp_r, crw_abs, crw_disp_fid, model = list(name = "RW", fun = "1/mean(x)", dir = dir))
    crw_obj = suppressWarnings(samc(crw_disp_r, crw_abs, crw_disp_fid,
      model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = 0)))

    for (origin in c(1, 7, 13)) {
      expect_equal(visitation(crw_obj, origin = origin), visitation(rw_obj, origin = origin), tolerance = 1e-10)
      expect_equal(visitation(crw_obj, origin = origin, dest = 8), visitation(rw_obj, origin = origin, dest = 8),
                   tolerance = 1e-10)
      expect_equal(visitation(crw_obj, origin = origin, time = 5), visitation(rw_obj, origin = origin, time = 5),
                   tolerance = 1e-10)
    }

    expect_equal(visitation(crw_obj, dest = 8), visitation(rw_obj, dest = 8), tolerance = 1e-10)
  })
}


#
# CRW models on maps with NA cells
#

# The NA pattern of a matrix as a multiplier: NA at NA cells, 1 elsewhere
crw_na_mask = function(res) ifelse(is.na(res), NA, 1)

# Maps with NA cells and no cell without a neighbor in 4 directions: an NA block, a whole NA column that splits the map
# into two regions, and scattered NA cells (in corners, on the map edges, and in the interior)
crw_na_scatter = baselist$res
crw_na_scatter[c(1, 12, 23, 31, 39, 45, 50, 58, 64, 72)] = NA

crw_na_maps = list(mask2 = baselist$res * masklist$mask2, mask3 = baselist$res * masklist$mask3,
                   scattered = crw_na_scatter)

crw_na_model = function(dir, kappa, fun = "1/mean(x)") {
  list(name = "CRW", fun = fun, dir = dir, dist = "vonMises", kappa = kappa)
}

# The metric calls that both the RW and CRW models support, as argument lists
crw_rw_forms = function(o, d, init) {
  tv = c(2, 5)
  pt = list(list(origin = o, time = 5), list(dest = d, time = 5), list(origin = o, dest = d, time = 5),
            list(origin = o, time = tv), list(dest = d, time = tv), list(origin = o, dest = d, time = tv))
  list(
    visitation = c(list(list(origin = o), list(dest = d), list(origin = o, dest = d), list(init = init),
                        list(init = init, dest = d), list(init = init, time = 5)), pt),
    survival = list(list(), list(origin = o), list(init = init)),
    mortality = c(list(list(origin = o), list(dest = d), list(origin = o, dest = d), list(init = init),
                       list(init = init, dest = d), list(init = init, time = 5), list(init = init, dest = d, time = 5)), pt),
    dispersal = list(list(dest = d), list(origin = o, dest = d), list(init = init, dest = d), list(dest = d, time = 5),
                     list(origin = o, dest = d, time = 5), list(init = init, dest = d, time = 5), list(dest = d, time = tv),
                     list(origin = o, dest = d, time = tv)),
    distribution = c(list(list(init = init, time = 5), list(init = init, dest = d, time = 5)), pt))
}

for (nm in names(crw_na_maps)) {
  for (dir in c(4, 8)) {
    test_that(paste0("CRW with kappa = 0 gives the RW model's results on a map with NA cells (", nm, ", dir = ", dir, ")"), {
      res = crw_na_maps[[nm]]
      mk = crw_na_mask(res)
      abs = baselist$abs * mk
      fid = baselist$fid * mk
      init = baselist$init * mk
      n = sum(!is.na(res))

      rw_obj = suppressWarnings(samc(res, abs, fid, model = list(name = "RW", fun = "1/mean(x)", dir = dir)))
      crw_obj = suppressWarnings(samc(res, abs, fid, model = crw_na_model(dir, 0)))
      expect_identical(crw_obj@nodes, as.integer(n))
      expect_identical(sort(unique(crw_obj@crw_map[, 1])), seq_len(n))

      for (od in list(c(1, n), c(20, 33), c(n, 1))) {
        forms = crw_rw_forms(od[1], od[2], init)
        if (rw_obj@clumps == 1) forms$cond_passage = list(list(dest = od[2]), list(origin = od[1], dest = od[2]))

        for (fn in names(forms)) {
          for (args in forms[[fn]]) {
            expect_equal(suppressWarnings(do.call(fn, c(list(crw_obj), args))), do.call(fn, c(list(rw_obj), args)),
                         tolerance = 1e-10, label = paste(fn, paste(names(args), collapse = "+"), "origin/dest", od[1], od[2]))
          }
        }
      }
    })
  }
}

# A global lonlat map with NA cells, including cells on the map edges next to each other across the edge of the map
crw_na_global = matrix(seq(1, 5, length.out = 42), 6, 7)
crw_na_global[c(1, 6), 3] = NA
crw_na_global[2, c(1, 7)] = NA
crw_na_global[4, 4] = NA

for (dir in c(4, 8)) {
  test_that(paste0("CRW with kappa = 0 gives the RW model's results on a global lonlat map with NA cells (dir = ", dir, ")"), {
    rast = function(m) terra::rast(m, extent = terra::ext(-180, 180, -90, 90), crs = "EPSG:4326")
    mk = crw_na_mask(crw_na_global)
    x = rast(crw_na_global)
    abs = rast(matrix(seq(0.001, 0.05, length.out = 42), 6, 7) * mk)
    fid = rast(matrix(0.1, 6, 7) * mk)
    n = sum(!is.na(crw_na_global))

    rw_obj = samc(x, abs, fid, model = list(name = "RW", fun = "1/mean(x)", dir = dir))
    warns = character(0)
    crw_obj = withCallingHandlers(samc(x, abs, fid, model = crw_na_model(dir, 0)), warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    expect_true(any(grepl("does not properly adjust turning angles for lonlat", warns)))

    expect_equal(survival(crw_obj), survival(rw_obj), tolerance = 1e-10)
    for (o in c(1, 10, n)) {
      expect_equal(visitation(crw_obj, origin = o), visitation(rw_obj, origin = o), tolerance = 1e-10)
      expect_equal(visitation(crw_obj, dest = o), visitation(rw_obj, dest = o), tolerance = 1e-10)
      expect_equal(mortality(crw_obj, origin = o, time = 4), mortality(rw_obj, origin = o, time = 4), tolerance = 1e-10)
      expect_equal(dispersal(crw_obj, dest = o), dispersal(rw_obj, dest = o), tolerance = 1e-10)
      expect_equal(distribution(crw_obj, origin = o, time = 6), distribution(rw_obj, origin = o, time = 6), tolerance = 1e-10)
    }
  })
}


# Reference CRW model built from the model definition, for a map and layers given as matrices (row-major cell order)
# and a von Mises turning kernel. The states are the (cell, heading) pairs with a transition value, in cell order and
# heading order. `fun` is the transition function of the values of the two cells, divided by the step length. The
# probability from state (q, dd), which moves into cell p, to state (p, dv) is
# (1 - fid[q] - abs[q]) * tr(p, dv) * exp(kappa[q] * cos(turn from dd to dv)), normalized over the states of p; the
# probability of staying in a state is the fidelity of its cell. The exponent is shifted by the largest cosine over the
# states of p with a non-zero transition value, kappa[q] * (cos - cos_max), so that the reference is stable for any
# kappa; states with a transition value of 0 get probability 0. The cosine of the turn between headings h1 and h2 is
# (h1 . h2) / (|h1| |h2|).
crw_na_ref = function(res, abs, fid, dir, kappa, fun) {
  nr = nrow(res)
  nc = ncol(res)
  steps = if (dir == 4) {
    rbind(c(-1, 0), c(0, -1), c(0, 1), c(1, 0))
  } else {
    rbind(c(-1, -1), c(-1, 0), c(-1, 1), c(0, -1), c(0, 1), c(1, -1), c(1, 0), c(1, 1))
  }
  v = as.vector(t(res))
  a = as.vector(t(abs))
  f = as.vector(t(fid))
  k = if (is.matrix(kappa)) as.vector(t(kappa)) else rep(kappa, length(v))
  heading = cbind(steps[, 2], -steps[, 1])
  cos_turn = (heading %*% t(heading)) / tcrossprod(sqrt(rowSums(heading^2)))

  cell = integer(0)
  hd = integer(0)
  to = integer(0)
  tr = numeric(0)
  for (cl in which(!is.na(v))) {
    r = (cl - 1) %/% nc + 1
    cc = (cl - 1) %% nc + 1
    for (d in seq_len(dir)) {
      r2 = r + steps[d, 1]
      c2 = cc + steps[d, 2]
      if (r2 < 1 || r2 > nr || c2 < 1 || c2 > nc) next
      p = (r2 - 1) * nc + c2
      if (is.na(v[p])) next
      cell = c(cell, cl)
      hd = c(hd, d)
      to = c(to, p)
      tr = c(tr, fun(c(v[cl], v[p])) / sqrt(sum(steps[d, ]^2)))
    }
  }

  ns = length(cell)
  q = matrix(0, ns, ns)
  for (s in seq_len(ns)) {
    out = which(cell == to[s])
    out = out[tr[out] != 0]
    cs = cos_turn[hd[s], hd[out]]
    w = tr[out] * exp(k[cell[s]] * (cs - max(cs)))
    q[s, out] = (1 - f[cell[s]] - a[cell[s]]) * w / sum(w)
    q[s, s] = f[cell[s]]
  }

  node = match(cell, which(!is.na(v)))
  list(q = q, crw_map = cbind(node, hd), abs = a[cell], prob = tr / ave(tr, cell, FUN = sum), node = node)
}

for (nm in c("mask2", "scattered")) {
  for (dir in c(4, 8)) {
    test_that(paste0("CRW with kappa > 0 on a map with NA cells matches a reference model (", nm, ", dir = ", dir, ")"), {
      res = crw_na_maps[[nm]]
      mk = crw_na_mask(res)
      abs = baselist$abs * mk
      fid = baselist$fid * mk
      kappa_mat = matrix(seq(0, 5, length.out = 72), 9, 8) * mk
      rast = function(m) terra::rast(m, crs = "local")
      n = sum(!is.na(res))

      cases = list(list(kappa = 2, fun = "1/mean(x)", ref_fun = function(x) 1 / mean(x)),
                   list(kappa = kappa_mat, fun = "1/mean(x)", ref_fun = function(x) 1 / mean(x)),
                   list(kappa = 3, fun = function(x) 1 / (mean(x) + x[1]), ref_fun = function(x) 1 / (mean(x) + x[1])))
      for (cs in cases) {
        kappa = if (is.matrix(cs$kappa)) rast(cs$kappa) else cs$kappa
        samc_obj = suppressWarnings(samc(rast(res), rast(abs), rast(fid), model = crw_na_model(dir, kappa, cs$fun)))
        ref = crw_na_ref(res, abs, fid, dir, cs$kappa, cs$ref_fun)

        expect_identical(samc_obj@crw_map, unname(ref$crw_map) + 0L)
        expect_equal(as.matrix(samc_obj$q_matrix), ref$q, tolerance = 1e-12, ignore_attr = TRUE)
        expect_equal(samc_obj@data@t_abs, ref$abs, tolerance = 1e-15)
        pv = samc_obj@prob_mat
        expect_equal(pv[!is.na(pv)], ref$prob, tolerance = 1e-12)

        # Metrics from a dense solve
        fm = solve(diag(nrow(ref$q)) - ref$q)
        expect_equal(survival(samc_obj), as.vector(tapply(ref$prob * rowSums(fm), ref$node, sum)), tolerance = 1e-10)
        for (o in c(1, 30, n)) {
          init = ifelse(ref$node == o, ref$prob, 0)
          expect_equal(visitation(samc_obj, origin = o), as.vector(tapply(as.vector(init %*% fm), ref$node, sum)),
                       tolerance = 1e-10)
          expect_equal(mortality(samc_obj, origin = o), as.vector(tapply(as.vector(init %*% fm) * ref$abs, ref$node, sum)),
                       tolerance = 1e-10)
        }
      }
    })
  }
}

# Moves with a transition value of 0 on the straightest heading: east out of the centre of a 3 x 3 map (from 5 to 6),
# for a walker that enters the centre from the west; and a dead end (the cell with value 3) where every move but the
# reverse (west) goes into a barrier cell (value 9), with a transition value of 0, for a walker that enters it from
# the west. The kappa rasters have large values at the cells the walker enters from.
crw_zero_maps = list(
  ahead = list(res = matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9), 3, byrow = TRUE),
               fun = function(x) if (isTRUE(x[1] == 5 && x[2] == 6)) 0 else 1 / mean(x),
               kappa = matrix(c(0, 744, 2, 1e6, 1e5, 500, 1000, 0, 1e6), 3, byrow = TRUE)),
  dead_end = list(res = matrix(c(9, 9, 9, 9, 1, 2, 3, 9, 9, 9, 9, 9), 3, byrow = TRUE),
                  fun = function(x) if (isTRUE(x[2] == 9 && x[1] != 9)) 0 else 1 / mean(x),
                  kappa = matrix(c(1e6, 0, 744, 1e5, 1e5, 1e6, 0, 500, 2, 1000, 1e6, 1e5), 3, byrow = TRUE)))

crw_zero_check = function(mp, dir, kappa) {
  rast = function(m) terra::rast(m, crs = "local")
  ab = mp$res * 0 + 0.05
  fd = mp$res * 0 + 0.1
  k = if (is.matrix(kappa)) rast(kappa) else kappa
  samc_obj = suppressWarnings(samc(rast(mp$res), rast(ab), rast(fd), model = crw_na_model(dir, k, mp$fun)))
  ref = crw_na_ref(mp$res, ab, fd, dir, kappa, mp$fun)
  lab = paste0("kappa = ", if (is.matrix(kappa)) "raster" else kappa)

  expect_false(anyNA(samc_obj@data@f@x), label = lab)
  expect_identical(samc_obj@crw_map, unname(ref$crw_map) + 0L)
  expect_lt(max(abs(as.matrix(samc_obj$q_matrix) - ref$q)), 1e-12, label = lab)
  expect_equal(Matrix::rowSums(samc_obj@data@f), samc_obj@data@t_abs, tolerance = 1e-14, label = lab)

  surv = survival(samc_obj)
  expect_true(all(is.finite(surv)), label = lab)
  fm = solve(diag(nrow(ref$q)) - ref$q)
  expect_equal(surv, as.vector(tapply(ref$prob * rowSums(fm), ref$node, sum)), tolerance = 1e-8, label = lab)
}

for (nm in names(crw_zero_maps)) {
  for (dir in c(4, 8)) {
    test_that(paste0("CRW with a transition value of 0 on the straightest move matches a reference model for large kappa (",
                     nm, ", dir = ", dir, ")"), {
      for (kappa in c(2, 500, 744, 1000, 1e5, 1e6)) crw_zero_check(crw_zero_maps[[nm]], dir, kappa)
    })

    test_that(paste0("CRW with a transition value of 0 on the straightest move matches a reference model for a kappa ",
                     "raster with large values (", nm, ", dir = ", dir, ")"), {
      crw_zero_check(crw_zero_maps[[nm]], dir, crw_zero_maps[[nm]]$kappa)
    })
  }
}


# The cell and heading given as an origin matrix, on maps where NA cells come before the cell, is the same as an
# init with all of it in that state
test_that("CRW origin as a (cell, heading) matrix on a map with NA cells", {
  r3 = terra::rast(matrix(c(NA, 2:9), 3, byrow = TRUE), crs = "local")
  maps = list(list(res = r3, dir = 8, nodes = 4), list(res = r3, dir = 4, nodes = c(1, 4, 8)),
              list(res = terra::rast(crw_na_maps$mask2, crs = "local"), dir = 8, nodes = c(25, 40, 56)),
              list(res = terra::rast(crw_na_maps$scattered, crs = "local"), dir = 4, nodes = c(9, 35, 62)))

  for (mp in maps) {
    abs = mp$res * 0 + 0.05
    fid = mp$res * 0 + 0.1
    samc_obj = suppressWarnings(samc(mp$res, abs, fid, model = crw_na_model(mp$dir, 2)))

    for (node in mp$nodes) {
      for (s in which(samc_obj@crw_map[, 1] == node)) {
        origin = matrix(samc_obj@crw_map[s, ], 1)
        init = numeric(nrow(samc_obj@crw_map))
        init[s] = 1

        lab = paste("node", node, "heading", origin[1, 2])
        expect_equal(visitation(samc_obj, origin = origin), visitation(samc_obj, init = init), label = lab)
        expect_equal(visitation(samc_obj, origin = origin, time = 3), visitation(samc_obj, init = init, time = 3), label = lab)
        expect_equal(survival(samc_obj, origin = origin), survival(samc_obj, init = init), label = lab)
        expect_equal(mortality(samc_obj, origin = origin), mortality(samc_obj, init = init), label = lab)
        expect_equal(distribution(samc_obj, origin = origin, time = 3), distribution(samc_obj, init = init, time = 3),
                     label = lab)
      }
    }
  }

  # The heading N from the cell at row 2, column 2 of the 3 x 3 map, the fourth non-NA cell, is the move into the
  # cell at row 1, column 2
  samc_obj = suppressWarnings(samc(r3, r3 * 0 + 0.05, model = crw_na_model(8, 0)))
  vis = visitation(samc_obj, origin = matrix(c(4, 2), 1))
  expect_equal(vis, visitation(samc_obj, init = as.numeric(samc_obj@crw_map[, 1] == 4 & samc_obj@crw_map[, 2] == 2)))
  expect_gt(vis[1], vis[2])
})


test_that("map(), init rasters and locate() line up with the non-NA cells of a CRW model", {
  for (dir in c(4, 8)) {
    res = crw_na_maps$scattered
    mk = crw_na_mask(res)
    rast = function(m) terra::rast(m, crs = "local")
    x = rast(res)
    abs = rast(baselist$abs * mk)
    fid = rast(baselist$fid * mk)
    init = rast(baselist$init * mk + 0.1 * mk)
    rw_obj = samc(x, abs, fid, model = list(name = "RW", fun = "1/mean(x)", dir = dir))
    crw0 = suppressWarnings(samc(x, abs, fid, model = crw_na_model(dir, 0)))
    crw2 = suppressWarnings(samc(x, abs, fid, model = crw_na_model(dir, 2)))

    for (crw_obj in list(crw0, crw2)) {
      surv = survival(crw_obj)
      expect_length(surv, crw_obj@nodes)
      surv_map = map(crw_obj, surv)
      expect_identical(is.na(terra::values(surv_map)), is.na(terra::values(x)))
      expect_equal(terra::values(surv_map, mat = FALSE)[!is.na(as.vector(t(res)))], surv)

      expect_identical(terra::values(locate(crw_obj)), terra::values(locate(rw_obj)))

      # Cells after NA cells: the node number is the number of non-NA cells up to the cell in cell order
      for (rc in list(c(2, 2), c(5, 4), c(9, 7), c(9, 1))) {
        xy = terra::xyFromCell(x, terra::cellFromRowCol(x, rc[1], rc[2]))
        expect_equal(locate(crw_obj, xy), sum(!is.na(as.vector(t(res)))[seq_len((rc[1] - 1) * 8 + rc[2])]))
      }

      # An init raster is the sum of the origins of its cells, weighted by the init values
      iv = terra::values(init, mat = FALSE)[!is.na(as.vector(t(res)))]
      vis = Reduce(`+`, lapply(seq_len(crw_obj@nodes), function(o) iv[o] * visitation(crw_obj, origin = o)))
      expect_equal(visitation(crw_obj, init = init), vis, tolerance = 1e-10)
      expect_equal(survival(crw_obj, init = init), sum(iv * survival(crw_obj)), tolerance = 1e-10)
      expect_equal(terra::values(map(crw_obj, visitation(crw_obj, init = init)), mat = FALSE)[!is.na(as.vector(t(res)))], vis,
                   tolerance = 1e-10)
    }

    expect_equal(terra::values(map(crw0, survival(crw0))), terra::values(map(rw_obj, survival(rw_obj))), tolerance = 1e-10)
    expect_equal(visitation(crw0, init = init), visitation(rw_obj, init = init), tolerance = 1e-10)
  }
})


# CRW models do not support cells with no possible movement, whatever their fidelity and absorption
crw_no_move_msg = function(row, col) {
  paste0("The cell at row ", row, ", column ", col, " of the map has no possible movement (the transition function ",
         "gives no non-zero values for moves to other cells, e.g. because all of its neighbors are NA). CRW models do ",
         "not currently support cells with no possible movement, whatever their fidelity and absorption.")
}

test_that("CRW gives an error for cells with no possible movement", {
  # The single cell islands of mask4, at row 3, column 6 and row 6, column 3, with fidelity + absorption below 1 and
  # equal to 1
  res = baselist$res * masklist$mask4
  mk = crw_na_mask(res)
  abs = baselist$abs * mk
  fid = baselist$fid * mk
  for (dir in c(4, 8)) {
    for (lay in list(abs, fill_abs(abs, fid, no_move_cells(res, dir)))) {
      expect_error(suppressWarnings(samc(terra::rast(res, crs = "local"), terra::rast(lay, crs = "local"),
                                         terra::rast(fid, crs = "local"), model = crw_na_model(dir, 2))),
                   crw_no_move_msg(3, 6), fixed = TRUE)
    }
  }
  # With a kappa raster
  expect_error(suppressWarnings(samc(terra::rast(res, crs = "local"), terra::rast(abs, crs = "local"),
                                     terra::rast(fid, crs = "local"),
                                     model = crw_na_model(8, terra::rast(mk, crs = "local")))),
               crw_no_move_msg(3, 6), fixed = TRUE)
  # Through the matrix method
  expect_error(suppressWarnings(samc(res, abs, fid, model = crw_na_model(8, 2))), crw_no_move_msg(3, 6), fixed = TRUE)

  # The cell at row 2, column 6 has only diagonal neighbors
  res = matrix(seq(1, 4, length.out = 54), 6, 9)
  res[c(1, 3), 6] = NA
  res[2, c(5, 7)] = NA
  mk = crw_na_mask(res)
  abs = 0.02 * mk
  fid = 0.2 * mk
  expect_error(suppressWarnings(samc(res, abs, fid, model = crw_na_model(4, 2))), crw_no_move_msg(2, 6), fixed = TRUE)
  expect_error(suppressWarnings(samc(res, fill_abs(abs, fid, no_move_cells(res, 4)), fid, model = crw_na_model(4, 2))),
               crw_no_move_msg(2, 6), fixed = TRUE)
  expect_no_error(suppressWarnings(samc(res, abs, fid, model = crw_na_model(8, 2))))

  # A function with no value for any move out of the cell at row 2, column 3, the only cell with the value 7, on maps
  # without and with NA cells
  fun = function(x) if (isTRUE(x[1] == 7)) NA else 1 / mean(x)
  for (res in list(matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE),
                   matrix(c(NA, 2, 3, 4, 5, 6, 7, 8, NA, 1, NA, 3), 3, byrow = TRUE))) {
    res[2, 3] = 7
    res[2, 2] = 5
    mk = crw_na_mask(res)
    for (dir in c(4, 8)) {
      for (fa in list(c(0.1, 0.05), c(0.1, 0.9), c(0, 1), c(1, 0))) {
        fid = 0.1 * mk
        abs = 0.05 * mk
        fid[2, 3] = fa[1]
        abs[2, 3] = fa[2]
        expect_error(suppressWarnings(samc(res, abs, fid, model = crw_na_model(dir, 2, fun))), crw_no_move_msg(2, 3),
                     fixed = TRUE)
      }
      # The RW model allows the cell when its fidelity + absorption = 1
      fid[2, 3] = 0.1
      abs[2, 3] = 0.9
      expect_no_error(samc(res, abs, fid, model = list(name = "RW", fun = fun, dir = dir)))
    }
  }

  # A function that gives 0 for every move out of the same cell, with kappa 0 and kappa > 0
  fun0 = function(x) if (isTRUE(x[1] == 7)) 0 else 1 / mean(x)
  for (res in list(matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE),
                   matrix(c(NA, 2, 3, 4, 5, 6, 7, 8, NA, 1, NA, 3), 3, byrow = TRUE))) {
    res[2, 3] = 7
    res[2, 2] = 5
    mk = crw_na_mask(res)
    for (dir in c(4, 8)) {
      for (kappa in c(0, 2)) {
        for (fa in list(c(0.1, 0.05), c(0.1, 0.9))) {
          fid = 0.1 * mk
          abs = 0.05 * mk
          fid[2, 3] = fa[1]
          abs[2, 3] = fa[2]
          expect_error(suppressWarnings(samc(res, abs, fid, model = crw_na_model(dir, kappa, fun0))),
                       crw_no_move_msg(2, 3), fixed = TRUE)
        }
      }
      # The RW model allows the cell when its fidelity + absorption = 1
      obj = suppressWarnings(samc(res, abs, fid, model = list(name = "RW", fun = fun0, dir = dir)))
      expect_false(anyNA(obj@data@f@x))
    }
  }
})


test_that("cond_passage() gives 0 from the destination to itself for CRW models", {
  res = matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE)
  abs = res * 0 + 0.05
  fid = res * 0 + 0.1

  for (dir in c(4, 8)) {
    for (kappa in c(0, 2)) {
      crw = suppressWarnings(samc(res, abs, fid, model = crw_na_model(dir, kappa)))

      r = cond_passage(crw, dest = 6)
      expect_identical(unname(r[6]), 0)
      expect_true(all(r[-6] >= 1))
      expect_identical(cond_passage(crw, origin = 6, dest = 6), 0)
      expect_identical(cond_passage(crw, origin = c(6, 2), dest = c(6, 6)), c(0, unname(r[2])))

      # Each heading of the destination cell as the origin
      states = crw@crw_map[crw@crw_map[, 1] == 6, , drop = FALSE]
      for (i in seq_len(nrow(states))) {
        expect_identical(cond_passage(crw, origin = states[i, , drop = FALSE], dest = 6), 0)
      }
    }
  }
})


# The error for a row of a (cell, heading) origin matrix whose cell has no state for its heading
crw_heading_msg = function(row, cell, heading) {
  paste0("Row ", row, " of the (cell, heading) matrix is not a valid CRW state: cell ", cell, " has no state for heading ", heading,
         " (the transition function gives no value for the move from the cell in that heading, e.g. because it leaves ",
         "the map or enters an NA cell)")
}

# The metric calls that take a (cell, heading) origin matrix, as functions of the samc object, origin and dest
crw_heading_forms = list(
  "visitation(origin)" = function(s, o, d) visitation(s, origin = o),
  "visitation(origin, time)" = function(s, o, d) visitation(s, origin = o, time = 3),
  "visitation(origin, dest, time)" = function(s, o, d) visitation(s, origin = o, dest = d, time = 3),
  "survival(origin)" = function(s, o, d) survival(s, origin = o),
  "mortality(origin)" = function(s, o, d) mortality(s, origin = o),
  "mortality(origin, time)" = function(s, o, d) mortality(s, origin = o, time = 3),
  "mortality(origin, dest, time)" = function(s, o, d) mortality(s, origin = o, dest = d, time = 3),
  "dispersal(origin, dest, time)" = function(s, o, d) dispersal(s, origin = o, dest = d, time = 3),
  "distribution(origin, time)" = function(s, o, d) distribution(s, origin = o, time = 3),
  "distribution(origin, dest, time)" = function(s, o, d) distribution(s, origin = o, dest = d, time = 3),
  "cond_passage(origin, dest)" = function(s, o, d) cond_passage(s, origin = o, dest = rep(d, nrow(o))))

# The same metric calls with an init that has all of it in one state
crw_heading_init_forms = list(
  "visitation(origin)" = function(s, i, d) visitation(s, init = i),
  "visitation(origin, time)" = function(s, i, d) visitation(s, init = i, time = 3),
  "visitation(origin, dest, time)" = function(s, i, d) visitation(s, init = i, time = 3)[d],
  "survival(origin)" = function(s, i, d) survival(s, init = i),
  "mortality(origin)" = function(s, i, d) mortality(s, init = i),
  "mortality(origin, time)" = function(s, i, d) mortality(s, init = i, time = 3),
  "mortality(origin, dest, time)" = function(s, i, d) mortality(s, init = i, dest = d, time = 3),
  "dispersal(origin, dest, time)" = function(s, i, d) dispersal(s, init = i, dest = d, time = 3),
  "distribution(origin, time)" = function(s, i, d) distribution(s, init = i, time = 3),
  "distribution(origin, dest, time)" = function(s, i, d) distribution(s, init = i, dest = d, time = 3))

test_that("CRW origin matrix rows with no state for their heading give an error", {
  # 3 x 4 maps (raster cells in row order) without and with an NA cell at row 2, column 2. Headings: N, W, E, S for
  # dir = 4; NW, N, NE, W, E, SW, S, SE for dir = 8. On the map with the NA cell, location 6 is the cell at row 2,
  # column 3 and location 11 the cell at row 3, column 4.
  m = matrix(seq(1, 3, length.out = 12), 3, 4, byrow = TRUE)
  m_na = m
  m_na[2, 2] = NA
  cases = list(
    list(m = m, dir = 4, valid = rbind(c(6, 1), c(3, 4)),
         bad = list(c(2, 1), c(5, 2), c(12, 4))), # off the top, left and bottom edges
    list(m = m, dir = 8, valid = rbind(c(6, 2), c(3, 7)),
         bad = list(c(2, 2), c(5, 4), c(12, 8), c(4, 3))), # off the top, left, bottom and top right edges
    list(m = m_na, dir = 4, valid = rbind(c(6, 1), c(3, 4)),
         bad = list(c(6, 2), c(2, 4), c(11, 3))), # W and S into the NA cell, off the right edge
    list(m = m_na, dir = 8, valid = rbind(c(6, 2), c(3, 7)),
         bad = list(c(1, 8), c(6, 4), c(2, 7), c(11, 5)))) # SE, W and S into the NA cell, off the right edge

  for (cs in cases) {
    mk = crw_na_mask(cs$m)
    r = function(v) terra::rast(v, crs = "local")
    s = suppressWarnings(samc(r(cs$m), r(0.05 * mk), r(0.1 * mk), model = crw_na_model(cs$dir, 2)))
    d = 4

    for (b in cs$bad) {
      lab = paste("dir", cs$dir, "NA", anyNA(cs$m), "cell", b[1], "heading", b[2])
      expect_false(any(s@crw_map[, 1] == b[1] & s@crw_map[, 2] == b[2]), label = lab)
      for (fn in names(crw_heading_forms)) {
        expect_error(crw_heading_forms[[fn]](s, matrix(b, 1), d), crw_heading_msg(1, b[1], b[2]), fixed = TRUE,
                     label = paste(fn, lab))
      }

      # After valid rows, and before another invalid row
      o = rbind(cs$valid, b, cs$bad[[1]])
      expect_error(cond_passage(s, origin = o, dest = rep(d, nrow(o))), crw_heading_msg(3, b[1], b[2]), fixed = TRUE,
                   label = lab)
    }

    # The valid rows are states
    for (fn in names(crw_heading_forms)) expect_no_error(crw_heading_forms[[fn]](s, cs$valid[1, , drop = FALSE], d))
    expect_length(cond_passage(s, origin = cs$valid, dest = c(d, d)), 2)
  }
})

test_that("CRW origin matrix rows across the first/last column edge of a global lonlat map are states", {
  x = terra::rast(matrix(seq(1, 5, length.out = 24), 4, 6), extent = terra::ext(-180, 180, -90, 90), crs = "EPSG:4326")
  d = 10

  # The cells at row 2, column 1 (cell 7) and row 3, column 6 (cell 18), heading W (and NW) and E across the edge
  for (cs in list(list(dir = 4, edge = list(c(7, 2), c(18, 3)), north = 1),
                  list(dir = 8, edge = list(c(7, 4), c(7, 1), c(18, 5)), north = 2))) {
    s = suppressWarnings(samc(x, x * 0 + 0.05, x * 0 + 0.1, model = crw_na_model(cs$dir, 2)))

    for (e in cs$edge) {
      lab = paste("dir", cs$dir, "cell", e[1], "heading", e[2])
      st = which(s@crw_map[, 1] == e[1] & s@crw_map[, 2] == e[2])
      expect_length(st, 1)
      init = numeric(nrow(s@crw_map))
      init[st] = 1

      for (fn in names(crw_heading_init_forms)) {
        expect_equal(crw_heading_forms[[fn]](s, matrix(e, 1), d), crw_heading_init_forms[[fn]](s, init, d),
                     label = paste(fn, lab))
      }
      expect_gte(cond_passage(s, origin = matrix(e, 1), dest = d), 1)
    }

    # Rows do not wrap: heading N from the top row is not a state
    expect_error(visitation(s, origin = matrix(c(2, cs$north), 1)), crw_heading_msg(1, 2, cs$north), fixed = TRUE)
    o = rbind(cs$edge[[1]], c(2, cs$north))
    expect_error(cond_passage(s, origin = o, dest = c(d, d)), crw_heading_msg(2, 2, cs$north), fixed = TRUE)
  }
})


test_that("cond_passage() gives the results for a (cell, heading) origin matrix in row order", {
  for (res in list(matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE),
                   matrix(c(NA, 2, 3, 4, 5, 6, 7, 8, 9, 1, NA, 3), 3, byrow = TRUE))) {
    mk = crw_na_mask(res)

    for (dir in c(4, 8)) {
      for (kappa in c(0, 2)) {
        crw = suppressWarnings(samc(res, 0.05 * mk, 0.1 * mk, model = crw_na_model(dir, kappa)))
        states = crw@crw_map

        # States from across the map in decreasing order, with a repeated row, and two destinations that are not grouped
        rows = rev(round(seq(1, nrow(states), length.out = 6)))
        rows = c(rows, rows[2])
        dest = c(6, 6, 2, 6, 2, 2, 6)

        single = numeric(length(rows))
        for (i in seq_along(rows)) {
          single[i] = cond_passage(crw, origin = states[rows[i], , drop = FALSE], dest = dest[i])
        }
        expect_true(length(unique(round(single, 8))) >= 4)

        expect_equal(cond_passage(crw, origin = states[rows, ], dest = dest), single, tolerance = 1e-12)
        expect_equal(cond_passage(crw, origin = states[rev(rows), ], dest = rev(dest)), rev(single), tolerance = 1e-12)
      }
    }
  }
})

# cond_passage() from each CRW state, from the chain conditioned on reaching the dest cell (Doob h-transform) on the
# CRW state space. With S the states of the dest cell and T the other states, the probability of reaching S solves
# (I - Q_TT) h_T = Q_TS 1 (crw_disp_ref_states()), with h_S = 1. The conditioned chain moves from i in T to j with
# probability Q_ij h_j / h_i, and its mean number of steps to reach S solves (I - Qc_TT) t_T = 1, with t_S = 0.
crw_cond_ref_states = function(samc_obj, dest) {
  q = as.matrix(samc_obj$q_matrix)
  S = samc_obj@crw_map[, 1] == dest
  h = crw_disp_ref_states(samc_obj, dest)
  h[S] = 1

  qc = q[!S, !S] * outer(1 / h[!S], h[!S])
  tm = numeric(nrow(q))
  tm[!S] = solve(diag(sum(!S)) - qc, rep(1, sum(!S)))
  list(h = h, t = tm)
}

# Per cell, for a walker whose heading in each cell follows samc_obj@prob_mat: the mean number of steps of the walks
# that reach the dest cell, sum(w * h * t) / sum(w * h) over the states of the cell with weights w
crw_cond_ref = function(samc_obj, dest) {
  pv = samc_obj@prob_mat
  pv = pv[!is.na(pv)]
  ref = crw_cond_ref_states(samc_obj, dest)
  cells = samc_obj@crw_map[, 1]

  as.vector(tapply(pv * ref$h * ref$t, cells, sum) / tapply(pv * ref$h, cells, sum))
}

test_that("cond_passage() for CRW models matches the chain conditioned on reaching the dest cell", {
  res = matrix(c(3, 7, 1, 9, 4, 2, 8, 5, 6, 1, 4, 9, 2, 7, 3, 5, 1, 6, 8, 2), 4, byrow = TRUE)
  res_na = res
  res_na[1, 1] = NA
  res_na[3, 4] = NA

  for (r in list(res, res_na)) {
    mk = crw_na_mask(r)
    abs = matrix(seq(0.02, 0.13, length.out = 20), 4) * mk
    fid = matrix(seq(0.2, 0.05, length.out = 20), 4, byrow = TRUE) * mk

    for (dir in c(4, 8)) {
      for (kappa in c(0, 3)) {
        crw = suppressWarnings(samc(r, abs, fid, model = crw_na_model(dir, kappa)))
        states = crw@crw_map
        n = crw@nodes
        lab = paste("dir", dir, "kappa", kappa, "NA", anyNA(r))

        d1 = 7
        d2 = n
        ref = list(crw_cond_ref_states(crw, d1), crw_cond_ref_states(crw, d2))
        ref_t = function(rows, dest) vapply(seq_along(rows), function(i) ref[[match(dest[i], c(d1, d2))]]$t[rows[i]], numeric(1))

        # All the states of one cell with the same dest; a state of the dest cell; states from across the map in
        # decreasing order with dests that are not grouped; and a repeated row with a different dest
        c0 = as.integer(names(which.max(table(states[states[, 1] != d1, 1]))))
        same_cell = which(states[, 1] == c0)
        at_dest = which(states[, 1] == d1)[1]
        base = rev(round(seq(1, nrow(states), length.out = 6)))
        rows = c(same_cell, at_dest, base, base[2])
        dest = c(rep(d1, length(same_cell)), d1, rep(c(d1, d2), 3), d1)
        i_same = seq_along(same_cell)
        i_dest = length(same_cell) + 1
        i_base = i_dest + seq_along(base)

        expected = ref_t(rows, dest)
        result = cond_passage(crw, origin = states[rows, ], dest = dest)
        expect_equal(result, expected, tolerance = 1e-9, label = lab)
        expect_true(length(unique(round(result[i_same], 8))) > 1, label = lab)
        expect_identical(result[i_dest], 0, label = lab)
        expect_true(length(unique(round(result[i_base], 8))) >= 4, label = lab)
        expect_false(isTRUE(all.equal(result[i_base[2]], result[length(rows)])), label = lab)

        expect_equal(cond_passage(crw, origin = states[rev(rows), ], dest = rev(dest)), rev(expected), tolerance = 1e-9,
                     label = lab)

        # From a cell, the headings are combined with the heading weights of the model
        ref_c = list(crw_cond_ref(crw, d1), crw_cond_ref(crw, d2))
        o = c(c0, d1, 1, n, c0, d1)
        od = c(d1, d1, d2, d2, d2, d2)
        expected_c = vapply(seq_along(o), function(i) ref_c[[match(od[i], c(d1, d2))]][o[i]], numeric(1))
        expect_equal(cond_passage(crw, origin = o, dest = od), expected_c, tolerance = 1e-9, label = lab)
        expect_identical(cond_passage(crw, origin = o[c(2, 4)], dest = od[c(2, 4)]), c(0, 0), label = lab)

        for (i in 1:2) {
          expect_equal(unname(cond_passage(crw, dest = c(d1, d2)[i])), ref_c[[i]], tolerance = 1e-9, label = lab)
        }
      }
    }
  }
})


# visitation() and mortality() from each CRW state to each cell, from F = (I - Q)^-1 on the CRW state space. The
# absorption of a state is the total absorption of its cell.
crw_dense_vis_mort = function(samc_obj) {
  q = as.matrix(samc_obj$q_matrix)
  f = solve(diag(nrow(q)) - q)
  cells = samc_obj@crw_map[, 1]

  list(visitation = t(apply(f, 1, function(x) tapply(x, cells, sum))),
       mortality = t(apply(f, 1, function(x) tapply(x * samc_obj@data@t_abs, cells, sum))))
}

test_that("visitation() and mortality() give the results for a (cell, heading) origin matrix in row order", {
  for (res in list(matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE),
                   matrix(c(NA, 2, 3, 4, 5, 6, 7, 8, 9, 1, NA, 3), 3, byrow = TRUE))) {
    mk = crw_na_mask(res)
    abs = matrix(seq(0.02, 0.13, length.out = 12), 3) * mk
    fid = matrix(seq(0.2, 0.05, length.out = 12), 3, byrow = TRUE) * mk

    for (dir in c(4, 8)) {
      for (kappa in c(0, 2)) {
        crw = suppressWarnings(samc(res, abs, fid, model = crw_na_model(dir, kappa)))
        states = crw@crw_map
        dense = crw_dense_vis_mort(crw)

        # States from across the map in decreasing order and destinations that are not grouped, including the cell of
        # the origin; a repeated row with a different destination; and all the states of one cell with the same
        # destination
        rows = rev(round(seq(1, nrow(states), length.out = 6)))
        c0 = as.integer(names(which.max(table(states[, 1]))))
        d0 = if (c0 == 2) 6 else 2
        same_cell = which(states[, 1] == c0)
        n_base = length(rows) + 1
        rows = c(rows, rows[2], same_cell)
        dest = c(6, 6, 2, states[rows[4], 1], 2, 2, 2, rep(d0, length(same_cell)))

        for (fn in c("visitation", "mortality")) {
          metric = get(fn)
          lab = paste(fn, "dir", dir, "kappa", kappa, "NA", anyNA(res))

          single = numeric(length(rows))
          for (i in seq_along(rows)) {
            single[i] = metric(crw, origin = states[rows[i], , drop = FALSE])[dest[i]]
          }
          expect_true(length(unique(round(single, 8))) >= 4, label = lab)
          expect_false(isTRUE(all.equal(single[2], single[7])), label = lab)
          expect_true(length(unique(round(single[-seq_len(n_base)], 10))) > 1, label = lab)
          expect_equal(single, dense[[fn]][cbind(rows, dest)], tolerance = 1e-10, label = lab)

          expect_equal(unname(metric(crw, origin = states[rows, ], dest = dest)), single, tolerance = 1e-12, label = lab)
          expect_equal(unname(metric(crw, origin = states[rev(rows), ], dest = rev(dest))), rev(single), tolerance = 1e-12,
                       label = lab)
          expect_equal(unname(metric(crw, origin = states[rows[3], , drop = FALSE], dest = dest[3])), single[3],
                       tolerance = 1e-12, label = lab)
        }
      }
    }
  }
})

test_that("mortality() gives the same names and absorption types for a (cell, heading) origin matrix as for a vector", {
  res = matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE)
  abs_a = matrix(seq(0.01, 0.06, length.out = 12), 3)
  abs_b = matrix(seq(0.07, 0.02, length.out = 12), 3, byrow = TRUE)
  crw = suppressWarnings(samc(res, abs_a + abs_b, res * 0 + 0.1, model = crw_na_model(8, 2)))
  crw@names = paste0("c", seq_len(crw@nodes))
  crw$abs_states = list(a = abs_a, b = abs_b)

  rows = c(30, 4, 17, 4)
  dest = c(2, 9, 2, 12)
  origin = crw@crw_map[rows, ]

  mort = mortality(crw, origin = origin, dest = dest)
  expect_named(mort, c("total", "a", "b"))
  for (n in names(mort)) {
    expect_identical(names(mort[[n]]), names(mortality(crw, origin = origin[, 1], dest = dest)[[n]]))
    expect_identical(names(mort[[n]]), crw@names[dest])
    single = vapply(seq_along(rows), function(i) mortality(crw, origin = origin[i, , drop = FALSE])[[n]][dest[i]], numeric(1))
    expect_equal(unname(mort[[n]]), single, tolerance = 1e-12, label = n)
  }
})

# The reference is crw_disp_ref_states(), a dense solve on the CRW state space. With S the states of the dest cell made
# absorbing and T the other states, the probability of ever entering S solves (I - Q_TT) h_T = Q_TS 1. From a state s in
# S, dispersal is the probability of returning to the cell, h_s = Q_sS 1 + Q_sT h_T: a step that ends in S counts as a
# return, including a step that stays in the cell (fidelity), as for the (F_jj - 1) / F_jj of RW models.
test_that("dispersal() gives the results for a (cell, heading) origin matrix in row order", {
  for (res in list(matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE),
                   matrix(c(NA, 2, 3, 4, 5, 6, 7, 8, 9, 1, NA, 3), 3, byrow = TRUE))) {
    mk = crw_na_mask(res)
    abs = matrix(seq(0.02, 0.13, length.out = 12), 3) * mk
    fid = matrix(seq(0.2, 0.05, length.out = 12), 3, byrow = TRUE) * mk

    for (dir in c(4, 8)) {
      for (kappa in c(0, 2)) {
        crw = suppressWarnings(samc(res, abs, fid, model = crw_na_model(dir, kappa)))
        states = crw@crw_map
        lab = paste("dir", dir, "kappa", kappa, "NA", anyNA(res))

        # States from across the map in decreasing order and destinations that are not grouped, including the cell of
        # the origin; a repeated row with a different destination; all the states of one cell with the same
        # destination; and all the states of that cell with the cell as the destination
        base = rev(round(seq(1, nrow(states), length.out = 6)))
        c0 = as.integer(names(which.max(table(states[, 1]))))
        d0 = if (c0 == 2) 6 else 2
        same_cell = which(states[, 1] == c0)
        rows = c(base, base[2], same_cell, same_cell)
        dest = c(6, 6, 2, states[base[4], 1], 2, 2, 2, rep(d0, length(same_cell)), rep(c0, length(same_cell)))
        i_same = length(base) + 1 + seq_along(same_cell)
        i_self = length(base) + 1 + length(same_cell) + seq_along(same_cell)

        ref = lapply(unique(dest), function(d) crw_disp_ref_states(crw, d))
        expected = vapply(seq_along(rows), function(i) ref[[match(dest[i], unique(dest))]][rows[i]], numeric(1))

        result = dispersal(crw, origin = states[rows, ], dest = dest)
        expect_equal(result, expected, tolerance = 1e-10, label = lab)
        expect_true(length(unique(round(result[seq_along(base)], 8))) >= 4, label = lab)
        expect_false(isTRUE(all.equal(result[2], result[length(base) + 1])), label = lab)
        expect_true(length(unique(round(result[i_same], 10))) > 1, label = lab)
        expect_true(length(unique(round(result[i_self], 10))) > 1, label = lab)

        expect_equal(dispersal(crw, origin = states[rev(rows), ], dest = rev(dest)), rev(result), tolerance = 1e-12, label = lab)
        perm = order(sin(seq_along(rows)))
        expect_equal(dispersal(crw, origin = states[rows[perm], ], dest = dest[perm]), result[perm], tolerance = 1e-12,
                     label = lab)
        for (i in c(3, i_self[1])) {
          expect_equal(dispersal(crw, origin = states[rows[i], , drop = FALSE], dest = dest[i]), result[i], tolerance = 1e-12,
                       label = lab)
        }

        # From a cell, the result is the sum over its states weighted by the heading weights of the model
        pv = crw@prob_mat
        pv = pv[!is.na(pv)]
        for (cd in list(c(c0, d0), c(c0, c0), c(states[base[1], 1], 2), c(states[base[1], 1], states[base[1], 1]))) {
          s_c = which(states[, 1] == cd[1])
          by_state = dispersal(crw, origin = states[s_c, , drop = FALSE], dest = rep(cd[2], length(s_c)))
          expect_equal(dispersal(crw, origin = cd[1], dest = cd[2]), sum(pv[s_c] * by_state), tolerance = 1e-12, label = lab)
        }

        crw$solver = "iter"
        expect_equal(dispersal(crw, origin = states[rows, ], dest = dest), expected, tolerance = 1e-6, label = lab)
      }
    }
  }
})

test_that("A (cell, heading) origin matrix needs one dest value per row, and dest is a vector", {
  res = matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE)
  crw = suppressWarnings(samc(res, res * 0 + 0.05, res * 0 + 0.1, model = crw_na_model(4, 2)))
  origin = crw@crw_map[c(5, 20), ]
  msg = function(n_dest) {
    paste0("The 'dest' parameter must have one value for each row of the 'origin' matrix (the matrix has 2 rows and ",
           "'dest' has ", n_dest, if (n_dest == 1) " value)" else " values)")
  }

  for (fn in c("cond_passage", "visitation", "mortality", "dispersal")) {
    metric = get(fn)
    for (d in list(3, c(3, 9, 3), c(3, 9, 3, 9))) {
      expect_error(metric(crw, origin = origin, dest = d), msg(length(d)), fixed = TRUE, label = fn)
    }
    expect_error(metric(crw, origin = origin[1, , drop = FALSE], dest = c(3, 9)), "the matrix has 1 row and 'dest' has 2 values",
                 fixed = TRUE, label = fn)
    expect_error(metric(crw, origin = c(6, 2), dest = 3), "The 'origin' and 'dest' parameters must have the same number of values",
                 fixed = TRUE, label = fn)
  }

  # A (cell, heading) matrix is not a dest
  msg_dest = "The 'dest' parameter must be a vector of locations; a (cell, heading) matrix is not supported for 'dest'"
  cm = crw@crw_map
  for (fn in c("cond_passage", "visitation", "mortality", "dispersal")) {
    metric = get(fn)
    expect_error(metric(crw, origin = c(6, 2), dest = cm[3, , drop = FALSE]), msg_dest, fixed = TRUE, label = fn)
    expect_error(metric(crw, origin = 6, dest = cm[c(3, 9), ]), msg_dest, fixed = TRUE, label = fn)
    expect_error(metric(crw, origin = origin, dest = cm[3, , drop = FALSE]), msg_dest, fixed = TRUE, label = fn)
    expect_error(metric(crw, origin = origin, dest = cm[c(3, 9), ]), msg_dest, fixed = TRUE, label = fn)
  }
})

test_that("A (cell, heading) matrix is an error for dest in every metric form", {
  res = matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 1, 2, 3), 3, byrow = TRUE)
  crw = suppressWarnings(samc(res, res * 0 + 0.05, res * 0 + 0.1, model = crw_na_model(4, 2)))
  rw = suppressWarnings(samc(res, res * 0 + 0.05, res * 0 + 0.1, model = list(fun = "1/mean(x)", dir = 4, sym = TRUE)))
  msg_dest = "The 'dest' parameter must be a vector of locations; a (cell, heading) matrix is not supported for 'dest'"
  msg_rw = "matrix inputs are not valid for RW models"
  cm = crw@crw_map
  init = rep(1 / nrow(cm), nrow(cm))
  origin = c(6, 2)
  origin_m = cm[5, , drop = FALSE]

  # Each form: the metric and its arguments other than dest
  forms = list(
    list("cond_passage", list()),
    list("cond_passage", list(origin = origin)),
    list("cond_passage", list(origin = origin_m)),
    list("visitation", list()),
    list("visitation", list(time = 3)),
    list("visitation", list(init = init)),
    list("visitation", list(origin = origin)),
    list("visitation", list(origin = origin_m)),
    list("visitation", list(origin = 6, time = 3)),
    list("visitation", list(origin = origin_m, time = 3)),
    list("visitation_net", list(origin = 6)),
    list("visitation_net", list(init = init)),
    list("mortality", list()),
    list("mortality", list(time = 3)),
    list("mortality", list(init = init)),
    list("mortality", list(init = init, time = 3)),
    list("mortality", list(origin = origin)),
    list("mortality", list(origin = origin_m)),
    list("mortality", list(origin = 6, time = 3)),
    list("mortality", list(origin = origin_m, time = 3)),
    list("dispersal", list()),
    list("dispersal", list(time = 3)),
    list("dispersal", list(init = init)),
    list("dispersal", list(init = init, time = 3)),
    list("dispersal", list(origin = origin)),
    list("dispersal", list(origin = origin_m)),
    list("dispersal", list(origin = 6, time = 3)),
    list("dispersal", list(origin = origin_m, time = 3)),
    list("distribution", list(time = 3)),
    list("distribution", list(init = init, time = 3)),
    list("distribution", list(origin = 6, time = 3)),
    list("distribution", list(origin = origin_m, time = 3))
  )

  for (d in list(cm[3, , drop = FALSE], cm[c(3, 9), ])) {
    for (form in forms) {
      label = paste0(form[[1]], "(", paste(names(form[[2]]), collapse = ", "), ", dest) with ", nrow(d), " dest row(s)")
      suppressWarnings(
        expect_error(do.call(form[[1]], c(list(crw), form[[2]], list(dest = d))), msg_dest, fixed = TRUE, label = label)
      )
    }
  }

  # RW models do not accept matrix locations
  expect_error(visitation(rw, dest = matrix(c(3, 2), 1)), msg_rw, fixed = TRUE)
  expect_error(visitation(rw, origin = 6, dest = matrix(c(3, 2, 4, 1), 2)), msg_rw, fixed = TRUE)
  expect_error(dispersal(rw, origin = 6, dest = matrix(c(3, 2), 1), time = 3), msg_rw, fixed = TRUE)
})
