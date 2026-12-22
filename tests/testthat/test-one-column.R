# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

# Tests for rasters with a single column. The disconnected regions of these
# rasters are the runs of non-NA cells down the column, and each cell only has
# north and south neighbors.

oc_res = c(2, 1, 3, NA, 4, 5, 1, 2, NA, NA, 3, 6)
oc_abs = c(0, 0.1, 0, NA, 0, 0, 0.05, 0, NA, NA, 0.2, 0)
oc_fid = c(0.1, 0, 0.2, NA, 0.1, 0.1, 0, 0.3, NA, NA, 0, 0.4)

oc_rast = function(v) {
  terra::rast(nrows = length(v), ncols = 1, xmin = 0, xmax = 1, ymin = 0, ymax = length(v), crs = "local", vals = v)
}

# Transition values of the "1/mean(x)" function to the north and south neighbors (unit distances)
oc_tr = function(v) {
  n = length(v)
  cbind(2 / (v + c(NA, v[-n])), 2 / (v + c(v[-1], NA)))
}

# Explicit Q matrix of an RW model on a single column
oc_rw_q = function(v, abs, fid) {
  nodes = which(!is.na(v))
  tr = oc_tr(v)
  q = matrix(0, length(v), length(v))
  for (i in nodes) {
    s = sum(tr[i, ], na.rm = TRUE)
    if (!is.na(tr[i, 1])) q[i, i - 1] = (1 - fid[i] - abs[i]) * tr[i, 1] / s
    if (!is.na(tr[i, 2])) q[i, i + 1] = (1 - fid[i] - abs[i]) * tr[i, 2] / s
    q[i, i] = fid[i]
  }
  q[nodes, nodes]
}

# Explicit Q matrix of a CRW model on a single column. States are the (cell, heading) pairs, ordered by cell and then
# heading (north before south)
oc_crw_q = function(v, abs, fid, kappa) {
  tr = oc_tr(v)
  st = which(!is.na(tr), arr.ind = TRUE)
  st = st[order(st[, 1], st[, 2]), , drop = FALSE]
  q = matrix(0, nrow(st), nrow(st))
  for (a in seq_len(nrow(st))) {
    i = st[a, 1]
    k = st[a, 2]
    j = if (k == 1) i - 1 else i + 1
    b = which(st[, 1] == j)
    w = tr[j, st[b, 2]] * exp(kappa * ifelse(st[b, 2] == k, 1, -1))
    q[a, b] = (1 - fid[i] - abs[i]) * w / sum(w)
    q[a, a] = fid[i]
  }
  list(q = q, st = st)
}

for (dir in c(4, 8)) {
  test_that(paste("one-column RW models match an explicit Q matrix for dir =", dir), {
    ref_q = oc_rw_q(oc_res, oc_abs, oc_fid)
    init = replace(oc_res, !is.na(oc_res), seq_len(sum(!is.na(oc_res))))

    for (input in list(matrix, oc_rast)) {
      expect_warning(
        s <- samc(input(oc_res), input(oc_abs), input(oc_fid), model = list(fun = "1/mean(x)", dir = dir)),
        "disconnected regions")
      expect_equal(s@clumps, 3)
      expect_equal(as.matrix(s$q_matrix), ref_q, tolerance = 1e-12, ignore_attr = TRUE)

      n_mat = solve(diag(nrow(ref_q)) - ref_q)
      pv = init[!is.na(init)]
      expect_equal(as.vector(visitation(s, input(init))), as.vector(pv %*% n_mat), tolerance = 1e-10)
      expect_equal(as.vector(mortality(s, input(init))), as.vector(pv %*% n_mat) * oc_abs[!is.na(oc_abs)],
                   tolerance = 1e-10)
      expect_equal(as.vector(survival(s)), as.vector(n_mat %*% rep(1, nrow(ref_q))), tolerance = 1e-10)
    }
  })

  test_that(paste("one-column CRW models match an explicit Q matrix for dir =", dir), {
    heading = if (dir == 4) c(1, 4) else c(2, 7)

    for (kappa in c(0, 2)) {
      ref = oc_crw_q(oc_res, oc_abs, oc_fid, kappa)
      s = suppressWarnings(samc(oc_rast(oc_res), oc_rast(oc_abs), oc_rast(oc_fid),
        model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = kappa)))

      expect_equal(s@clumps, 3)
      node = cumsum(!is.na(oc_res))
      expect_equal(unname(s@crw_map), unname(cbind(node[ref$st[, 1]], heading[ref$st[, 2]])), ignore_attr = TRUE)
      expect_equal(as.matrix(s$q_matrix), ref$q, tolerance = 1e-12, ignore_attr = TRUE)
    }
  })

  test_that(paste("one-column CRW models with kappa = 0 give the same metrics as RW for dir =", dir), {
    init = oc_rast(replace(oc_res, !is.na(oc_res), seq_len(sum(!is.na(oc_res)))))
    rw = suppressWarnings(samc(oc_rast(oc_res), oc_rast(oc_abs), oc_rast(oc_fid), model = list(fun = "1/mean(x)", dir = dir)))
    crw = suppressWarnings(samc(oc_rast(oc_res), oc_rast(oc_abs), oc_rast(oc_fid),
      model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = 0)))

    expect_equal(as.vector(visitation(crw, init)), as.vector(visitation(rw, init)), tolerance = 1e-10)
    expect_equal(as.vector(distribution(crw, init, time = 3)), as.vector(distribution(rw, init, time = 3)), tolerance = 1e-10)
    expect_equal(as.vector(survival(crw)), as.vector(survival(rw)), tolerance = 1e-10)
    expect_equal(dispersal(crw, init, dest = 5), dispersal(rw, init, dest = 5), tolerance = 1e-10)
  })
}

test_that("disconnected regions of one-column rasters are the runs of non-NA, non-zero cells", {
  # A single run
  s = samc(matrix(c(1, 2, 3, 4), ncol = 1), matrix(c(0, 0, 0, 0.1), ncol = 1), model = list(fun = "1/mean(x)", dir = 8))
  expect_equal(s@clumps, 1)

  # NA cells at the ends do not split the column
  s = samc(matrix(c(NA, 1, 2, NA), ncol = 1), matrix(c(NA, 0, 0.1, NA), ncol = 1), model = list(fun = "1/mean(x)", dir = 4))
  expect_equal(s@clumps, 1)

  # A 0 data value splits the regions, as for terra::patches(zeroAsNA = TRUE) on wider rasters
  expect_warning(s <- samc(matrix(c(1, 2, 0, 3, 4), ncol = 1), matrix(c(0.1, 0, 0, 0, 0.1), ncol = 1),
                           model = list(fun = "1/mean(x)", dir = 4)),
                 "disconnected regions")
  expect_equal(s@clumps, 2)
  expect_equal(s@nodes, 5)

  # Every region needs a non-zero absorption value
  for (dir in c(4, 8)) {
    expect_error(suppressWarnings(samc(matrix(oc_res, ncol = 1), matrix(replace(oc_abs, 7, 0), ncol = 1),
                                       model = list(fun = "1/mean(x)", dir = dir))),
                 "All disconnected regions must have at least one non-zero absorption value")
  }
  expect_error(suppressWarnings(samc(matrix(oc_res, ncol = 1), matrix(replace(oc_abs, 11, 0), ncol = 1),
                                     model = list(name = "CRW", fun = "1/mean(x)", dir = 4, dist = "vonMises", kappa = 1))),
               "All disconnected regions must have at least one non-zero absorption value")
})

test_that("one-column rasters with an isolated cell follow the no-movement rules", {
  res = c(2, 1, 3, NA, 7)

  expect_error(suppressWarnings(samc(matrix(res, ncol = 1), matrix(c(0.1, 0, 0.1, NA, 0.2), ncol = 1),
                                     matrix(c(0, 0.1, 0, NA, 0.5), ncol = 1), model = list(fun = "1/mean(x)", dir = 8))),
               "row 5, column 1 of the map has no possible movement")

  abs = c(0.1, 0, 0.1, NA, 0.5)
  fid = c(0, 0.1, 0, NA, 0.5)
  s = suppressWarnings(samc(matrix(res, ncol = 1), matrix(abs, ncol = 1), matrix(fid, ncol = 1),
                            model = list(fun = "1/mean(x)", dir = 8)))
  expect_equal(s@clumps, 2)
  expect_equal(as.matrix(s$q_matrix), oc_rw_q(res, abs, fid), tolerance = 1e-12, ignore_attr = TRUE)

  expect_error(suppressWarnings(samc(matrix(res, ncol = 1), matrix(abs, ncol = 1), matrix(fid, ncol = 1),
                                     model = list(name = "CRW", fun = "1/mean(x)", dir = 8, dist = "vonMises", kappa = 1))),
               "row 5, column 1 of the map has no possible movement")
})

test_that("1x1 rasters follow the no-movement rules", {
  for (input in list(matrix, oc_rast)) {
    expect_error(samc(input(3), input(0.5), input(0.2), model = list(fun = "1/mean(x)", dir = 4)),
                 "row 1, column 1 of the map has no possible movement")

    s = samc(input(3), input(0.5), input(0.5), model = list(fun = "1/mean(x)", dir = 8))
    expect_equal(s@clumps, 1)
    expect_equal(as.matrix(s$q_matrix), matrix(0.5), ignore_attr = TRUE)
    expect_equal(as.vector(visitation(s, origin = 1)), 2)
    expect_equal(as.vector(mortality(s, origin = 1)), 1)

    expect_error(suppressWarnings(samc(input(3), input(0.5), input(0.5),
                                       model = list(name = "CRW", fun = "1/mean(x)", dir = 4, dist = "vonMises", kappa = 1))),
                 "row 1, column 1 of the map has no possible movement")
  }
})

test_that("global lonlat rasters with one column give an error", {
  g = terra::rast(nrows = 4, ncols = 1, xmin = -180, xmax = 180, ymin = -60, ymax = 60, crs = "EPSG:4326", vals = 1)
  ga = g * 0.1
  msg = "A global lonlat map must have more than one column"

  for (dir in c(4, 8)) {
    expect_error(samc(g, ga, model = list(fun = "1/mean(x)", dir = dir)), msg)
    expect_error(samc(g, ga, model = list(name = "SSF", fun = "x[2]", dir = dir, ssc = 1)), msg)
    expect_error(samc(g, ga, model = list(name = "CRW", fun = "1/mean(x)", dir = dir, dist = "vonMises", kappa = 1)), msg)
    expect_error(samc(g, ga, model = list(fun = "1/mean(x)", dir = dir), options = list(method = "conv", threads = 1)), msg)
  }
  expect_error(samc(g[1, 1, drop = FALSE], ga[1, 1, drop = FALSE], model = list(fun = "1/mean(x)", dir = 4)), msg)

  # A regional lonlat raster with one column builds
  r = terra::rast(nrows = 4, ncols = 1, xmin = 10, xmax = 11, ymin = 20, ymax = 24, crs = "EPSG:4326", vals = 1)
  s = samc(r, r * 0.1, model = list(fun = "1/mean(x)", dir = 8))
  expect_equal(s@nodes, 4)
  expect_equal(unname(Matrix::rowSums(s$q_matrix)), rep(0.9, 4), tolerance = 1e-12)
})
