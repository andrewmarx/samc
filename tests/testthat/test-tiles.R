# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

# Tests for the tiled build of the RW/SSF and CRW matrices: .tiles(), and
# .rw() and .crw() giving the same result for every tile size


test_that(".tiles() covers every cell exactly once", {
    for (shape in list(c(1, 1), c(1, 9), c(8, 1), c(8, 9), c(11, 17))) {
        nr = shape[1]
        nc = shape[2]
        for (tr in c(1, 2, 3, 5, 8, 50)) {
            for (tc in c(1, 2, 4, 7, 9, 50)) {
                tl = .tiles(nr, nc, tr, tc)
                expect_true(is.integer(tl))

                hits = matrix(0L, nr, nc)
                for (t in seq_len(nrow(tl))) {
                    rows = tl[t, "r1"]:tl[t, "r2"]
                    cols = tl[t, "c1"]:tl[t, "c2"]
                    hits[rows, cols] = hits[rows, cols] + 1L
                }
                expect_true(all(hits == 1L))
            }
        }
    }
})

test_that(".tiles() handles sizes that do not divide the raster", {
    tl = .tiles(7, 10, 3, 4)

    expect_identical(colnames(tl), c("r1", "r2", "c1", "c2", "ra", "rb", "ca", "cb"))
    expect_identical(nrow(tl), 9L)

    # Rows of tiles from top to bottom, left to right within a row
    expect_identical(unname(tl[, "r1"]), rep(c(1L, 4L, 7L), each = 3))
    expect_identical(unname(tl[, "r2"]), rep(c(3L, 6L, 7L), each = 3))
    expect_identical(unname(tl[, "c1"]), rep(c(1L, 5L, 9L), 3))
    expect_identical(unname(tl[, "c2"]), rep(c(4L, 8L, 10L), 3))
})

test_that(".tiles() clamps the tile sizes to the raster", {
    expect_identical(.tiles(5, 6, 100, 100), .tiles(5, 6, 5, 6))
    expect_identical(.tiles(5, 6, 0, 0), .tiles(5, 6, 1, 1))

    tl = .tiles(5, 6, 100, 100)
    expect_identical(nrow(tl), 1L)
    expect_identical(unname(tl[1, ]), c(1L, 5L, 1L, 6L, 1L, 5L, 1L, 6L))

    # Full width tiles are blocks of whole rows
    tl = .tiles(10, 6, 3, 6)
    expect_identical(tl[, c("r1", "r2", "ra", "rb")],
                     cbind(r1 = c(1L, 4L, 7L, 10L), r2 = c(3L, 6L, 9L, 10L), ra = c(1L, 3L, 6L, 9L), rb = c(4L, 7L, 10L, 10L)))
    expect_true(all(tl[, "c1"] == 1L & tl[, "c2"] == 6L & tl[, "ca"] == 1L & tl[, "cb"] == 6L))
})

test_that(".tiles() halo ranges stop at the map edges", {
    tl = .tiles(7, 10, 3, 4)

    tu = unname(tl)
    expect_identical(tu[, 5], pmax(1L, tu[, 1] - 1L))
    expect_identical(tu[, 6], pmin(7L, tu[, 2] + 1L))
    expect_identical(tu[, 7], pmax(1L, tu[, 3] - 1L))
    expect_identical(tu[, 8], pmin(10L, tu[, 4] + 1L))

    # Corner tiles
    expect_identical(unname(tl[1, c("ra", "rb", "ca", "cb")]), c(1L, 4L, 1L, 5L))
    expect_identical(unname(tl[9, c("ra", "rb", "ca", "cb")]), c(6L, 7L, 8L, 10L))

    # Single cell tiles
    tl = .tiles(3, 3, 1, 1)
    expect_identical(unname(tl[5, ]), c(2L, 2L, 2L, 2L, 1L, 3L, 1L, 3L))
    expect_identical(unname(tl[1, ]), c(1L, 1L, 1L, 1L, 1L, 2L, 1L, 2L))
    expect_identical(unname(tl[9, ]), c(3L, 3L, 3L, 3L, 2L, 3L, 2L, 3L))
})


# Rasters for the .rw() comparisons

tiles_rast = function(m, ext = NULL, crs = "local") {
    if (is.null(ext)) ext = terra::ext(0, ncol(m), 0, nrow(m))
    terra::rast(m, extent = ext, crs = crs)
}

# Absorption and fidelity layers for `res`. Cells with no neighbors in 4 directions (and so also in 8) get
# fidelity + absorption = 1.
tiles_layers = function(res) {
    nr = nrow(res)
    nc = ncol(res)
    abs = matrix(seq(0.001, 0.05, length.out = nr * nc), nr, nc)
    fid = matrix(rev(seq(0, 0.3, length.out = nr * nc)), nr, nc)
    abs[is.na(res)] = NA
    fid[is.na(res)] = NA
    abs = fill_abs(abs, fid, no_move_cells(res, 4))
    list(res = res, abs = abs, fid = fid)
}

# A non-symmetric function with some one way missing edges
tiles_asym = function(edge, layers, args) {
    res = layers[[1]]
    v = (res[edge$from_cell] + 2 * res[edge$to_cell] + edge$row_offset + 0.5 * edge$col_offset) / edge$distance
    if (edge$from_cell %% 7 == 3 && edge$col_offset == 1) v = NA
    v
}

# The same function, vectorized over the edges of a call
tiles_asym_vec = function(edge, layers, args) {
    res = layers[[1]]
    v = (res[edge$from_cell] + 2 * res[edge$to_cell] + edge$row_offset + 0.5 * edge$col_offset) / edge$distance
    v[edge$from_cell %% 7 == 3 & edge$col_offset == 1] = NA
    v
}

tiles_global = terra::ext(-180, 180, -90, 90)

# 9 x 8 with NA blocks, a whole NA row (row 3), and a whole NA column (column 5)
tiles_res = baselist$res * masklist$mask4
tiles_res[3, ] = NA
tiles_res[, 5] = NA

# 6 x 7 with NA cells on the map edges
tiles_res_edges = matrix(seq(1, 5, length.out = 42), 6, 7)
tiles_res_edges[c(1, 6), 3] = NA
tiles_res_edges[2, c(1, 7)] = NA

# Data cells with NA fidelity, so that 1 - fidelity - absorption is not finite: in the interior, on the map
# edges, and next to NA cells
tiles_layers_fid_na = tiles_layers(tiles_res)
tiles_layers_fid_na$fid[c(1, 13, 20, 41, 72)] = NA
tiles_layers_fid_na$fid[!is.na(tiles_res)][c(10, 30)] = NA

tiles_cases = list(
    list(name = "RW with NA cells, rows and columns", dirs = c(4, 8),
         layers = tiles_layers(tiles_res), model = function(dir) list(fun = "1/mean(x)", dir = dir)),
    list(name = "SSF",
         layers = tiles_layers(baselist$res * masklist$mask2), model = function(dir) list(name = "SSF", fun = "x[2]", dir = dir, ssc = 1.5)),
    list(name = "non-symmetric function",
         layers = tiles_layers(tiles_res), model = function(dir) .rw_model(fun = tiles_asym, kernel = dir, symmetric = FALSE)),
    list(name = "vectorized non-symmetric function",
         layers = tiles_layers(tiles_res), model = function(dir) .rw_model(fun = tiles_asym_vec, kernel = dir, symmetric = FALSE, vectorized = TRUE)),
    list(name = "NA fidelity at data cells", dirs = c(4, 8),
         layers = tiles_layers_fid_na, model = function(dir) list(fun = "1/mean(x)", dir = dir)),
    list(name = "global lonlat", dirs = c(4, 8),
         layers = tiles_layers(tiles_res_edges), model = function(dir) list(fun = "1/mean(x)", dir = dir), ext = tiles_global, crs = "EPSG:4326"),
    list(name = "global lonlat non-symmetric",
         layers = tiles_layers(tiles_res_edges), model = function(dir) .rw_model(fun = tiles_asym, kernel = dir, symmetric = FALSE),
         ext = tiles_global, crs = "EPSG:4326"),
    list(name = "regional lonlat",
         layers = tiles_layers(tiles_res_edges), model = function(dir) list(fun = "1/mean(x)", dir = dir),
         ext = terra::ext(-20, 20, 30, 60), crs = "EPSG:4326"),
    list(name = "one row",
         layers = tiles_layers(matrix(c(1, 2, NA, 4, 5, 6), 1)), model = function(dir) list(fun = "1/mean(x)", dir = dir)),
    list(name = "one column",
         layers = tiles_layers(matrix(c(1, 2, NA, 4, 5, 6), ncol = 1)), model = function(dir) list(fun = "1/mean(x)", dir = dir)),
    list(name = "two columns, global lonlat", dirs = c(4, 8),
         layers = tiles_layers(matrix(1:8, 4)), model = function(dir) list(fun = "1/mean(x)", dir = dir), ext = tiles_global, crs = "EPSG:4326")
)

# Tile sizes: single cells, single rows and columns, sizes that do not divide
# the rasters, and sizes larger than the rasters. Each .rw() call collects
# garbage at least once, so the grid is kept small.
for (cs in tiles_cases) {
    for (dir in if (is.null(cs$dirs)) 8 else cs$dirs) {
        test_that(paste0(".rw() gives the same matrix for every tile size: ", cs$name, ", dir = ", dir), {
            crs = if (is.null(cs$crs)) "local" else cs$crs
            x = tiles_rast(cs$layers$res, cs$ext, crs)
            abs = tiles_rast(cs$layers$abs, cs$ext, crs)
            fid = tiles_rast(cs$layers$fid, cs$ext, crs)
            model = .validate_model(cs$model(dir), "direct")
            nc = terra::ncol(x)

            ref = .rw(x, abs, fid, model)
            expect_s4_class(ref, "dgCMatrix")
            expect_identical(ref@Dim, rep(as.integer(sum(!is.na(cs$layers$res))), 2))

            for (tr in c(1, 2, 100)) {
                for (tc in c(1, 3, 100)) {
                    expect_identical(.rw(x, abs, fid, model, tile_rows = tr, tile_cols = tc), ref,
                                     label = paste0("tile_rows = ", tr, ", tile_cols = ", tc))
                }
            }

            # Scans in blocks of two rows, with full width and narrow tiles
            expect_identical(.rw(x, abs, fid, model, tile_rows = 2, block_cells = 2 * nc), ref)
            expect_identical(.rw(x, abs, fid, model, tile_cols = 2, block_cells = 2 * nc), ref)
        })
    }
}

test_that(".rw() clamps oversized tile sizes", {
    x = tiles_rast(tiles_res)
    abs = tiles_rast(tiles_layers(tiles_res)$abs)
    fid = tiles_rast(tiles_layers(tiles_res)$fid)
    model = .validate_model(list(fun = "1/mean(x)", dir = 8), "direct")

    ref = .rw(x, abs, fid, model)
    expect_no_warning(m <- .rw(x, abs, fid, model, tile_rows = Inf, tile_cols = Inf))
    expect_identical(m, ref)
    expect_no_warning(m <- .rw(x, abs, fid, model, tile_rows = 3e9, tile_cols = 3e9))
    expect_identical(m, ref)
    expect_no_warning(m <- .rw(x, abs, fid, model, tile_cols = Inf))
    expect_identical(m, ref)
})


# Global lonlat rasters with two columns, where the W and E neighbors of a cell are the same cell (as are the NW and
# NE, and the SW and SE neighbors). Each source has one entry per destination, with the probabilities of its steps to
# that destination added.

# Reference matrix from .rw(), I - Q without the absorption, from the transition values `tr` (as from .tr_vals()) of
# the cells of `res` (in row-major cell order), with the columns of the map wrapping around. Returns the matrix (`m`)
# and where it has entries (`entry`): the diagonal, and each destination of a step with a transition value. The
# entries of a cell whose transition values are all 0 are 0.
tiles_ref_wrap = function(res, abs, fid, tr, dir) {
    nc = ncol(res)
    steps = .nb_steps(dir)
    v = as.vector(t(res))
    a = as.vector(t(abs))
    f = as.vector(t(fid))
    tr = matrix(tr, dir)
    cells = which(!is.na(v))
    st = integer(length(v))
    st[cells] = seq_along(cells)

    m = matrix(0, length(cells), length(cells))
    entry = diag(length(cells)) == 1
    for (s in cells) {
        m[st[s], st[s]] = 1 - f[s]
        r = (s - 1) %/% nc + 1
        cl = (s - 1) %% nc + 1
        tot = sum(tr[, s], na.rm = TRUE)
        for (d in which(!is.na(tr[, s]))) {
            p = (r + steps$dr[d] - 1) * nc + (cl + steps$dc[d] - 1) %% nc + 1
            m[st[s], st[p]] = m[st[s], st[p]] - if (tot == 0) 0 else (1 - f[s] - a[s]) * tr[d, s] / tot
            entry[st[s], st[p]] = TRUE
        }
    }
    list(m = m, entry = entry)
}

# 9 x 2 with NA cells: a cell (row 5, column 1) whose only neighbor in 4 directions is the other cell of its row, and
# a cell (row 8, column 1) with no neighbors in 4 directions
tiles_res_two = matrix(seq(1, 4, length.out = 18), 9, 2)
tiles_res_two[c(1, 4, 6, 7, 9), 1] = NA
tiles_res_two[c(3, 8), 2] = NA

# A vectorized function with no value for the steps to the west (W, NW, SW) out of some cells, whose steps to the east
# reach the same cells
tiles_no_west_vec = function(edge, layers, args) {
    res = layers[[1]]
    v = (res[edge$from_cell] + 2 * res[edge$to_cell]) / edge$distance
    v[edge$from_cell %% 3 == 1 & edge$col_offset == -1] = NA
    v
}

tiles_two_cases = list(
    list(name = "4 x 2", res = matrix(c(1, 3, 2, 5, 4, 2, 6, 1), 4), model = function(dir) list(fun = "1/mean(x)", dir = dir)),
    list(name = "9 x 2 with NA cells", res = tiles_res_two, model = function(dir) list(fun = "1/mean(x)", dir = dir)),
    list(name = "SSF", res = tiles_res_two, model = function(dir) list(name = "SSF", fun = "x[2]", dir = dir, ssc = 1.5)),
    list(name = "non-symmetric function", res = tiles_res_two,
         model = function(dir) .rw_model(fun = tiles_asym, kernel = dir, symmetric = FALSE)),
    list(name = "vectorized non-symmetric function", res = matrix(seq(1, 4, length.out = 16), 8, 2),
         model = function(dir) .rw_model(fun = tiles_asym_vec, kernel = dir, symmetric = FALSE, vectorized = TRUE)),
    list(name = "function with no value for the steps to the west out of some cells",
         res = matrix(seq(1, 4, length.out = 16), 8, 2),
         model = function(dir) .rw_model(fun = tiles_no_west_vec, kernel = dir, symmetric = FALSE, vectorized = TRUE))
)

for (cs in tiles_two_cases) {
    for (dir in c(4, 8)) {
        test_that(paste0(".rw() combines the steps to the same cell on a two-column global lonlat raster: ", cs$name,
                         ", dir = ", dir), {
            n = length(cs$res)
            abs = matrix(seq(0.001, 0.05, length.out = n), nrow(cs$res))
            fid = matrix(rev(seq(0, 0.3, length.out = n)), nrow(cs$res))
            abs[is.na(cs$res)] = NA
            fid[is.na(cs$res)] = NA
            x = tiles_rast(cs$res, tiles_global, "EPSG:4326")
            model = .validate_model(cs$model(dir), "direct")
            tr = if (model$name == "SSF") .tr_vals(x, model$fun, dir, ssc = model$ssc) else
                .tr_vals(x, model$fun, dir, args = model$args, vectorized = isTRUE(model$vectorized))

            # Cells with no transition values get fidelity + absorption = 1
            none = which(!is.na(as.vector(t(cs$res))) & colSums(matrix(!is.na(tr), dir)) == 0)
            none = cbind((none - 1) %/% 2 + 1, (none - 1) %% 2 + 1)
            abs[none] = 1 - fid[none]
            expected = tiles_ref_wrap(cs$res, abs, fid, tr, dir)
            abs = tiles_rast(abs, tiles_global, "EPSG:4326")
            fid = tiles_rast(fid, tiles_global, "EPSG:4326")

            # A valid matrix (row indices increasing within columns, so no repeated entries) before anything else
            # reads it
            ref = .rw(x, abs, fid, model)
            valid = validObject(ref, test = TRUE)
            expect_true(valid, label = valid)
            if (isTRUE(valid)) {
                entry = matrix(FALSE, nrow(ref), ncol(ref))
                entry[cbind(ref@i + 1L, rep(seq_len(ncol(ref)), diff(ref@p)))] = TRUE
                expect_identical(entry, expected$entry)
                expect_equal(as.matrix(ref), expected$m, tolerance = 1e-14, ignore_attr = TRUE)

                for (tr_ in c(1, 2, 3, 100)) {
                    for (tc in c(1, 2)) {
                        expect_identical(.rw(x, abs, fid, model, tile_rows = tr_, tile_cols = tc), ref,
                                         label = paste0("tile_rows = ", tr_, ", tile_cols = ", tc))
                    }
                }
                expect_identical(.rw(x, abs, fid, model, tile_rows = 2, block_cells = 4), ref)
                expect_identical(.rw(x, abs, fid, model, tile_cols = 1, block_cells = 4), ref)
            }
        })
    }
}


# Cells with no non-zero transition values out of them (none at all, or all 0), with fidelity + absorption < 1. The
# error names the first such cell in cell order for every tile size, also where the cell is in the halo of other tiles.

# A cell with no transition values out of it: the cell at row 3, column 7, for a function with no value for any edge out
# of it
tiles_block37 = function(edge, layers, args) {
    v = 2 / ((layers[[1]][edge$from_cell] + layers[[1]][edge$to_cell]) * edge$distance)
    v[edge$from_cell == 2 * 9 + 7] = NA
    v
}

# 6 x 9 with a cell surrounded by NA cells at row 4, column 2
tiles_res_island = matrix(seq(1, 4, length.out = 54), 6, 9)
tiles_res_island[3:5, 1:3] = NA
tiles_res_island[4, 2] = 2

# 6 x 9 where the cell at row 2, column 6 has only diagonal neighbors
tiles_res_diag = matrix(seq(1, 4, length.out = 54), 6, 9)
tiles_res_diag[c(1, 3), 6] = NA
tiles_res_diag[2, c(5, 7)] = NA

# 5 x 8 global lonlat with cells surrounded by NA cells (across the edge of the map) at row 2, column 1 and row 4,
# column 8
tiles_res_wrap = matrix(seq(1, 4, length.out = 40), 5, 8)
tiles_res_wrap[1:3, c(8, 1, 2)] = NA
tiles_res_wrap[3:5, c(7, 8, 1)] = NA
tiles_res_wrap[2, 1] = 2
tiles_res_wrap[4, 8] = 3

# 5 x 8 global lonlat with a cell surrounded by NA cells (across the edge of the map) at row 2, column 8, the last
# column
tiles_res_wrap_last = matrix(seq(1, 4, length.out = 40), 5, 8)
tiles_res_wrap_last[1:3, c(7, 8, 1)] = NA
tiles_res_wrap_last[2, 8] = 2

# 7 x 2 global lonlat with cells surrounded by NA cells (across the edge of the map) at row 3, column 1 and row 5,
# column 2
tiles_res_two_island = matrix(c(1, NA, 2, NA, NA, NA, 3, 4, NA, NA, NA, 5, NA, 6), 7, 2)

# A non-symmetric vectorized function that gives 0 for every move out of the cells `from` (cell numbers, row-major),
# and non-zero values for the moves into them
tiles_zero_from = function(from) {
    function(edge, layers, args) {
        res = layers[[1]]
        v = (res[edge$from_cell] + 2 * res[edge$to_cell]) / edge$distance
        v[edge$from_cell %in% from] = 0
        v
    }
}

tiles_no_move_cases = list(
    list(name = "cell surrounded by NA cells", dirs = c(4, 8), res = tiles_res_island, cell = c(4, 2),
         model = function(dir) list(fun = "1/mean(x)", dir = dir)),
    list(name = "cell with only diagonal neighbors", dirs = 4, res = tiles_res_diag, cell = c(2, 6),
         model = function(dir) list(fun = "1/mean(x)", dir = dir)),
    list(name = "function with no values out of a cell, and a later cell surrounded by NA cells", dirs = c(4, 8),
         res = tiles_res_island, cell = c(3, 7),
         model = function(dir) .rw_model(fun = tiles_block37, kernel = dir, symmetric = FALSE, vectorized = TRUE)),
    list(name = "global lonlat", dirs = c(4, 8), res = tiles_res_wrap, cell = c(2, 1),
         model = function(dir) list(fun = "1/mean(x)", dir = dir), ext = tiles_global, crs = "EPSG:4326"),
    list(name = "global lonlat, cell in the last column", dirs = c(4, 8), res = tiles_res_wrap_last, cell = c(2, 8),
         model = function(dir) list(fun = "1/mean(x)", dir = dir), ext = tiles_global, crs = "EPSG:4326"),
    list(name = "two-column global lonlat", dirs = c(4, 8), res = tiles_res_two_island, cell = c(3, 1),
         model = function(dir) list(fun = "1/mean(x)", dir = dir), ext = tiles_global, crs = "EPSG:4326"),
    list(name = "two-column global lonlat, cell in the last column", dirs = c(4, 8), res = tiles_res_two_island[, 2:1],
         cell = c(3, 2), model = function(dir) list(fun = "1/mean(x)", dir = dir), ext = tiles_global, crs = "EPSG:4326"),
    # Transition values of 0 for every move out of a cell: at row 2, column 4, and later in the corner at row 4,
    # column 6
    list(name = "function with all 0 values out of a cell, and a later cell in a corner", dirs = c(4, 8),
         res = matrix(seq(1, 4, length.out = 24), 4, 6), cell = c(2, 4),
         model = function(dir) .rw_model(fun = tiles_zero_from(c(10, 24)), kernel = dir, symmetric = FALSE,
                                         vectorized = TRUE)),
    list(name = "cell surrounded by NA cells, and a later cell with all 0 values out of it", dirs = 8,
         res = tiles_res_island, cell = c(4, 2),
         model = function(dir) .rw_model(fun = tiles_zero_from(42), kernel = dir, symmetric = FALSE, vectorized = TRUE)),
    list(name = "global lonlat, all 0 values out of a cell in the last column", dirs = 8,
         res = matrix(seq(1, 4, length.out = 20), 4, 5), cell = c(2, 5),
         model = function(dir) .rw_model(fun = tiles_zero_from(c(10, 16)), kernel = dir, symmetric = FALSE,
                                         vectorized = TRUE),
         ext = tiles_global, crs = "EPSG:4326"),
    list(name = "two-column global lonlat, all 0 values out of a cell", dirs = c(4, 8),
         res = matrix(seq(1, 4, length.out = 10), 5, 2), cell = c(3, 2),
         model = function(dir) .rw_model(fun = tiles_zero_from(c(6, 9)), kernel = dir, symmetric = FALSE,
                                         vectorized = TRUE),
         ext = tiles_global, crs = "EPSG:4326")
)

# The cells of `res` with no non-zero transition values in `tv` (as from .tr_vals()), as rows and columns
tiles_no_move_rc = function(res, tv, dir) {
    none = which(!is.na(as.vector(t(res))) & colSums(matrix(tv, dir) != 0, na.rm = TRUE) == 0)
    cbind((none - 1) %/% ncol(res) + 1, (none - 1) %% ncol(res) + 1)
}

for (cs in tiles_no_move_cases) {
    for (dir in cs$dirs) {
        test_that(paste0(".rw() gives the same no movement error for every tile size: ", cs$name, ", dir = ", dir), {
            crs = if (is.null(cs$crs)) "local" else cs$crs
            abs = matrix(0.02, nrow(cs$res), ncol(cs$res))
            fid = matrix(0.2, nrow(cs$res), ncol(cs$res))
            abs[is.na(cs$res)] = NA
            fid[is.na(cs$res)] = NA

            x = tiles_rast(cs$res, cs$ext, crs)
            model = .validate_model(cs$model(dir), "direct")
            nc = terra::ncol(x)

            msg = paste0("The cell at row ", cs$cell[1], ", column ", cs$cell[2], " of the map has no possible movement")
            ref = tryCatch(.rw(x, tiles_rast(abs, cs$ext, crs), tiles_rast(fid, cs$ext, crs), model),
                           error = conditionMessage)
            expect_true(startsWith(ref, msg), label = ref)

            for (tr in c(1, 2, 3, 100)) {
                for (tc in c(1, 2, 3, 100)) {
                    expect_error(.rw(x, tiles_rast(abs, cs$ext, crs), tiles_rast(fid, cs$ext, crs), model,
                                     tile_rows = tr, tile_cols = tc),
                                 ref, fixed = TRUE, label = paste0("tile_rows = ", tr, ", tile_cols = ", tc))
                }
            }
            expect_error(.rw(x, tiles_rast(abs, cs$ext, crs), tiles_rast(fid, cs$ext, crs), model, tile_rows = 2,
                             block_cells = 2 * nc), ref, fixed = TRUE)
            expect_error(.rw(x, tiles_rast(abs, cs$ext, crs), tiles_rast(fid, cs$ext, crs), model, tile_cols = 2,
                             block_cells = 2 * nc), ref, fixed = TRUE)

            # With fidelity + absorption = 1 at the cells without non-zero transition values (1 - 0.7 - 0.3 is not
            # exactly 0), the matrix builds, matches the reference, and is the same for every tile size
            tv = .tr_vals(x, model$fun, dir, args = model$args, vectorized = isTRUE(model$vectorized))
            none = tiles_no_move_rc(cs$res, tv, dir)
            expect_true(nrow(none) > 0)
            abs[none] = 0.3
            fid[none] = 0.7
            ref = .rw(x, tiles_rast(abs, cs$ext, crs), tiles_rast(fid, cs$ext, crs), model)
            expect_s4_class(ref, "dgCMatrix")
            expect_false(anyNA(ref@x))

            expected = tiles_ref_wrap(cs$res, abs, fid, tv, dir)
            entry = matrix(FALSE, nrow(ref), ncol(ref))
            entry[cbind(ref@i + 1L, rep(seq_len(ncol(ref)), diff(ref@p)))] = TRUE
            expect_identical(entry, expected$entry)
            expect_equal(as.matrix(ref), expected$m, tolerance = 1e-14, ignore_attr = TRUE)

            for (tr in c(1, 2, 100)) {
                for (tc in c(1, 3, 100)) {
                    expect_identical(.rw(x, tiles_rast(abs, cs$ext, crs), tiles_rast(fid, cs$ext, crs), model,
                                         tile_rows = tr, tile_cols = tc),
                                     ref, label = paste0("tile_rows = ", tr, ", tile_cols = ", tc))
                }
            }
        })
    }
}


# CRW models: a model list as samc() passes it to .crw(). A function is used as
# a per-edge function, as .tr_vals() takes it.

tiles_crw_model = function(dir, kappa = 2, fun = "1/mean(x)") {
    list(name = "CRW", fun = fun, dir = dir, sym = FALSE, dist = "vonMises", kappa = kappa,
         kappa_mode = if (inherits(kappa, "SpatRaster")) "raster" else "scalar")
}

# CRW models do not support cells with no possible movement. `tiles_res` with the cell at row 6, column 2 filled in, so
# that the single cell island at row 6, column 3 has one neighbor.
tiles_res_crw = tiles_res
tiles_res_crw[6, 2] = baselist$res[6, 2]

# The same data cells with NA fidelity as `tiles_layers_fid_na`
tiles_layers_fid_na_crw = tiles_layers(tiles_res_crw)
tiles_layers_fid_na_crw$fid[is.na(tiles_layers_fid_na$fid) & !is.na(tiles_res)] = NA

tiles_kappa = matrix(seq(0, 5, length.out = 72), 9, 8)

# A kappa raster with zeros on both sides of a two-row tile seam (rows 8 and 9 of columns 1, 3 and 8), next to a
# three-column seam (column 3), and in the first and last columns
tiles_kappa_zeros = tiles_kappa
tiles_kappa_zeros[8:9, c(1, 3, 8)] = 0
tiles_kappa_zeros[2, c(1, 3)] = 0

# A kappa raster with very large values (1e6, 1e5 and 500) in the first and last rows, and next to small values across
# a two-row tile seam (rows 8 and 9) and the three-column tile seams (columns 3 and 4, 6 and 7)
tiles_kappa_large = tiles_kappa
tiles_kappa_large[c(1, 9), ] = 1e6
tiles_kappa_large[, c(3, 6)] = 1e5
tiles_kappa_large[6:7, 7] = 500

# Data cells with fidelity and absorption on the boundaries of their ranges: fidelity 0, fidelity 1 with absorption 0,
# absorption 1 with fidelity 0, and absorption 0. The cells are in the first and last rows and columns, next to NA
# cells, and next to each other across a two-row tile seam (rows 8 and 9) and the three-column tile seams (columns 3
# and 4, 6 and 7).
tiles_layers_bounds = tiles_layers(tiles_res_crw)
tiles_bounds = list(fid0 = rbind(c(1, 1), c(2, 3), c(4, 4), c(9, 8)),
                    fid1 = rbind(c(1, 8), c(4, 3), c(5, 6), c(9, 1)),
                    abs1 = rbind(c(1, 4), c(2, 4), c(6, 7), c(9, 3)),
                    abs0 = rbind(c(1, 2), c(6, 6), c(8, 8), c(9, 4)))
tiles_layers_bounds$fid[tiles_bounds$fid0] = 0
tiles_layers_bounds$fid[tiles_bounds$fid1] = 1
tiles_layers_bounds$abs[tiles_bounds$fid1] = 0
tiles_layers_bounds$abs[tiles_bounds$abs1] = 1
tiles_layers_bounds$fid[tiles_bounds$abs1] = 0
tiles_layers_bounds$abs[tiles_bounds$abs0] = 0
tiles_layers_bounds$abs[is.na(tiles_res_crw)] = NA
tiles_layers_bounds$fid[is.na(tiles_res_crw)] = NA

# Moves with a transition value of 0 on the straightest heading: east out of the centre of a 3 x 3 map (from 5 to 6),
# and a dead end (the cell with value 3) where every move but the reverse goes into a barrier cell (value 9)
tiles_res_ahead = matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9), 3, byrow = TRUE)
tiles_zero_ahead = function(edge, layers, args) {
    a = layers[[1]][edge$from_cell]
    b = layers[[1]][edge$to_cell]
    if (isTRUE(a == 5 && b == 6)) 0 else 2 / ((a + b) * edge$distance)
}
tiles_res_dead = matrix(c(9, 9, 9, 9, 1, 2, 3, 9, 9, 9, 9, 9), 3, byrow = TRUE)
tiles_zero_dead = function(edge, layers, args) {
    a = layers[[1]][edge$from_cell]
    b = layers[[1]][edge$to_cell]
    if (isTRUE(b == 9 && a != 9)) 0 else 2 / ((a + b) * edge$distance)
}

tiles_crw_cases = list(
    list(name = "NA cells, rows and columns, NA fidelity at data cells, kappa raster", dirs = c(4, 8),
         layers = tiles_layers_fid_na_crw, kappa = tiles_kappa),
    list(name = "non-symmetric function", layers = tiles_layers(tiles_res_crw), fun = tiles_asym),
    list(name = "kappa = 0", dirs = c(4, 8), layers = tiles_layers(tiles_res_crw), kappa = 0),
    list(name = "kappa raster with zeros", dirs = c(4, 8), layers = tiles_layers(tiles_res_crw), kappa = tiles_kappa_zeros),
    list(name = "kappa = 1e6", dirs = c(4, 8), layers = tiles_layers(tiles_res_crw), kappa = 1e6, nonempty = TRUE),
    list(name = "kappa = 500", dirs = c(4, 8), layers = tiles_layers(tiles_res_crw), kappa = 500, nonempty = TRUE),
    list(name = "kappa raster with very large values", dirs = c(4, 8), layers = tiles_layers(tiles_res_crw),
         kappa = tiles_kappa_large, nonempty = TRUE),
    list(name = "fidelity and absorption of exactly 0 and 1", dirs = c(4, 8), layers = tiles_layers_bounds, nonempty = TRUE),
    list(name = "fidelity and absorption of exactly 0 and 1, kappa raster with very large values", dirs = c(4, 8),
         layers = tiles_layers_bounds, kappa = tiles_kappa_large, nonempty = TRUE),
    list(name = "0 on the straightest move, kappa = 1e6", dirs = c(4, 8), layers = tiles_layers(tiles_res_ahead),
         fun = tiles_zero_ahead, kappa = 1e6, nonempty = TRUE),
    list(name = "dead end with 0 for every move but the reverse, kappa raster with very large values", dirs = c(4, 8),
         layers = tiles_layers(tiles_res_dead), fun = tiles_zero_dead,
         kappa = matrix(c(1e6, 0, 744, 1e5, 1e5, 1e6, 0, 500, 2, 1000, 1e6, 1e5), 3, byrow = TRUE), nonempty = TRUE),
    list(name = "global lonlat", dirs = 4, layers = tiles_layers(tiles_res_edges), ext = tiles_global,
         crs = "EPSG:4326"),
    list(name = "global lonlat non-symmetric, kappa raster", layers = tiles_layers(tiles_res_edges), fun = tiles_asym,
         kappa = tiles_kappa[1:6, 1:7], ext = tiles_global, crs = "EPSG:4326"),
    list(name = "regional lonlat", layers = tiles_layers(tiles_res_edges), ext = terra::ext(-20, 20, 30, 60),
         crs = "EPSG:4326"),
    list(name = "one row", layers = tiles_layers(matrix(c(1, 2, NA, 4, 5, 6), 1))),
    list(name = "one column", layers = tiles_layers(matrix(c(1, 2, NA, 4, 5, 6), ncol = 1))),
    list(name = "two columns, global lonlat", layers = tiles_layers(matrix(1:8, 4)), ext = tiles_global,
         crs = "EPSG:4326"),
    list(name = "three columns, global lonlat", dirs = 4, layers = tiles_layers(matrix(1:12, 4)), ext = tiles_global,
         crs = "EPSG:4326")
)

for (cs in tiles_crw_cases) {
    for (dir in if (is.null(cs$dirs)) 8 else cs$dirs) {
        test_that(paste0(".crw() gives the same result for every tile size: ", cs$name, ", dir = ", dir), {
            crs = if (is.null(cs$crs)) "local" else cs$crs
            x = tiles_rast(cs$layers$res, cs$ext, crs)
            abs = tiles_rast(cs$layers$abs, cs$ext, crs)
            fid = tiles_rast(cs$layers$fid, cs$ext, crs)
            kappa = if (is.null(cs$kappa)) 2 else cs$kappa
            if (is.matrix(kappa)) kappa = tiles_rast(kappa, cs$ext, crs)
            model = tiles_crw_model(dir, kappa, if (is.null(cs$fun)) "1/mean(x)" else cs$fun)
            nc = terra::ncol(x)

            ref = .crw(x, abs, fid, model)
            expect_s4_class(ref$tr, "dgCMatrix")
            expect_identical(ref$tr@Dim, rep(nrow(ref$crw), 2))
            if (identical(kappa, 0) || isTRUE(cs$nonempty)) {
                expect_gt(length(ref$tr@x), 0)
                expect_true(all(is.finite(ref$tr@x)))
            }

            for (tr in c(1, 2, 100)) {
                for (tc in c(1, 3, 100)) {
                    expect_identical(.crw(x, abs, fid, model, tile_rows = tr, tile_cols = tc), ref,
                                     label = paste0("tile_rows = ", tr, ", tile_cols = ", tc))
                }
            }

            # Default tiles of two rows, and narrow tiles of the default height (three rows)
            slots = (dir + 1) * dir
            expect_identical(.crw(x, abs, fid, model, block_entries = 2 * slots * nc), ref)
            expect_identical(.crw(x, abs, fid, model, tile_cols = 2, block_entries = 3 * slots * 2), ref)
        })
    }
}

test_that(".crw() clamps oversized tile sizes", {
    x = tiles_rast(tiles_res_crw)
    abs = tiles_rast(tiles_layers(tiles_res_crw)$abs)
    fid = tiles_rast(tiles_layers(tiles_res_crw)$fid)
    model = tiles_crw_model(8)

    ref = .crw(x, abs, fid, model)
    expect_no_warning(m <- .crw(x, abs, fid, model, tile_rows = Inf, tile_cols = Inf))
    expect_identical(m, ref)
    expect_no_warning(m <- .crw(x, abs, fid, model, tile_rows = 3e9, tile_cols = 3e9))
    expect_identical(m, ref)
    expect_no_warning(m <- .crw(x, abs, fid, model, tile_cols = Inf))
    expect_identical(m, ref)
})


# CRW models do not support cells with no non-zero transition values out of them, whatever their fidelity and
# absorption. The error names the first such cell in cell order for every tile size, and with kappa = 0.
for (cs in tiles_no_move_cases) {
    for (dir in cs$dirs) {
        test_that(paste0(".crw() gives the same no movement error for every tile size: ", cs$name, ", dir = ", dir), {
            crs = if (is.null(cs$crs)) "local" else cs$crs
            abs = matrix(0.02, nrow(cs$res), ncol(cs$res))
            fid = matrix(0.2, nrow(cs$res), ncol(cs$res))
            abs[is.na(cs$res)] = NA
            fid[is.na(cs$res)] = NA

            x = tiles_rast(cs$res, cs$ext, crs)
            fun = cs$model(dir)$fun
            nc = terra::ncol(x)

            msg = paste0("The cell at row ", cs$cell[1], ", column ", cs$cell[2], " of the map has no possible movement ",
                         "(the transition function gives no non-zero values for moves to other cells, e.g. because all ",
                         "of its neighbors are NA). CRW models do not currently support cells with no possible movement, ",
                         "whatever their fidelity and absorption.")

            # With fidelity + absorption below 1 and equal to 1 at the cells without non-zero transition values
            tv = .tr_vals(x, fun, dir)
            none = tiles_no_move_rc(cs$res, tv, dir)
            expect_true(nrow(none) > 0)
            abs1 = abs
            fid1 = fid
            abs1[none] = 0.3
            fid1[none] = 0.7

            for (lay in list(list(abs = abs, fid = fid), list(abs = abs1, fid = fid1))) {
                a = tiles_rast(lay$abs, cs$ext, crs)
                f = tiles_rast(lay$fid, cs$ext, crs)
                model = tiles_crw_model(dir, 2, fun)
                expect_error(.crw(x, a, f, model), msg, fixed = TRUE)
                for (tr in c(1, 100)) {
                    for (tc in c(2, 100)) {
                        expect_error(.crw(x, a, f, model, tile_rows = tr, tile_cols = tc), msg, fixed = TRUE,
                                     label = paste0("tile_rows = ", tr, ", tile_cols = ", tc))
                    }
                }
                expect_error(.crw(x, a, f, tiles_crw_model(dir, 0, fun), tile_rows = 1, tile_cols = 2), msg, fixed = TRUE)
            }
        })
    }
}


# A cell with 0 for some of the moves out of it has possible movement. A vectorized function that gives 0 for every
# move out of the cell at row 1, column 2, except the move to the west
tiles_zero_some = function(edge, layers, args) {
    res = layers[[1]]
    v = (res[edge$from_cell] + 2 * res[edge$to_cell]) / edge$distance
    v[edge$from_cell == 2 & edge$to_cell != 1] = 0
    v
}

for (dir in c(4, 8)) {
    test_that(paste0(".rw() and .crw() build with 0 for some of the moves out of a cell, dir = ", dir), {
        res = matrix(seq(1, 4, length.out = 24), 4, 6)
        abs = matrix(0.02, 4, 6)
        fid = matrix(0.2, 4, 6)
        x = tiles_rast(res)
        a = tiles_rast(abs)
        f = tiles_rast(fid)

        model = .validate_model(.rw_model(fun = tiles_zero_some, kernel = dir, symmetric = FALSE, vectorized = TRUE), "direct")
        tv = .tr_vals(x, model$fun, dir, args = model$args, vectorized = TRUE)
        expect_identical(sum(tv == 0, na.rm = TRUE), if (dir == 4) 2L else 4L)

        ref = .rw(x, a, f, model)
        expected = tiles_ref_wrap(res, abs, fid, tv, dir)
        entry = matrix(FALSE, nrow(ref), ncol(ref))
        entry[cbind(ref@i + 1L, rep(seq_len(ncol(ref)), diff(ref@p)))] = TRUE
        expect_identical(entry, expected$entry)
        expect_equal(as.matrix(ref), expected$m, tolerance = 1e-14, ignore_attr = TRUE)
        expect_identical(.rw(x, a, f, model, tile_rows = 1, tile_cols = 2), ref)

        for (kappa in c(0, 2)) {
            crw = .crw(x, a, f, tiles_crw_model(dir, kappa, tiles_zero_some))
            expect_false(anyNA(crw$tr@x))
            expect_equal(Matrix::rowSums(crw$tr), crw$abs, tolerance = 1e-14)
            expect_identical(.crw(x, a, f, tiles_crw_model(dir, kappa, tiles_zero_some), tile_rows = 1, tile_cols = 2), crw)
        }
    })
}
