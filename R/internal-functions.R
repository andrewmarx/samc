# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

# This file is for internal functions. They are subject to change and should not
# be used by users.


#' Neighbor cell offsets
#'
#' Linear cell index offsets from a cell to its neighbors, in the same direction
#' order used by `.tr_vals()`. Returns an `ncols` x `dir` matrix so that the
#' offsets can differ by column: on a global lonlat raster, `terra::focalValues()`
#' wraps columns across the antimeridian, so the W neighbors of the first column
#' are in the last column (same row), and vice versa for E neighbors.
#'
#' @noRd
.nb_offsets = function(x, dir) {
    ncols = terra::ncol(x)
    nb = .nb_steps(dir)

    offsets = matrix(nb$dr * ncols + nb$dc, nrow = ncols, ncol = dir, byrow = TRUE)

    if (isTRUE(terra::is.lonlat(x, global = TRUE))) {
        offsets[1, nb$dc == -1] = offsets[1, nb$dc == -1] + ncols
        offsets[ncols, nb$dc == 1] = offsets[ncols, nb$dc == 1] - ncols
    }

    offsets
}


#' Neighbor steps
#'
#' Row and column steps (`dr`, `dc`, integer vectors of length `dir`) from a
#' cell to each of its neighbors, in the direction order used by `.tr_vals()`:
#' NW, N, NE, W, E, SW, S, SE (or N, W, E, S for `dir = 4`). This order is
#' ascending in cell order.
#'
#' @noRd
.nb_steps = function(dir) {
    if (dir == 4) {
        list(dr = c(-1L, 0L, 0L, 1L), dc = c(0L, -1L, 1L, 0L))
    } else if (dir == 8) {
        list(dr = c(-1L, -1L, -1L, 0L, 0L, 1L, 1L, 1L), dc = c(-1L, 0L, 1L, -1L, 1L, -1L, 0L, 1L))
    } else {
        stop("Invalid directions", call. = FALSE)
    }
}


#' Tiles of a raster
#'
#' Split a raster of `nrows` x `ncols` cells into tiles of `tile_rows` rows and
#' `tile_cols` columns. Both sizes are clamped to the raster (`1:nrows` and
#' `1:ncols`); the tiles of the last row and column of tiles are smaller when
#' the sizes do not divide the raster evenly.
#'
#' Returns an integer matrix with one row per tile, in rows of tiles from top
#' to bottom and from left to right within a row of tiles. The columns are the
#' first and last raster row (`r1`, `r2`) and column (`c1`, `c2`) of the tile,
#' and of the tile plus a one cell halo on each side where those rows and
#' columns exist (`ra`, `rb`, `ca`, `cb`). The halo ranges stop at the map
#' edges; they do not wrap.
#'
#' @noRd
.tiles = function(nrows, ncols, tile_rows, tile_cols) {
    nrows = as.integer(nrows)
    ncols = as.integer(ncols)
    tile_rows = as.integer(max(1, min(tile_rows, nrows)))
    tile_cols = as.integer(max(1, min(tile_cols, ncols)))

    r1 = seq.int(1L, nrows, by = tile_rows)
    r2 = pmin(r1 + tile_rows - 1L, nrows)
    c1 = seq.int(1L, ncols, by = tile_cols)
    c2 = pmin(c1 + tile_cols - 1L, ncols)

    ri = rep(seq_along(r1), each = length(c1))
    ci = rep(seq_along(c1), times = length(r1))

    cbind(r1 = r1[ri], r2 = r2[ri], c1 = c1[ci], c2 = c2[ci],
          ra = pmax(1L, r1 - 1L)[ri], rb = pmin(nrows, r2 + 1L)[ri],
          ca = pmax(1L, c1 - 1L)[ci], cb = pmin(ncols, c2 + 1L)[ci])
}


#' Neighbor cells within a slab
#'
#' For destination cells at slab rows `drow` and columns `dcol`, the slab cell
#' index (row-major, 1-based) of the neighbor one step of `dr` rows and `dc`
#' columns away, or NA where that neighbor is outside the slab. With `wrap`,
#' columns wrap around (global lonlat rasters), so only rows can fall outside.
#'
#' @noRd
.slab_nb = function(drow, dcol, dr, dc, nh, ncols, wrap) {
    qr = drow + dr
    qc = dcol + dc
    if (wrap) qc = (qc - 1L) %% ncols + 1L

    q = (qr - 1L) * ncols + qc
    q[qr < 1L | qr > nh | qc < 1L | qc > ncols] = NA
    q
}


#' Sort entry slots by row index
#'
#' `slot_x` (values) and `slot_i` (row indices) are slot x column matrices for
#' some matrix columns, NA in `slot_i` marking an empty slot. Returns the values
#' and indices with each column's slots sorted by row index, empty slots last,
#' as vectors in the same column-major layout.
#'
#' @noRd
.sort_slots = function(slot_x, slot_i) {
    o = order(rep(seq_len(ncol(slot_i)), each = nrow(slot_i)), slot_i)
    list(x = slot_x[o], i = slot_i[o])
}


#' Merge entry slots with the same row index
#'
#' `slot_x` (values) and `slot_i` (row indices) are vectors of `k` slots per
#' matrix column, column-major, sorted by row index within each column (as from
#' `.sort_slots()`), NA in `slot_i` marking an empty slot. The values of each
#' run of slots in a column with the same row index are added, in slot order,
#' into the first slot of the run, and the other slots of the run are emptied
#' (NA value and row index).
#'
#' @noRd
.merge_slots = function(slot_x, slot_i, k) {
    n = length(slot_i)
    pos = seq_len(n)

    same = c(FALSE, slot_i[-1L] == slot_i[-n]) & (pos - 1L) %% k != 0L
    same[is.na(same)] = FALSE
    head = cummax(pos * !same) # first slot of the run of each slot
    off = pos - head

    for (o in seq_len(max(0L, off))) {
        idx = which(off == o)
        slot_x[head[idx]] = slot_x[head[idx]] + slot_x[idx]
    }
    slot_x[same] = NA
    slot_i[same] = NA

    list(x = slot_x, i = slot_i)
}


#' Build a dgCMatrix
#'
#' Create an `n` x `n` dgCMatrix directly from its slots
#'
#' @param p Integer vector of column pointers (0-based, length `n + 1`)
#' @param i Integer vector of row indices (0-based)
#' @param x Numeric vector of values
#' @param n Number of rows/columns
#' @noRd
.csc = function(p, i, x, n) {
    mat = new("dgCMatrix")
    mat@Dim = c(as.integer(n), as.integer(n))

    mat@p = p
    mat@i = i
    mat@x = x

    mat
}


#' RW function
#'
#' An internal function for creating the matrix for RW and SSF samc objects.
#' States are the non-NA cells of the map, numbered in cell order.
#'
#' The matrix is built in rectangular tiles of the raster (see `.tiles()`).
#' This function does all of the raster access and bookkeeping; each tile is
#' handed to `.rw_block()` as plain vectors, with a one cell halo on each side
#' (on a global lonlat raster, the halo column at the map edge is taken from
#' the other side of the map), and the CSC columns it returns are copied into
#' the preallocated result.
#'
#' Full width tiles cover a contiguous range of matrix columns, so their
#' columns are appended in order and the column pointers follow from the
#' returned counts. Otherwise a tile's columns are not contiguous, so the
#' number of entries of every column is counted before the build (a scan of
#' the transition values in strips of whole rows), giving the column pointers
#' up front, and each tile's entries are written straight to their columns.
#'
#' On a global lonlat raster with two columns, the W and E neighbors of a cell
#' are the same cell (as are the NW and NE, and the SW and SE neighbors). The
#' movement probabilities of the two steps to that cell are added into one
#' matrix entry.
#'
#' A state with no non-zero transition values out of it (none at all, or all
#' 0) has nothing to normalize its movement probability
#' (`1 - fidelity - absorption`) by. If that probability is not 0 (see
#' `.rw_block()`), the build stops with an error naming the first such cell in
#' cell order: the rest of the tiles covering its raster rows are built first,
#' so the same cell is named for every tile size.
#'
#' @param x A SpatRaster with the data for the transition function
#' @param absorption A SpatRaster with the total absorption
#' @param fidelity A SpatRaster with the fidelity
#' @param model The model. Uses `name`, `fun`, the number of neighbors, `args` (`NULL` for SSF lists), and for
#' SSF, `ssc`
#' @param tile_rows,tile_cols Tile height and width in cells, clamped to the
#' raster. `tile_cols = NULL` is the full raster width; `tile_rows = NULL` is
#' `block_cells %/% tile_cols` (at least one).
#' @param block_cells Approximate number of cells per block: the default tile
#' size, the strip size of the scans, and twice the number of tile cells
#' between garbage collections. The tile temporaries are about 1 kB per cell at
#' `dir = 8`.
#'
#' @return A dgCMatrix
#' @noRd
.rw = function(x, absorption, fidelity, model, tile_rows = NULL, tile_cols = NULL, block_cells = 2e4) {
    dir = as.integer(.model_dir(model))

    if (model$name == "RW") {
        tr = .tr_vals(x, model$fun, dir, args = model$args, vectorized = isTRUE(model$vectorized))
    } else if (model$name == "SSF") {
        tr = .tr_vals(x, model$fun, dir, ssc = model$ssc, args = model$args)
    } else {
        stop("Unexpected model in .rw()", call. = FALSE)
    }

    nrows = as.integer(terra::nrow(x))
    ncols = as.integer(terra::ncol(x))
    row_tr = as.numeric(ncols) * dir # tr values per raster row (double, so that tr indices can't overflow)
    nb = .nb_steps(dir)
    wrap = isTRUE(terra::is.lonlat(x, global = TRUE))

    # On a global lonlat raster with two columns, the W and E neighbors of a cell are the same cell (as are the NW and
    # NE, and the SW and SE neighbors), so two steps out of a source can reach the same destination. Their entries are
    # combined into one (see .rw_block()).
    merge = wrap && ncols == 2L

    tile_cols = if (is.null(tile_cols)) ncols else as.integer(max(1, min(tile_cols, ncols)))
    if (is.null(tile_rows)) tile_rows = max(1, block_cells %/% tile_cols)
    tiles = .tiles(nrows, ncols, tile_rows, tile_cols)
    full = tile_cols == ncols # every tile is full width

    blocks = .tiles(nrows, ncols, block_cells %/% ncols, ncols) # blocks of whole rows for the scan

    # State numbers (1-based in cell order, 0 for NA cells), and the number of non-zeros: a diagonal entry per state
    # plus an entry per transition value out of a state. Transition values are NA wherever the destination is NA or
    # off the map (see .tr_vals()). A blocked scan rather than terra::cells(), which reads the whole raster at once.
    #
    # For full width tiles, the count is an upper bound: transition values out of a state with a non-finite
    # 1 - fidelity - absorption give no entry, nor do steps combined with another step (`merge`), and the arrays are
    # trimmed after the build. Otherwise, the count of each destination cell (`cnt`, in cell order) is exact, since it
    # gives the column pointers.
    state = integer(nrows * ncols)
    nstates = 0L
    nnz = 0
    if (!full) {
        cnt = integer(nrows * ncols)
        nb_off = .nb_offsets(x, dir)
    }
    for (s in seq_len(nrow(blocks))) {
        r1 = blocks[s, "r1"]
        r2 = blocks[s, "r2"]

        valid = !is.na(terra::values(x, mat = FALSE, row = r1, nrows = r2 - r1 + 1L))
        k = sum(valid)
        if (k > 0L) {
            cells = ((r1 - 1L) * ncols + 1L):(r2 * ncols)
            state[cells][valid] = nstates + seq_len(k)

            if (full) {
                # Transition values of the block, less those out of NA cells
                t0 = (r1 - 1) * row_tr
                na_tr = t0 + rep((which(!valid) - 1) * dir, each = dir) + seq_len(dir)
                nnz = nnz + k + sum(!is.na(tr[(t0 + 1):(r2 * row_tr)])) - sum(!is.na(tr[na_tr]))
            } else {
                # The diagonal entry of each state, and an entry in the destination cell of each transition value out
                # of a state with a finite 1 - fidelity - absorption. The destination is the source plus the cell
                # offset of the step (see .nb_offsets()); for a fixed step, no two sources share a destination. With
                # `merge`, a step to the destination of an earlier step with a transition value adds no entry.
                cnt[cells] = cnt[cells] + valid
                fid = terra::values(fidelity, mat = FALSE, row = r1, nrows = r2 - r1 + 1L)
                abs = terra::values(absorption, mat = FALSE, row = r1, nrows = r2 - r1 + 1L)
                src = cells[valid & is.finite(1 - fid - abs)]
                scol = (src - 1L) %% ncols + 1L
                t0 = (src - 1) * dir
                for (j in seq_len(dir)) {
                    ok = !is.na(tr[t0 + j])
                    if (merge) {
                        for (j0 in seq_len(j - 1L)) ok = ok & !(nb_off[scol, j0] == nb_off[scol, j] & !is.na(tr[t0 + j0]))
                    }
                    d = src[ok] + nb_off[scol[ok], j]
                    cnt[d] = cnt[d] + 1L
                }
                rm(fid, abs, src, scol, t0, ok, d)
            }
            rm(cells)
        }
        nstates = nstates + k
    }
    rm(valid)

    if (!full) {
        if (length(cnt) != length(state)) {
            stop("Unexpected number of matrix entries in .rw(). Please report with a minimum reproducible example.",
                call. = FALSE)
        }
        cnt = cnt[state != 0L]
        nnz = sum(as.numeric(cnt))
    }
    if (nnz > .Machine$integer.max) stop("Too many non-zero entries for a dgCMatrix", call. = FALSE)

    invisible(gc(full = FALSE)) # drop the scan garbage before the large allocations

    mat_x = numeric(nnz)
    mat_i = integer(nnz)
    if (full) {
        mat_p = integer(nstates + 1L)
    } else {
        mat_p = c(0L, cumsum(cnt))
        rm(cnt)
    }
    pos = 0L # entries written so far (full width tiles)
    col_pos = 0L # columns (states) written so far (full width tiles)
    since_gc = 0 # destination cells built since the last garbage collection
    bad = Inf # first cell (in cell order) with movement probability but no non-zero transition values (see .rw_block())
    bad_r1 = NA # first raster row of the tiles where it was found

    for (t in seq_len(nrow(tiles))) {
        r1 = tiles[t, "r1"]
        r2 = tiles[t, "r2"]
        c1 = tiles[t, "c1"]
        c2 = tiles[t, "c2"]
        ra = tiles[t, "ra"]
        rb = tiles[t, "rb"]
        ca = tiles[t, "ca"]
        cb = tiles[t, "cb"]

        # Once such a cell is found, the rest of its row of tiles (the same raster rows) is still checked, so that
        # the first one in cell order is reported for every tile size
        if (is.finite(bad) && r1 != bad_r1) break

        # Halo columns taken from the other side of the map
        wl = wrap && c1 == 1L
        wr = wrap && c2 == ncols

        if (ca == 1L && cb == ncols) {
            # Whole raster rows, contiguous in cell order, plus any halo columns from the other side of the map
            nw = ncols + wl + wr
            slab_tr = .wrap_cols(tr[((ra - 1) * row_tr + 1):(rb * row_tr)], dir, rb - ra + 1L, wl, wr)
            slab_state = .wrap_cols(state[((ra - 1L) * ncols + 1L):(rb * ncols)], 1L, rb - ra + 1L, wl, wr)
        } else {
            slab_cols = c(if (wl) ncols, ca:cb, if (wr) 1L)
            nw = length(slab_cols)
            cells = rep((ra:rb - 1L) * ncols, each = nw) + slab_cols
            slab_tr = tr[rep((cells - 1) * dir, each = dir) + seq_len(dir)]
            slab_state = state[cells]
            rm(cells)
        }

        blk = .rw_block(
            tr = slab_tr,
            fid = .slab_vals(fidelity, ra, rb, ca, cb, wl, wr),
            abs = .slab_vals(absorption, ra, rb, ca, cb, wl, wr),
            state = slab_state,
            ncols = nw,
            dest_rows = c(r1, r2) - ra + 1L,
            dest_cols = c(c1, c2) - ca + 1L + wl,
            dr = nb$dr,
            dc = nb$dc,
            merge = merge)
        rm(slab_tr, slab_state)

        if (!is.null(blk$bad)) {
            # Slab row and column to raster cell (a destination is never in a halo column from the other side)
            bad = min(bad, (ra + blk$bad[1] - 2) * ncols + ca + blk$bad[2] - 1L - wl)
            bad_r1 = r1
        }

        m = length(blk$x)
        if (full) {
            if (m > 0L) {
                idx = pos + seq_len(m)
                mat_x[idx] = blk$x
                mat_i[idx] = blk$i
            }
            ns = length(blk$p)
            mat_p[col_pos + 1L + seq_len(ns)] = pos + cumsum(blk$p)
            pos = pos + m
            col_pos = col_pos + ns
        } else if (m > 0L) {
            start = mat_p[blk$j]
            if (any(mat_p[blk$j + 1L] - start != blk$p)) {
                stop("Unexpected number of matrix entries in .rw(). Please report with a minimum reproducible example.",
                    call. = FALSE)
            }

            # Each entry goes to the start of its column plus its place within the column
            idx = rep(start - (cumsum(blk$p) - blk$p), blk$p) + seq_len(m)
            mat_x[idx] = blk$x
            mat_i[idx] = blk$i
            rm(start)
        }
        rm(blk)

        # Collect the tile garbage once the tiles since the last collection have half a block of cells: after
        # every tile of the default size, and less often for small tiles
        since_gc = since_gc + as.numeric(r2 - r1 + 1L) * (c2 - c1 + 1L)
        if (since_gc >= block_cells / 2) {
            invisible(gc(full = FALSE))
            since_gc = 0
        }
    }

    if (is.finite(bad)) {
        stop(sprintf(paste0(
            "The cell at row %d, column %d of the map has no possible movement (the transition function gives no ",
            "non-zero values for moves to other cells, e.g. because all of its neighbors are NA), but its fidelity and ",
            "absorption do not sum to 1. Cells with no possible movement must have fidelity + absorption = 1."),
            as.integer((bad - 1) %/% ncols + 1), as.integer((bad - 1) %% ncols + 1)), call. = FALSE)
    }

    if (full && pos < nnz) {
        length(mat_x) = pos
        length(mat_i) = pos
    }

    .csc(mat_p, mat_i, mat_x, nstates)
}


#' Values of a slab of a raster
#'
#' The values of the cells of raster rows `ra:rb` and columns `ca:cb`,
#' row-major, with the last raster column added on the left (`wl`) and the
#' first raster column added on the right (`wr`): the halo columns of a tile at
#' the edge of a global lonlat raster.
#'
#' @noRd
.slab_vals = function(r, ra, rb, ca, cb, wl, wr) {
    nh = rb - ra + 1L
    v = terra::values(r, mat = FALSE, row = ra, nrows = nh, col = ca, ncols = cb - ca + 1L)

    if (wl || wr) {
        ncols = terra::ncol(r)
        if (ca == 1L && cb == ncols) return(.wrap_cols(v, 1L, nh, wl, wr))

        v = matrix(v, ncol = nh)
        if (wl) v = rbind(terra::values(r, mat = FALSE, row = ra, nrows = nh, col = ncols, ncols = 1L), v)
        if (wr) v = rbind(v, terra::values(r, mat = FALSE, row = ra, nrows = nh, col = 1L, ncols = 1L))
        dim(v) = NULL
    }

    v
}


#' Wrap the columns of a slab of whole raster rows
#'
#' `v` holds `nh` whole raster rows, row-major, with `k` values per cell.
#' Returns `v` with the last cell of each row added on the left (`wl`) and the
#' first cell of each row added on the right (`wr`): the halo columns of a tile
#' at the edge of a global lonlat raster.
#'
#' @noRd
.wrap_cols = function(v, k, nh, wl, wr) {
    if (!wl && !wr) return(v)

    dim(v) = c(length(v) %/% nh, nh)
    w = nrow(v)
    v = rbind(if (wl) v[(w - k + 1L):w, , drop = FALSE], v, if (wr) v[seq_len(k), , drop = FALSE], deparse.level = 0)
    dim(v) = NULL
    v
}


#' RW matrix block
#'
#' Build the CSC columns of the RW/SSF matrix for the destination cells of one
#' tile. Takes only plain data and does no raster access, so that it can be
#' ported to C++ or used on standalone tiles.
#'
#' The caller supplies a slab of `nh` rows of `ncols` cells, row-major. The
#' destinations are the cells of slab rows `dest_rows[1]:dest_rows[2]` and
#' columns `dest_cols[1]:dest_cols[2]`. Entries come from the neighbors of the
#' destinations, so the slab must include a one cell halo: every map row and
#' column within one cell of the destinations. Cells beyond the slab are
#' treated as off the map. A halo column may come from anywhere on the map
#' (e.g. the other side of a global lonlat raster), so the slab is in cell
#' order except possibly across its first and last columns.
#'
#' @param tr Transition values of the slab cells, `dir` per cell, in slab order
#' and the direction order of `dr`/`dc` (as from `.tr_vals()`). NA where there
#' is no transition.
#' @param fid,abs Fidelity and absorption of the slab cells
#' @param state Integer state number of each slab cell, 0 if the cell is not a
#' state. These are the (1-based) matrix row and column numbers, so they can be
#' global. They must be ascending in slab order, halo columns excepted, for
#' the row indices of each column to come out sorted.
#' @param ncols Number of slab columns
#' @param dest_rows,dest_cols First and last destination row and column, as
#' slab rows and columns
#' @param dr,dc Integer row and column steps from a cell to its neighbors, in
#' ascending cell order and with every step's opposite included (see
#' `.nb_steps()`)
#' @param merge Whether two neighbors of a destination can be the same slab
#' state (a global lonlat raster with two columns, where a halo column holds
#' the same cells as another column of the slab). The entries of each column are then
#' sorted, and entries with the same row index are added into one.
#'
#' @return A list with the CSC columns of the destination cells that are
#' states (`state != 0`), in slab order: `j`, the column (state) numbers;
#' `p`, the number of entries in each column (integer); `i`, the row indices,
#' 0-based (`state - 1`); and `x`, the values. Within each column the row
#' indices are ascending. If a destination state has no non-zero transition
#' values (their sum is 0: none at all, or all 0) while its `1 - fid - abs` is
#' finite and not 0 (beyond `sqrt(.Machine$double.eps)`), its movement
#' probability cannot be normalized and its matrix row would not sum to 1; the
#' list then also has `bad`, the slab row and column of the first such
#' destination in slab order. The caller raises the error. A state whose
#' transition values are all 0 and whose `1 - fid - abs` is 0 (within that
#' tolerance) has an entry of 0 for each of them.
#' @noRd
.rw_block = function(tr, fid, abs, state, ncols, dest_rows, dest_cols, dr, dc, merge = FALSE) {
    dir = length(dr)
    nh = length(state) %/% ncols

    # Cells that are not states give no entries
    vals = 1 - fid - abs
    vals[!is.finite(vals) | state == 0L] = NA

    # Row sums of the transition values of each slab cell, added in direction order (colSums() rounds differently)
    rs = numeric(length(state))
    for (j in seq_len(dir)) {
        t = tr[seq.int(j, by = dir, length.out = length(state))]
        t[is.na(t)] = 0
        rs = rs + t
    }

    dcols = dest_cols[1]:dest_cols[2]
    ndc = length(dcols)
    drow = rep(dest_rows[1]:dest_rows[2], each = ndc)
    dcol = rep(dcols, length.out = length(drow))
    dest = if (ndc == ncols) ((dest_rows[1] - 1L) * ncols + 1L):(dest_rows[2] * ncols) else (drow - 1L) * ncols + dcol
    n = length(dest)

    # Destination states with no non-zero transition values to normalize by, but movement probability (1 - fid - abs)
    # to distribute. For cells that are not states, or have a non-finite 1 - fid - abs, vals is NA and they are skipped.
    bad = which(rs[dest] == 0)
    bad = bad[which(base::abs(vals[dest[bad]]) > sqrt(.Machine$double.eps))]
    bad = if (length(bad) > 0L) c(drow[bad[1]], dcol[bad[1]])

    # A state whose transition values are all 0 is normalized by 1, so that its transition values give entries of 0
    rs[which(rs == 0)] = 1

    # Gather by destination: the column of a destination has an entry for each neighbor k that is a source, using
    # the neighbor's transition value in the opposite direction, opp[k]. The first h neighbors come before the
    # destination in cell order, so with the diagonal entry in slot h + 1 the dir + 1 slots of a column are in
    # ascending row order (except next to halo columns, sorted below).
    opp = match(paste(-dr, -dc), paste(dr, dc))
    h = sum(dr < 0L | (dr == 0L & dc < 0L))

    slot_x = matrix(NA_real_, dir + 1L, n) # values, one column per destination
    slot_i = matrix(NA_integer_, dir + 1L, n) # row numbers (source states), NA for no entry
    for (k in seq_len(dir)) {
        q = .slab_nb(drow, dcol, dr[k], dc[k], nh, ncols, FALSE)
        tq = tr[(q - 1L) * dir + opp[k]]
        iq = state[q]
        iq[is.na(tq) | is.na(vals[q])] = NA

        slot = k + (k > h)
        slot_x[slot, ] = (-tq * vals[q]) / rs[q]
        slot_i[slot, ] = iq
    }
    slot_x[h + 1L, ] = 1 - fid[dest]
    slot_i[h + 1L, ] = state[dest]

    # Destination columns next to a halo column, whose neighbors in that column (NW/W/SW or NE/E/SE) may be out of
    # cell order
    sc = c(if (dest_cols[1] > 1L) dest_cols[1], if (dest_cols[2] < ncols) dest_cols[2])
    if (merge) {
        # Every column, so that the entries of a source are next to each other, and those combined
        s = .sort_slots(slot_x, slot_i)
        s = .merge_slots(s$x, s$i, dir + 1L)
        slot_x[] = s$x
        slot_i[] = s$i
        rm(s)
    } else if (length(sc) > 0L) {
        wc = which(dcol %in% sc)
        s = .sort_slots(slot_x[, wc, drop = FALSE], slot_i[, wc, drop = FALSE])
        slot_x[, wc] = s$x
        slot_i[, wc] = s$i
        rm(s)
    }

    is_col = state[dest] != 0L
    keep = !is.na(slot_i) & rep(is_col, each = dir + 1L)
    p = as.integer(colSums(keep))[is_col]
    x = slot_x[keep]
    rm(slot_x)
    i = slot_i[keep] - 1L

    list(j = state[dest][is_col], p = p, i = i, x = x, bad = bad)
}


#' CRW function
#'
#' An internal function for creating the matrix for CRW samc objects. States
#' are the edges of the map (a cell and the heading it is left with) rather
#' than the cells: the (cell, direction) pairs with a finite transition value,
#' numbered in that order.
#'
#' The matrix is built in rectangular tiles of the raster (see `.tiles()`), as
#' in `.rw()`. Each tile is handed to `.crw_block()` with a one cell halo on
#' each side (on a global lonlat raster, the halo column at the map edge is
#' taken from the other side of the map) and the global edge number of each
#' slab cell and direction. The matrix columns of a tile are the edges leaving
#' its cells.
#'
#' Full width tiles cover a contiguous range of edges, so their columns are
#' appended in order and the column pointers follow from the returned counts;
#' their edges are numbered on from the number of edges before each raster row.
#' Otherwise the column pointers are found before the build, from the number
#' of entries of each column (the same for every edge leaving a cell), and each
#' tile's entries are written straight to their columns; edges are numbered on
#' from the number of edges before each cell.
#'
#' A cell with entries (finite `1 - fidelity - absorption`) and no edge with a
#' non-zero transition value leaving it is an error.
#'
#' @param x A SpatRaster with the data for the transition function
#' @param absorption A SpatRaster with the total absorption
#' @param fidelity A SpatRaster with the fidelity
#' @param model The model list. Uses `fun`, the number of neighbors, `args` (`NULL` for CRW lists), `kappa`, and
#' `kappa_mode`
#' @param tile_rows,tile_cols Tile height and width in cells, clamped to the
#' raster. `tile_cols = NULL` is the full raster width; `tile_rows = NULL` is
#' `block_entries %/% ((dir + 1) * dir * tile_cols)` (at least one).
#' @param block_entries Approximate number of entry slots per block: the
#' default tile size, and twice the number of tile slots between garbage
#' collections. A tile has `(dir + 1) * dir` slots per cell.
#'
#' @return A list with the matrix (`tr`, a dgCMatrix), a two column matrix
#' with the cell and heading of each state (`crw`), the normalized transition
#' values as a `dir` x cells matrix (`prob`), and the absorption for each state
#' (`abs`)
#' @noRd
.crw = function(x, absorption, fidelity, model, tile_rows = NULL, tile_cols = NULL, block_entries = 2.5e5) {
    dir = as.integer(.model_dir(model))
    tr = .tr_vals(x, model$fun, dir, args = model$args)

    nrows = as.integer(terra::nrow(x))
    ncols = as.integer(terra::ncol(x))
    ncell = nrows * ncols
    row_tr = as.numeric(ncols) * dir # tr values per raster row (double, so that tr indices can't overflow)
    nb = .nb_steps(dir)
    wrap = isTRUE(terra::is.lonlat(x, global = TRUE))
    kappa_raster = model$kappa_mode == "raster"
    slots = (dir + 1L) * dir # entry slots per tile cell

    tile_cols = if (is.null(tile_cols)) ncols else as.integer(max(1, min(tile_cols, ncols)))
    if (is.null(tile_rows)) tile_rows = max(1, block_entries %/% (slots * tile_cols))
    tiles = .tiles(nrows, ncols, tile_rows, tile_cols)
    full = tile_cols == ncols # every tile is full width

    # Cosine of the turn angle between each pair of headings, in direction order. The heading of a step is (dc, -dr),
    # i.e. x to the right and y up. The von Mises weights only need the cosine, so the angle itself (the acos() of
    # this) is never calculated.
    heading = cbind(nb$dc, -nb$dr)
    mag = sqrt(rowSums(heading^2))
    cos_mat = tcrossprod(heading) / tcrossprod(mag)

    # Cells with entries (finite 1 - fidelity - absorption), and the cell and direction of each edge
    abs_all = terra::values(absorption, mat = FALSE)
    has_entries = is.finite(1 - terra::values(fidelity, mat = FALSE) - abs_all)
    e = which(is.finite(tr))
    nedges = length(e)
    cell = (e - 1L) %/% dir + 1L
    d = e - (cell - 1L) * dir
    rm(e)

    # Edges before each raster row (full width tiles)
    if (full) row_base = c(0L, cumsum(tabulate((cell - 1L) %/% ncols + 1L, nrows)))

    # Number of non-zeros: each column (p2, dv) has an entry for each edge into p2 from a cell with entries, plus the
    # diagonal if p2 has entries itself. The whole map is treated as one slab to find where each edge goes.
    from = has_entries[cell]
    src = cell[from]
    dd = d[from]
    dest = .slab_nb((src - 1L) %/% ncols + 1L, (src - 1L) %% ncols + 1L, nb$dr[dd], nb$dc[dd], nrows, ncols, wrap)
    indeg = tabulate(dest, ncell)
    rm(src, dd, dest)
    ecnt = tabulate(cell, ncell) # edges leaving each cell

    # Edges with a non-zero transition value leaving each cell
    z = which(tr == 0)
    moves = if (length(z) > 0L) ecnt - tabulate((z - 1L) %/% dir + 1L, ncell) else ecnt
    rm(z)

    # Cells with entries and no edge with a non-zero transition value leaving them (no possible movement): with no
    # edge, the cell has no state; with edges whose values are all 0, the transition values of its edges cannot be
    # normalized. These cells are an error whatever their fidelity and absorption. Note: CRW models do not support these
    # cells. Supporting them would take one state without a heading for each such cell, with its fidelity on the
    # diagonal, as in the RW model (which allows them when fidelity + absorption = 1), and a place for that state in
    # `crw_map` and in the heading probabilities (`prob`).
    bad = match(TRUE, has_entries & moves == 0L)
    rm(moves)
    if (!is.na(bad)) {
        stop(sprintf(paste0(
            "The cell at row %d, column %d of the map has no possible movement (the transition function gives no ",
            "non-zero values for moves to other cells, e.g. because all of its neighbors are NA). CRW models do not ",
            "currently support cells with no possible movement, whatever their fidelity and absorption."),
            as.integer((bad - 1) %/% ncols + 1), as.integer((bad - 1) %% ncols + 1)), call. = FALSE)
    }

    col_cnt = indeg + has_entries # entries in each column of the edges leaving each cell
    rm(indeg)
    nnz = sum(as.numeric(ecnt) * col_cnt)
    if (nnz > .Machine$integer.max) stop("Too many non-zero entries for a dgCMatrix", call. = FALSE)

    if (full) rm(ecnt, col_cnt)

    # The cell (as its index among cells with entries) and direction of each state: filled for the edges of cells
    # with entries, in order, and left as 0 in the remaining rows at the end
    crw_map = matrix(0L, nrow = nedges, ncol = 2)
    m = sum(from)
    crw_map[seq_len(m), 1] = cumsum(has_entries)[cell[from]]
    crw_map[seq_len(m), 2] = d[from]
    rm(cell, d, from, has_entries)
    abs_out = abs_all[terra::cells(x)[crw_map[, 1]]]
    rm(abs_all)

    invisible(gc(full = FALSE)) # drop the scan garbage before the large allocations

    mat_x = numeric(nnz)
    mat_i = integer(nnz)
    if (full) {
        mat_p = integer(nedges + 1L)
    } else {
        # Column pointers (the edges of each cell are consecutive), and the edges before each cell
        mat_p = c(0L, cumsum(rep.int(col_cnt, ecnt)))
        rm(col_cnt)
        edge_base = cumsum(ecnt) - ecnt
        rm(ecnt)
    }
    pos = 0L # entries written so far
    col_pos = 0L # columns (states) written so far
    since_gc = 0 # entry slots built since the last garbage collection

    for (t in seq_len(nrow(tiles))) {
        r1 = tiles[t, "r1"]
        r2 = tiles[t, "r2"]
        c1 = tiles[t, "c1"]
        c2 = tiles[t, "c2"]
        ra = tiles[t, "ra"]
        rb = tiles[t, "rb"]
        ca = tiles[t, "ca"]
        cb = tiles[t, "cb"]

        # Halo columns taken from the other side of the map
        wl = wrap && c1 == 1L
        wr = wrap && c2 == ncols

        # The transition values of the slab cells, and their edge numbers: NA for non-edges, otherwise counting on
        # from the edges before the first slab row (whole raster rows) or before each slab cell
        if (ca == 1L && cb == ncols) {
            # Whole raster rows, contiguous in cell order, plus any halo columns from the other side of the map
            nh = rb - ra + 1L
            nw = ncols + wl + wr
            ts = tr[((ra - 1) * row_tr + 1):(rb * row_tr)]
            ev = is.finite(ts)
            edge = rep(NA_integer_, length(ts))
            edge[ev] = (if (full) row_base[ra] else edge_base[(ra - 1L) * ncols + 1L]) + seq_len(sum(ev))
            rm(ev)
            ts = .wrap_cols(ts, dir, nh, wl, wr)
            edge = .wrap_cols(edge, dir, nh, wl, wr)
        } else {
            # The edges before each cell, plus the rank of the direction among the edges of the cell
            slab_cols = c(if (wl) ncols, ca:cb, if (wr) 1L)
            nw = length(slab_cols)
            cells = rep((ra:rb - 1L) * ncols, each = nw) + slab_cols
            ts = tr[rep((cells - 1) * dir, each = dir) + seq_len(dir)]
            ev = is.finite(ts)
            cs = cumsum(ev)
            edge = rep(edge_base[cells] - c(0L, cs[seq_len(length(cells) - 1L) * dir]), each = dir) + cs
            edge[!ev] = NA
            rm(cells, ev, cs)
        }

        kappa = model$kappa
        if (kappa_raster) kappa = .slab_vals(kappa, ra, rb, ca, cb, wl, wr)

        blk = .crw_block(
            tr = ts,
            edge = edge,
            fid = .slab_vals(fidelity, ra, rb, ca, cb, wl, wr),
            abs = .slab_vals(absorption, ra, rb, ca, cb, wl, wr),
            kappa = kappa,
            cos_mat = cos_mat,
            ncols = nw,
            dest_rows = c(r1, r2) - ra + 1L,
            dest_cols = c(c1, c2) - ca + 1L + wl,
            dr = nb$dr,
            dc = nb$dc)
        rm(ts, edge, kappa)

        m = length(blk$x)
        ns = length(blk$p)
        if (full) {
            if (m > 0L) {
                idx = pos + seq_len(m)
                mat_x[idx] = blk$x
                mat_i[idx] = blk$i
            }
            mat_p[col_pos + 1L + seq_len(ns)] = pos + cumsum(blk$p)
        } else if (ns > 0L) {
            start = mat_p[blk$j]
            if (any(mat_p[blk$j + 1L] - start != blk$p)) {
                stop("Unexpected number of matrix entries in .crw(). Please report with a minimum reproducible example.",
                    call. = FALSE)
            }

            # Each entry goes to the start of its column plus its place within the column
            if (m > 0L) {
                idx = rep(start - (cumsum(blk$p) - blk$p), blk$p) + seq_len(m)
                mat_x[idx] = blk$x
                mat_i[idx] = blk$i
            }
            rm(start)
        }
        pos = pos + m
        col_pos = col_pos + ns
        rm(blk)

        # Collect the tile garbage once the tiles since the last collection have half a block of entry slots: after
        # every tile of the default size, and less often for small tiles
        since_gc = since_gc + as.numeric(r2 - r1 + 1L) * (c2 - c1 + 1L) * slots
        if (since_gc >= block_entries / 2) {
            invisible(gc(full = FALSE))
            since_gc = 0
        }
    }

    if (pos != nnz || col_pos != nedges) {
        stop("Unexpected number of matrix entries in .crw(). Please report with a minimum reproducible example.",
            call. = FALSE)
    }

    # Normalized transition values. Computed after the tiles, which gave a lower memory peak.
    dim(tr) = c(dir, ncell)
    tr = tr / rep(colSums(tr, na.rm = TRUE), each = dir)

    list(tr = .csc(mat_p, mat_i, mat_x, nedges), crw = crw_map, prob = tr, abs = abs_out)
}


#' CRW matrix block
#'
#' Build the CSC columns of the CRW matrix for the edges (states) leaving the
#' destination cells of one tile. Takes only plain data and does no raster
#' access, so that it can be ported to C++ or used on standalone tiles.
#'
#' The slab, destination and halo requirements are the same as for
#' `.rw_block()`.
#'
#' The entry from row edge (q, dd), which enters destination cell p2 from
#' neighbor q, to column edge (p2, dv) is
#' `-tr[p2, dv] * w(dd, dv) * (1 - fid[q] - abs[q]) / rs`, where `w` is the
#' von Mises turn weight with the kappa of q and `rs` normalizes over the edges
#' leaving p2. The diagonal entry of column (p2, dv) is `1 - fid[p2]`.
#'
#' @param tr Transition values of the slab cells, `dir` per cell, in slab order
#' and the direction order of `dr`/`dc` (as from `.tr_vals()`)
#' @param edge Integer edge (state) number of each slab cell and direction,
#' laid out as `tr`, NA where that is not an edge. These are the (1-based)
#' matrix row and column numbers, so they can be global. They must be ascending
#' in slab order, halo columns excepted, for the row indices of each column to
#' come out sorted.
#' @param fid,abs Fidelity and absorption of the slab cells
#' @param kappa A single kappa, or the kappa of each slab cell
#' @param cos_mat `dir` x `dir` matrix of the cosine of the turn angle between
#' each pair of directions
#' @param ncols,dest_rows,dest_cols,dr,dc As for `.rw_block()`
#'
#' @return A list with the CSC columns of the edges leaving the destination
#' cells, in slab order and direction order within a cell: `j`, the column
#' (edge) numbers; `p`, the number of entries in each column (integer); `i`,
#' the row indices, 0-based (`edge - 1`); and `x`, the values. Within each
#' column the row indices are ascending.
#' @noRd
.crw_block = function(tr, edge, fid, abs, kappa, cos_mat, ncols, dest_rows, dest_cols, dr, dc) {
    dir = length(dr)
    nh = length(fid) %/% ncols

    # Cells without a finite value give no entries
    vals = 1 - fid - abs
    vals[!is.finite(vals)] = NA

    dcols = dest_cols[1]:dest_cols[2]
    ndc = length(dcols)
    drow = rep(dest_rows[1]:dest_rows[2], each = ndc)
    dcol = rep(dcols, length.out = length(drow))
    dest = if (ndc == ncols) ((dest_rows[1] - 1L) * ncols + 1L):(dest_rows[2] * ncols) else (drow - 1L) * ncols + dcol
    n = length(dest)

    # Neighbor k of a destination reaches it in direction opp[k]; the first h neighbors come before it in cell
    # order (see .rw_block())
    opp = match(paste(-dr, -dc), paste(dr, dc))
    h = sum(dr < 0L | (dr == 0L & dc < 0L))

    # The edges leaving the destination cells are the matrix columns. e2 is their numbers in column order (direction
    # within destination cell), NA where (p2, dv) is not an edge; t2 is their transition values as a destination x
    # direction matrix, NA where there is no edge.
    di = if (ndc == ncols) {
        ((dest[1] - 1L) * dir + 1L):(dest[n] * dir)
    } else {
        rep((dest - 1L) * dir, each = dir) + seq_len(dir)
    }
    e2 = edge[di]
    t2 = tr[di]
    rm(di)
    t2[is.na(e2)] = NA
    dim(t2) = c(dir, n)
    t2 = t(t2)

    # Edges with a non-zero transition value (FALSE where there is no edge), and the edges with a transition value of 0
    nz = !is.na(t2) & t2 != 0
    zero = which(!is.na(t2) & t2 == 0)

    # One matrix column per (destination, dv), one row per entry slot as in .rw_block(): the slots are ascending in
    # row (edge) number, since edges are numbered in cell order (except next to halo columns, sorted below)
    slot_x = matrix(NA_real_, dir + 1L, dir * n)
    slot_i = matrix(NA_integer_, dir + 1L, dir * n)
    for (k in seq_len(dir)) {
        dd = opp[k] # heading of the row edge (q, dd) from neighbor q into the destination
        q = .slab_nb(drow, dcol, dr[k], dc[k], nh, ncols, FALSE)
        eq = edge[(q - 1L) * dir + dd]
        eq[is.na(vals[q])] = NA
        kq = if (length(kappa) == 1L) kappa else kappa[q]

        # Von Mises weights are exp(kappa * cos(turn)) up to a constant that cancels when the row is normalized by
        # rs. Shifting by the smallest turn to an edge with a non-zero transition value (the largest cosine over those
        # edges leaving p2, 1 if there are none) makes the largest of their exp() factors exactly 1, so rows can't
        # underflow to 0/0 when straight ahead is unavailable (e.g., at the edge of the map) or has a transition value
        # of 0, and very large kappa converges to the smallest such turn.
        cm = cos_mat[dd, ]
        cmax = rep(-Inf, n)
        for (dv in seq_len(dir)) {
            u = nz[, dv] & cm[dv] > cmax
            cmax[u] = cm[dv]
        }
        cmax[cmax == -Inf] = 1

        # tr * exp(kappa * (cos - cos_max)), the row sum accumulated in dv order, then (-w * vals) / rs. Changing
        # the order of operations would change the values in the last bits. Edges with a transition value of 0 have a
        # weight of exactly 0: their shifted cosine can be positive, and its exp() can overflow to Inf.
        wt = t2 * exp(kq * (rep(cm, each = n) - cmax))
        wt[zero] = 0
        rs = numeric(n)
        for (dv in seq_len(dir)) {
            w = wt[, dv]
            w[is.na(w)] = 0
            rs = rs + w
        }

        ie = rep(eq, each = dir)
        ie[is.na(e2)] = NA

        slot = k + (k > h)
        slot_x[slot, ] = t((-wt * vals[q]) / rs)
        slot_i[slot, ] = ie
    }
    rm(wt, w, t2, nz, zero)

    ie = e2
    ie[rep(is.na(vals[dest]), each = dir)] = NA
    slot_x[h + 1L, ] = rep(1 - fid[dest], each = dir)
    slot_i[h + 1L, ] = ie

    # Edges leaving destination columns next to a halo column, whose neighbors in that column (NW/W/SW or NE/E/SE)
    # may be out of edge order
    sc = c(if (dest_cols[1] > 1L) dest_cols[1], if (dest_cols[2] < ncols) dest_cols[2])
    if (length(sc) > 0L) {
        wcell = which(dcol %in% sc)
        wc = rep((wcell - 1L) * dir, each = dir) + seq_len(dir)
        s = .sort_slots(slot_x[, wc, drop = FALSE], slot_i[, wc, drop = FALSE])
        slot_x[, wc] = s$x
        slot_i[, wc] = s$i
        rm(s)
    }

    is_col = !is.na(e2)
    keep = !is.na(slot_i)
    p = as.integer(colSums(keep))[is_col]
    x = slot_x[keep]
    rm(slot_x)
    i = slot_i[keep] - 1L

    list(j = e2[is_col], p = p, i = i, x = x)
}


#' Kernel matrix
#'
#' The 3x3 kernel matrix of a kernel with `dir` neighbors, with the cell at the
#' center. The value is 1 for each neighbor included in the kernel and 0 for
#' the center and the other cells.
#'
#' @param dir Either 4 or 8
#' @return A 3x3 numeric matrix
#' @noRd
.kernel_matrix = function(dir) {
    m = matrix(1, nrow = 3, ncol = 3)
    m[2, 2] = 0
    if (dir == 4) m[c(1, 3, 7, 9)] = 0

    m
}


#' Transition values
#'
#' Calculate the unnormalized transition value for every cell and direction.
#' The result is a vector with `dir` values per raster cell, in cell order.
#'
#' A user defined function is called as `fun(edge, layers, args)` once per
#' edge, and its return value is the transition value of the edge. `edge` is a
#' list of `from_cell` and `to_cell` (raster cell numbers, `to_cell` NA for an
#' off-map neighbor and wrapped where columns wrap, as in `.slab_nb()`),
#' `row_offset` and `col_offset` (the `.nb_steps()` steps), `kernel_index` (the
#' column-major index of the neighbor in a 3x3 matrix centered on the cell),
#' `weight` (the value of the kernel matrix for the neighbor, which is 1 for
#' every neighbor included in the kernel), and `distance` (the distance between
#' the cells). `layers` is a list with the values of each
#' layer of `data` in cell order, named with the layer names unless they are
#' all empty.
#'
#' With `vectorized = TRUE`, a user defined function is called once per
#' block and direction, with `edge` holding the same seven elements, in the same
#' order and with the same types, as vectors with one value per cell of the
#' block. The constant elements (`row_offset`, `col_offset`, `kernel_index`,
#' `weight`) are repeated to that length. Element `k` of each vector is the
#' value of the per-edge mode for the edge from the `k`th cell of the block.
#' The result must be a numeric vector of that length, or a logical vector of
#' that length that is all NA (no transitions); otherwise it is an error (see
#' `.vec_result()`). It is stored as a plain double vector. The first block in
#' which a direction has an edge between two non-NA cells is spot-checked for
#' that direction with `.vec_spot_check()`: `ceiling(100 / dir)` of those edges,
#' evenly spaced, are recalculated one at a time with `edge` subset to the edge,
#' and a value that differs from the vectorized value is an error. The sample
#' is deterministic and does not use the random number generator.
#'
#' A function wrapped by `.legacy_fun()` is instead called directly as
#' `fun(c(from, to))` with the values of the two cells. For RW/CRW models
#' (`ssc = NULL`) its value is divided by the distance between cells. For SSF
#' models it is multiplied by the distance raised to the power `ssc`. The
#' built-in functions are scaled by the distance in the same way.
#'
#' The value of an edge from or to an NA cell of the first layer, or to an
#' off-map neighbor, is NA for every function.
#'
#' @param data A SpatRaster
#' @param fun A function of the form `function(edge, layers, args)`, a function
#' wrapped by `.legacy_fun()`, or the name of a built-in function: `"1/mean(x)"`
#' (RW/CRW) or `"x[2]"` (SSF)
#' @param dir Either 4 or 8
#' @param ssc Step selection coefficient for SSF models, otherwise `NULL`
#' @param args The `args` passed to a user defined function. `NULL` is passed
#' as an empty list.
#' @param block_cells Approximate number of cells per block. For the built-in
#' functions, this is the number of cells read per `terra::focalValues()` call.
#' Each block is processed one direction at a time, so this bounds the
#' temporary memory (roughly 110 bytes per cell of the block) without paying
#' the per-call overhead of reading one row at a time. In the vectorized mode,
#' the `edge` list adds roughly 50 bytes per cell of the block, plus the
#' temporary memory of the function.
#' @param vectorized Whether a user defined function is called once per block
#' and direction with vectors of edges. Not used for named functions or for a
#' function wrapped by `.legacy_fun()`.
#' @noRd
.tr_vals = function(data, fun, dir, ssc = NULL, args = list(), block_cells = 2.5e5, vectorized = FALSE) {
    ssf = !is.null(ssc)

    if (is.function(fun)) {
        # A function wrapped by .legacy_fun() is called directly with the values of the two cells
        legacy_fun = attr(fun, "samc_legacy_fun", exact = TRUE)
        mode = if (is.null(legacy_fun)) "edge" else "legacy"
        if (mode == "edge" && isTRUE(vectorized)) mode = "edge_vec"
    } else if (!ssf && fun == "1/mean(x)") {
        mode = "rw"
    } else if (ssf && fun == "x[2]") {
        mode = "ssf"
    } else {
        stop("Invalid transition function defined", call. = FALSE)
    }

    nrows = terra::nrow(data)
    ncols = terra::ncol(data)

    dist = .build_lookup_mat(data, dir)
    dist_mult = if (ssf) dist^(ssc) else dist

    # focalValues() columns of the neighbors, in direction order
    nb_cols = if (dir == 4) c(2, 4, 6, 8) else c(1:4, 6:9)

    if (mode %in% c("edge", "edge_vec")) {
        if (is.null(args)) args = list()

        layers = lapply(seq_len(terra::nlyr(data)), function(i) as.double(terra::values(data[[i]], mat = FALSE)))
        layer_names = names(data)
        if (!all(layer_names == "")) names(layers) = layer_names
        layer1 = layers[[1]]

        nb = .nb_steps(dir)
        kernel_index = 2L + nb$dr + 3L * (1L + nb$dc) # column-major index of [2 + dr, 2 + dc] in a 3x3 matrix
        kernel_mat = .kernel_matrix(dir)
        wrap = isTRUE(terra::is.lonlat(data, global = TRUE))
        nrows_i = as.integer(nrows)
        ncols_i = as.integer(ncols)

        # Directions spot-checked in the vectorized mode
        checked = logical(dir)
    }

    # One column per cell and one row per direction, so that flattening it at the end puts the directions of each
    # cell next to each other
    result = matrix(0, nrow = dir, ncol = nrows * ncols)

    block_rows = max(1L, as.integer(block_cells %/% ncols))

    for (r1 in seq(1L, nrows, by = block_rows)) {
        rows = r1:min(r1 + block_rows - 1L, nrows)
        cells = ((r1 - 1L) * ncols + 1L):(rows[length(rows)] * ncols)
        cell_rows = rep(rows, each = ncols)

        if (mode %in% c("edge", "edge_vec")) {
            cell_cols = rep(seq_len(ncols_i), length(rows))
            from = layer1[cells]
        } else {
            # One row per cell of the block. Column 5 is the cell itself, nb_cols are its neighbors (NA if off the map)
            vals = terra::focalValues(data, 3, r1, length(rows))
            from = vals[, 5]
        }

        for (j in seq_len(dir)) {
            step = dist_mult[cell_rows, nb_cols[j]]

            result[j, cells] = switch(mode,
                rw = 2 / ((from + vals[, nb_cols[j]]) * step),
                ssf = vals[, nb_cols[j]] * step,
                legacy = {
                    to = vals[, nb_cols[j]]

                    # A plain loop rather than vapply(), which would add a second function call per pair
                    v = numeric(length(from))
                    for (k in seq_along(from)) v[k] = legacy_fun(c(from[k], to[k]))
                    v = if (ssf) v * step else v / step

                    # No transition from or to an NA cell, or off the map
                    v[is.na(from) | is.na(to)] = NA
                    v
                },
                edge = {
                    to_cell = .slab_nb(cell_rows, cell_cols, nb$dr[j], nb$dc[j], nrows_i, ncols_i, wrap)
                    to = layer1[to_cell]

                    distance = dist[cell_rows, nb_cols[j]]
                    weight = kernel_mat[kernel_index[j]]
                    row_offset = nb$dr[j]
                    col_offset = nb$dc[j]
                    k_index = kernel_index[j]

                    # A plain loop rather than vapply(), which would add a second function call per edge
                    v = numeric(length(cells))
                    for (k in seq_along(cells)) {
                        edge = list(from_cell = cells[k], to_cell = to_cell[k], row_offset = row_offset,
                            col_offset = col_offset, kernel_index = k_index, weight = weight, distance = distance[k])
                        v[k] = fun(edge, layers, args)
                    }

                    # No transition from or to an NA cell, or off the map
                    v[is.na(from) | is.na(to)] = NA
                    v
                },
                edge_vec = {
                    to_cell = .slab_nb(cell_rows, cell_cols, nb$dr[j], nb$dc[j], nrows_i, ncols_i, wrap)
                    to = layer1[to_cell]
                    n = length(cells)

                    # The elements of the edge mode, with one value per cell of the block
                    edge = list(from_cell = cells, to_cell = to_cell, row_offset = rep(nb$dr[j], n),
                        col_offset = rep(nb$dc[j], n), kernel_index = rep(kernel_index[j], n),
                        weight = rep(kernel_mat[kernel_index[j]], n), distance = dist[cell_rows, nb_cols[j]])
                    v = .vec_result(fun(edge, layers, args), n)

                    # No transition from or to an NA cell, or off the map
                    masked = is.na(from) | is.na(to)
                    v[masked] = NA

                    if (!checked[j] && !all(masked)) {
                        .vec_spot_check(fun, edge, layers, args, v, which(!masked), ceiling(100 / dir))
                        checked[j] = TRUE
                    }
                    v
                })
        }
    }

    dim(result) = NULL
    result
}


#' Check the result of a vectorized transition function
#'
#' The result must be a numeric vector of length `n`, or a logical vector of
#' length `n` that is all NA.
#'
#' @param v The value returned by the function
#' @param n The number of edges of the call
#' @return `v` as a double vector with no attributes
#' @noRd
.vec_result = function(v, n) {
    if (!(is.numeric(v) || (is.logical(v) && all(is.na(v))))) {
        stop(paste0("With `vectorized = TRUE`, `fun` must return a numeric vector of length ", n,
                    " (one value per edge), not an object of class \"", class(v)[1], "\""), call. = FALSE)
    }
    if (length(v) != n) {
        stop(paste0("With `vectorized = TRUE`, `fun` must return a numeric vector of length ", n,
                    " (one value per edge), not length ", length(v)), call. = FALSE)
    }

    as.double(v)
}


#' Spot-check a vectorized transition function
#'
#' Recalculates a sample of the edges of a vectorized call one edge at a time
#' and compares the values. `size` of the edges in `idx`, evenly spaced over
#' them, are checked (all of them when there are fewer). Every element of
#' `edge` is subset to the edge, and `layers` and `args` are passed whole. Two
#' values match when both are NA, when they are equal, or when they are both
#' finite and differ by at most `sqrt(.Machine$double.eps)` relative to the
#' value of the single edge. A single edge value that is not a single numeric
#' value (or a single logical NA) does not match. The first edge that does not
#' match is an error.
#'
#' @param fun The transition function
#' @param edge,layers,args The arguments of the vectorized call
#' @param v The vectorized values, after the NA masking
#' @param idx The positions of the edges that can be checked
#' @param size The number of edges to check
#' @return `NULL`, invisibly
#' @noRd
.vec_spot_check = function(fun, edge, layers, args, v, idx, size) {
    if (length(idx) > size) idx = idx[unique(round(seq(1, length(idx), length.out = size)))]

    for (k in idx) {
        b = fun(lapply(edge, `[`, k), layers, args)
        a = v[k]

        valid = length(b) == 1L && (is.numeric(b) || (is.logical(b) && is.na(b)))
        if (valid) {
            b = as.double(b)
            same = (is.na(a) && is.na(b)) ||
                (!is.na(a) && !is.na(b) && (a == b || (is.finite(a) && is.finite(b) && abs(a - b) <= sqrt(.Machine$double.eps) * abs(b))))
        } else {
            same = FALSE
        }

        if (!same) {
            single = if (valid) format(b, digits = 15) else paste0("an object of class \"", class(b)[1], "\" and length ", length(b))
            stop(paste0("With `vectorized = TRUE`, the value of each edge must depend only on that edge. For the edge from cell ",
                        format(edge$from_cell[k], scientific = FALSE), " to cell ", format(edge$to_cell[k], scientific = FALSE),
                        ", `fun` returned ", format(a, digits = 15),
                        " with all edges of the call and ", single, " with the edge alone"), call. = FALSE)
        }
    }

    invisible(NULL)
}


#' Build distance lookup matrix
#'
#' Distances from a cell to each of its neighbors. Columns are the positions
#' of a 3x3 window in the same order as `terra::focalValues()`. The center
#' column and, for `dir = 4`, the diagonal columns are NA. For lonlat rasters
#' the distances depend on latitude, so there is one row per raster row.
#'
#' @param rast A SpatRaster
#' @param dir Either 4 or 8
#'
#' @return A matrix with `nrow(rast)` rows and 9 columns
#' @noRd
.build_lookup_mat = function(rast, dir) {

    lonlat = terra::is.lonlat(rast)
    nrows = terra::nrow(rast)
    ncols = terra::ncol(rast)

    mat = matrix(nrow = nrows, ncol = 9)
    mat[, c(2, 4, 6, 8)] = 1

    if (dir == 8) {
        mat[, c(1, 3, 7, 9)] = sqrt(2)
    }


    if (isTRUE(lonlat)) {
        # Distances only vary by row, so use the first cell of each row
        cn = (0:(nrows - 1)) * ncols + 1

        # A cell x direction matrix of the neighbor cells, NaN for missing neighbors. Each existing neighbor is
        # replaced by its distance from the cell of its row.
        adj = terra::adjacent(rast, cn, directions = dir, pairs = FALSE)
        nb = !is.nan(adj)

        if (any(nb)) {
            adj[nb] = terra::distance(
                terra::xyFromCell(rast, cn[row(adj)[nb]]),
                terra::xyFromCell(rast, adj[nb]),
                lonlat = TRUE, pairwise = TRUE)
        }

        if (dir == 4) {
            mat[, c(2, 4, 6, 8)] = adj
            mat[, 4] = mat[, 6]
        } else {
            mat[, c(1:4, 6:9)] = adj
            mat[, 1] = mat[, 3]
            mat[, 4] = mat[, 6]
            mat[, 7] = mat[, 9]
        }
    }

    return(mat)
}


#' Convolution
#'
#' An internal function for creating the cache used by the convolution
#' algorithm. Non-finite values in the inputs are treated as 0.
#'
#' @param res A SpatRaster with the resistance data
#' @param abso A SpatRaster with the total absorption
#' @param fid A SpatRaster with the fidelity
#' @param dir Either 4 or 8
#' @param sym Whether the transition function is symmetric
#' @param threads Number of threads to use
#' @param precision Either `"single"` or `"double"`
#'
#' @return The convolution cache created by the C++ code
#' @noRd
.convolution = function(res, abso, fid, dir, sym, threads, precision) {

    if (dir == 4) {
        kernel = matrix(
            c(0, 1, 0,
                1, 0, 1,
                0, 1, 0), 3)
    } else if (dir == 8) {
        kernel = matrix(
            c(1 / sqrt(2), 1, 1 / sqrt(2),
                1.0000000, 0, 1.0000000,
                1 / sqrt(2), 1, 1 / sqrt(2)
            ), 3, 3
        )
    } else {
        stop("'directions' must be equal to either 4 or 8")
    }

    nr = terra::nrow(res)
    nc = terra::ncol(res)

    res = as.matrix(res)
    abso = as.matrix(abso)
    fid = as.matrix(fid)

    res[!is.finite(res)] = 0
    abso[!is.finite(abso)] = 0
    fid[!is.finite(fid)] = 0

    dim(res) = c(nc, nr)
    dim(abso) = c(nc, nr)
    dim(fid) = c(nc, nr)

    if (precision == "single") {
        return(.build_convolution_cache_float(kernel, res, fid, abso, sym, threads))
    } else if (precision == "double") {
        return(.build_convolution_cache_double(kernel, res, fid, abso, sym, threads))
    } else {
        stop("Invalid data type. Must be either 'single' or 'double'", call. = FALSE)
    }
}
