# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

# This file is for internal functions. They are subject to change and should not
# be used by users.


#' Process location inputs
#'
#' Process location inputs
#'
#' @param samc A samc-class object
#' @param x A vector of integers or character names
#' @noRd
#'
.process_locations = function(samc, x) {
    if (.is_rw(samc)) {
        .process_locations_rw(samc, x)
    } else if (.is_crw(samc)) {
        .process_locations_crw(samc, x)
    } else {
        stop("Unexpected model in .process_locations()", call. = FALSE)
    }
}


#' Process dest inputs
#'
#' Process dest location inputs. A dest is a vector of locations, so a
#' (cell, heading) matrix gives an error for models that accept matrix locations.
#'
#' @param samc A samc-class object
#' @param dest A vector of integers or character names
#' @noRd
#'
.process_dest = function(samc, dest) {
    if (is.matrix(dest) && .is_crw(samc)) {
        stop("The 'dest' parameter must be a vector of locations; a (cell, heading) matrix is not supported for 'dest'", call. = FALSE)
    }

    .process_locations(samc, dest)
}


#' Process RW location inputs
#'
#' Process RW location inputs
#'
#' @param samc A samc-class object
#' @param x A vector of integers or character names
#' @noRd
setGeneric(
    ".process_locations_rw",
    function(samc, x) {
        standardGeneric(".process_locations_rw")
    })

#' @noRd
setMethod(
    ".process_locations_rw",
    signature(samc = "samc", x = "matrix"),
    function(samc, x) {
        stop("matrix inputs are not valid for RW models", call. = FALSE)
    })

#' @noRd
setMethod(
    ".process_locations_rw",
    signature(samc = "samc", x = "data.frame"),
    function(samc, x) {
        stop("data frame inputs are not valid for RW models", call. = FALSE)
    })

#' @noRd
setMethod(
    ".process_locations_rw",
    signature(samc = "samc", x = "numeric"),
    function(samc, x) {
        .validate_locations(samc, x)

        return(x)
    })

setMethod(
    ".process_locations_rw",
    signature(samc = "samc", x = "character"),
    function(samc, x) {
        .validate_names(samc$names, x)

        return(.process_locations_rw(samc, match(x, samc$names)))
    })


#' Process CRW location inputs
#'
#' Process CRW location inputs
#'
#' @param samc A samc-class object
#' @param x A vector of integers or character names
#' @noRd
setGeneric(
    ".process_locations_crw",
    function(samc, x) {
        standardGeneric(".process_locations_crw")
    })

#' @noRd
setMethod(
    ".process_locations_crw",
    signature(samc = "samc", x = "matrix"),
    function(samc, x) {
        if (ncol(x) != 2) stop("Location should have 2 columns. The first for location and the second for direction.", call. = FALSE)

        for (i in seq_len(nrow(x))) {
            .validate_locations(samc, x[i, 1])

            if (!(x[i, 2] %in% 1:.model_dir(samc@model))) stop(paste0("Invalid direction. Must be a single integer from 1-", .model_dir(samc@model)), call. = FALSE)
        }

        .crw_states(samc, x)

        return(x)
    })

#' @noRd
setMethod(
    ".process_locations_crw",
    signature(samc = "samc", x = "data.frame"),
    function(samc, x) {
        stop("data frame inputs are not currently implemented for CRW models", call. = FALSE)
    })


#' @noRd
setMethod(
    ".process_locations_crw",
    signature(samc = "samc", x = "numeric"),
    function(samc, x) {
        .validate_locations(samc, x)

        return(x)
    })

setMethod(
    ".process_locations_crw",
    signature(samc = "samc", x = "character"),
    function(samc, x) {
        .validate_names(samc$names, x)

        return(.process_locations_crw(samc, match(x, samc$names)))
    })


#' Process absorption inputs
#'
#' Process absorption inputs
#'
#' @param samc A samc-class object
#' @param x Absorption inputs
#' @noRd
setGeneric(
    ".process_abs_states",
    function(samc, x) {
        standardGeneric(".process_abs_states")
    })

#' @noRd
setMethod(
    ".process_abs_states",
    signature(samc = "samc", x = "SpatRaster"),
    function(samc, x) {

        x = rasterize(x)

        check(samc@map, x)

        if (terra::nlyr(x) == 0) {
            stop("Missing absorption data", call. = FALSE)
        }


        abs_mat = terra::values(x)
        abs_vec = as.vector(abs_mat[, 1])

        abs_minmax = terra::minmax(x)

        if (min(abs_minmax["min", ]) < 0 || max(abs_minmax["max", ]) > 1) {
            stop("Absorption values must be in range of 0-1", call. = FALSE)
        }

        excl = which(is.na(abs_vec))
        if (length(excl) > 0) {
            abs_mat = abs_mat[-excl, , drop = FALSE]
        }

        if (is.null(names(x))) colnames(abs_mat) = seq_len(ncol(abs_mat))

        if ("" %in% names(x)) stop("Mix of named and unnamed maps/layers", call. = FALSE)
        if (any(duplicated(names(x)))) stop("Duplicate names", call. = FALSE)

        colnames(abs_mat) = names(x)

        return(abs_mat)
    })

setMethod(
    ".process_abs_states",
    signature(samc = "samc", x = "RasterStack"),
    function(samc, x) {

        return(.process_abs_states(samc, terra::rast(x)))
    })

setMethod(
    ".process_abs_states",
    signature(samc = "samc", x = "RasterLayer"),
    function(samc, x) {

        return(.process_abs_states(samc, terra::rast(x)))
    })

setMethod(
    ".process_abs_states",
    signature(samc = "samc", x = "list"),
    function(samc, x) {

        # TODO: check against output field
        if (!all(sapply(x, is.matrix))) stop("List can only contain matrices. If using rasters, use raster::stack() or c() to combine terra SpatRasters instead.", call. = FALSE)

        x = lapply(x, rasterize)

        if (is.null(names(x))) names(x) = seq_along(x)

        return(.process_abs_states(samc, terra::rast(x)))
    })


#' Process initial state input
#'
#' Process initial state input
#'
#' @param samc A samc-class object
#' @param x initial state input
#' @noRd
.process_init = function(samc, x) {
    if (.is_rw(samc)) {
        .process_init_rw(samc, x)
    } else if (.is_crw(samc)) {
        .process_init_crw(samc, x)
    } else {
        stop("Unexpected model in .process_init()", call. = FALSE)
    }
}

#' Process RW initial state input
#'
#' Process RW initial state input
#'
#' @param samc A samc-class object
#' @param x initial state input
#' @noRd
setGeneric(
    ".process_init_rw",
    function(samc, x) {
        standardGeneric(".process_init_rw")
    })

# TODO: find a way to check the input type for `init` to the input type to samc()

#' @noRd
setMethod(
    ".process_init_rw",
    signature(samc = "samc", x = "numeric"),
    function(samc, x) {
        if (any(!is.finite(x)) || any(x < 0)) stop("`init` input must only contain positive numeric values")

        # TODO does not work for conv
        #if (length(x) != samc@nodes) stop("`init` input length does not match number of nodes")

        storage.mode(x) = "double"

        return(x)
    })

#' @noRd
setMethod(
    ".process_init_rw",
    signature(samc = "samc", x = "SpatRaster"),
    function(samc, x) {
        check(samc@map, x)

        pv = as.vector(terra::values(x))
        pv = pv[is.finite(pv)]

        return(.process_init_rw(samc, pv))
    })

#' @noRd
setMethod(
    ".process_init_rw",
    signature(samc = "samc", x = "RasterLayer"),
    function(samc, x) {
        return(.process_init_rw(samc, rasterize(x)))
    })

setMethod(
    ".process_init_rw",
    signature(samc = "samc", x = "matrix"),
    function(samc, x) {
        return(.process_init_rw(samc, rasterize(x)))
    })


#' Process CRW initial state input
#'
#' Process CRW initial state input
#'
#' @param samc A samc-class object
#' @param x initial state input
#' @noRd
setGeneric(
    ".process_init_crw",
    function(samc, x) {
        standardGeneric(".process_init_crw")
    })

# TODO: find a way to check the input type for `init` to the input type to samc()

#' @noRd
setMethod(
    ".process_init_crw",
    signature(samc = "samc", x = "numeric"),
    function(samc, x) {
        if (any(!is.finite(x)) || any(x < 0)) stop("`init` input must only contain positive numeric values")

        if (length(x) != nrow(samc@data@f)) stop("`init` input length does not match number of edges")

        storage.mode(x) = "double"

        return(x)
    })

#' @noRd
setMethod(
    ".process_init_crw",
    signature(samc = "samc", x = "SpatRaster"),
    function(samc, x) {
        check(samc@map, x)

        pv = as.vector(terra::values(x))
        pv = pv[is.finite(pv)]

        pv = sweep(samc@prob_mat[, terra::cells(samc@map)], 2, pv, "*")
        dim(pv) = NULL
        pv = pv[!is.na(pv)]

        return(.process_init_crw(samc, pv))
    })

#' @noRd
setMethod(
    ".process_init_crw",
    signature(samc = "samc", x = "RasterLayer"),
    function(samc, x) {
        return(.process_init_crw(samc, rasterize(x)))
    })

setMethod(
    ".process_init_crw",
    signature(samc = "samc", x = "matrix"),
    function(samc, x) {
        return(.process_init_crw(samc, rasterize(x)))
    })


#' Map Location
#'
#' Map a location
#'
#' @param x A list
#' @noRd
.build_init = function(samc, x) {
    if (.is_rw(samc)) {
        vec = numeric(samc@nodes)
        vec[x] = 1
        names(vec) = samc@names
    } else if (.is_crw(samc)) {
        vec = .build_init_crw(samc, x)
    } else {
        stop("Unexpected model in .build_init()", call. = FALSE)
    }

    return(vec)
}


#' Build CRW initial state from origin
#'
#' Build CRW initial state from origin
#'
#' @param samc A samc-class object
#' @param x origin input
#' @noRd
setGeneric(
    ".build_init_crw",
    function(samc, x) {
        standardGeneric(".build_init_crw")
    })

#' @noRd
setMethod(
    ".build_init_crw",
    signature(samc = "samc", x = "numeric"),
    function(samc, x) {
        pv = numeric(samc@nodes)
        pv[x] = 1

        pv = sweep(samc@prob_mat[, terra::cells(samc@map)], 2, pv, "*")
        dim(pv) = NULL
        pv = pv[!is.na(pv)]

        return(pv)
    })

#' @noRd
setMethod(
    ".build_init_crw",
    signature(samc = "samc", x = "matrix"),
    function(samc, x) {
        pv = numeric(nrow(samc@crw_map))
        pv[.crw_states(samc, x)] = 1

        return(pv)
    })


#' CRW states of (cell, heading) locations
#'
#' The state (row of `samc@crw_map`) of each row of a two-column (cell, heading)
#' location matrix, in row order. The cell is the location among the non-NA
#' cells. Gives an error for the first row whose cell has no state for its
#' heading.
#'
#' @param samc A samc-class object with a CRW model
#' @param x A two-column matrix of cells and headings with valid values
#' @noRd
.crw_states = function(samc, x) {
    dir = .model_dir(samc@model)
    states = match((x[, 1] - 1) * dir + x[, 2], (samc@crw_map[, 1] - 1) * dir + samc@crw_map[, 2])

    bad = match(NA, states)
    if (!is.na(bad)) {
        stop(sprintf(paste0(
            "Row %d of the (cell, heading) matrix is not a valid CRW state: cell %d has no state for heading %d (the transition ",
            "function gives no value for the move from the cell in that heading, e.g. because it leaves the map or ",
            "enters an NA cell)"),
            bad, as.integer(x[bad, 1]), as.integer(x[bad, 2])), call. = FALSE)
    }

    return(states)
}



#' Summarize CRW
#'
#' Summarize CRW
#'
#' @param samc samc model
#' @noRd
.summarize_crw = function(samc, vec, fun) {
    if (length(vec) != nrow(samc@crw_map))
        stop("The length of the vector does not match the number of non-NA cells in the landscape data", call. = FALSE)

    aggregate(vec ~ samc@crw_map[, 1], FUN = fun)$vec
}
