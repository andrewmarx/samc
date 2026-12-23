# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

#' @include samc-class.R location-class.R visitation.R
NULL


#' Calculate dispersal metrics
#'
#' Calculates the probability of individuals visiting locations
#'
#'
#' \eqn{\tilde{D}_{jt}=(\sum_{n=0}^{t-1}\tilde{Q}^n)\tilde{q}_j}
#' \itemize{
#'     \item \strong{dispersal(samc, dest, time)}
#'
#' The result is a vector \eqn{\mathbf{v}} where \eqn{\mathbf{v}_i} is the probability
#' of visiting transient state \eqn{\mathit{j}} within \eqn{\mathit{t}} or fewer
#' time steps if starting at transient state \eqn{\mathit{i}}.
#'
#' Note: Given the current derivation, when \eqn{\mathit{i=j}}, then \eqn{\mathbf{v}_i}
#' is unknown and has been set to \code{NA}.
#'
#' If multiple time steps were provided as a vector, then the result will be an
#' ordered named list containing a vector for each time step.
#'
#' If the samc-class object was created using matrix or RasterLayer maps, then
#' vector \eqn{\mathbf{v}} can be mapped to a RasterLayer using the
#' \code{\link{map}} function.
#' }
#'
#' \eqn{\psi^T\tilde{D}_{jt}}
#' \itemize{
#'     \item \strong{dispersal(samc, init, dest, time)}
#'
#' The result is a numeric that is the probability of visiting transient state \eqn{\mathit{j}}
#' within \eqn{\mathit{t}} or fewer time steps given an initial state \eqn{\psi}
#'
#' If multiple time steps were provided as a vector, then the result will be an
#' ordered named list containing a vector for each time step.
#' }
#'
#' \eqn{D=(F-I)diag(F)^{-1}}
#' \itemize{
#'     \item \strong{dispersal(samc)}
#'
#' The result is a matrix \eqn{M} where \eqn{M_{i,j}} is the probability of visiting
#' transient state \eqn{\mathit{j}} if starting at transient state \eqn{\mathit{i}}.
#'
#' The returned matrix will always be dense and cannot be optimized. Must enable
#' override to use (see \code{\link{samc-class}}).
#'
#'     \item \strong{dispersal(samc, origin)}
#'
#' The result is a vector \eqn{\mathbf{v}} where \eqn{\mathbf{v}_j} is the probability
#' of visiting transient state \eqn{\mathit{j}} if starting at transient state \eqn{\mathit{i}}.
#'
#' If the samc-class object was created using matrix or RasterLayer maps, then
#' vector \eqn{\mathbf{v}} can be mapped to a RasterLayer using the
#' \code{\link{map}} function.
#'
#'     \item \strong{dispersal(samc, dest)}
#'
#' The result is a vector \eqn{\mathbf{v}} where \eqn{\mathbf{v}_i} is the probability
#' of visiting transient state \eqn{\mathit{j}} if starting at transient state \eqn{\mathit{i}}.
#'
#' If the samc-class object was created using matrix or RasterLayer maps, then
#' vector \eqn{\mathbf{v}} can be mapped to a RasterLayer using the
#' \code{\link{map}} function.
#'
#'     \item \strong{dispersal(samc, origin, dest)}
#'
#' The result is a numeric value that is the probability of visiting transient
#' state \eqn{\mathit{j}} if starting at transient state \eqn{\mathit{i}}.
#' }
#'
#' \eqn{\psi^TD}
#' \itemize{
#'     \item \strong{dispersal(samc, init)}
#'
#' The result is a vector \eqn{\mathbf{v}} where \eqn{\mathbf{v}_j} is the probability
#' of visiting transient state \eqn{\mathit{j}} given an initial state \eqn{\psi}.
#'
#' If the samc-class object was created using matrix or RasterLayer maps, then
#' vector \eqn{\mathbf{v}} can be mapped to a RasterLayer using the
#' \code{\link{map}} function.
#'
#'     \item \strong{dispersal(samc, init, dest)}
#'
#' The result is a numeric value that is the probability of visiting transient
#' state \eqn{\mathit{j}} given an initial state \eqn{\psi}.
#' }
#'
#' @template section-perf
#'
#' @template param-samc
#' @template param-init
#' @template param-origin
#' @template param-dest
#' @template param-time
#'
#' @return See Details
#'
#' @example inst/examples/example.R
#'
#' @export

setGeneric(
    "dispersal",
    function(samc, init, origin, dest, time) {
        standardGeneric("dispersal")
    })

# dispersal(samc, origin, dest, time) ----
#' @rdname dispersal
setMethod(
    "dispersal", # TODO add unit tests
    signature(samc = "samc", init = "missing", origin = "location", dest = "location", time = "numeric"),
    function(samc, origin, dest, time) {
        if (is(origin, "matrix")) {
            if (nrow(origin) > 1) stop("Only a single origin is supported for CRW", call. = FALSE)
        } else {
            if (length(origin) != 1)
                stop("origin can only contain a single value for this version of the function", call. = FALSE)
        }

        origin = .process_locations(samc, origin)
        init = .build_init(samc, origin)

        return(dispersal(samc, init, dest = dest, time = time))
    })

# dispersal(samc, dest, time) ----
#' @rdname dispersal
setMethod(
    "dispersal",
    signature(samc = "samc", init = "missing", origin = "missing", dest = "location", time = "numeric"),
    function(samc, dest, time) {
        .disable_conv(samc)

        if (!is.matrix(dest) && length(dest) != 1)
            stop("dest can only contain a single location for this version of the function", call. = FALSE)

        dest = .process_dest(samc, dest)
        .validate_time_steps(time)

        if (.is_rw(samc)) {
            vec = logical(samc@nodes)
            vec[dest] = TRUE
        } else if (.is_crw(samc)) {
            vec = (samc@crw_map[, 1] == dest)
        } else {
            stop("Unexpected model", call. = FALSE)
        }

        q = samc$q_matrix

        qv = q[, vec, drop = FALSE]
        qv[vec, ] = 0
        qv = Matrix::rowSums(qv)

        q[, vec] = 0
        q[vec, ] = 0

        q2 = q
        q2@x = -q2@x
        Matrix::diag(q2) = Matrix::diag(q2) + 1

        time = c(0, time)

        if (samc@solver == "iter") {
            res = .sum_qn_q_iter(q, q2, qv, time)
        } else {
            res = .sum_qn_q(q, q2, qv, time)
        }
        names(res) = as.character(time[-1])

        res = lapply(res, as.vector)

        if (.is_crw(samc)) {
            pv = samc@prob_mat
            pv = pv[!is.na(pv)]

            res = lapply(res, function(x) .summarize_crw(samc, pv * x, sum))
        }

        if (length(res) == 1) {
            return(res[[1]])
        } else {
            return(res)
        }
    })

# dispersal(samc, init, dest, time) ----
#' @rdname dispersal
setMethod(
    "dispersal",
    signature(samc = "samc", init = "ANY", origin = "missing", dest = "location", time = "numeric"),
    function(samc, init, dest, time) {
        .disable_conv(samc)

        if (!is.matrix(dest) && length(dest) != 1)
            stop("dest can only contain a single location for this version of the function", call. = FALSE)

        dest = .process_dest(samc, dest)

        pv = .process_init(samc, init)

        if (.is_crw(samc)) pv = .summarize_crw(samc, pv, sum)

        d = dispersal(samc, dest = dest, time = time)

        pv = pv[-dest]

        if (is.list(d)) {
            return(lapply(d, function(x) as.numeric(pv %*% x[-dest])))
        } else {
            return(as.numeric(pv %*% d[-dest]))
        }
    })


# dispersal(samc) ----
#' @rdname dispersal
setMethod(
    "dispersal",
    signature(samc = "samc", init = "missing", origin = "missing", dest = "missing", time = "missing"),
    function(samc) {
        .disable_conv(samc)

        if (!samc@override)
            stop("This version of the dispersal() method produces a large dense matrix.\nSee the documentation for details.", call. = FALSE)

        f = visitation(samc)
        gc()
        fdg = 1 / Matrix::diag(f)
        fdg_mat = Matrix::sparseMatrix(
            i = seq_along(fdg),
            j = seq_along(fdg),
            x = fdg,
            index1 = TRUE)
        # TODO Check if 'diag(f) = ' resulting in extra memory allocation.
        Matrix::diag(f) = Matrix::diag(f) - 1
        gc()
        d_mat = f %*% fdg_mat

        return(d_mat)
    })

# dispersal(samc, origin) ----
#' @rdname dispersal
setMethod(
    "dispersal",
    signature(samc = "samc", init = "missing", origin = "location", dest = "missing", time = "missing"),
    function(samc, origin) {
        .disable_conv(samc)

        if (is(origin, "matrix")) {
            if (nrow(origin) > 1) stop("Only a single origin is supported for CRW", call. = FALSE)
        } else {
            if (length(origin) != 1)
                stop("origin can only contain a single value for this version of the function", call. = FALSE)
        }

        origin = .process_locations(samc, origin)
        init = .build_init(samc, origin)

        return(dispersal(samc, init))
    })

# dispersal(samc, dest) ----
#' @rdname dispersal
setMethod(
    "dispersal",
    signature(samc = "samc", init = "missing", origin = "missing", dest = "location", time = "missing"),
    function(samc, dest) {
        .disable_conv(samc)

        dest = .process_dest(samc, dest)

        if (.is_crw(samc)) {
            pv = samc@prob_mat
            pv = pv[!is.na(pv)]

            result = .summarize_crw(samc, pv * .dispersal_dest_crw(samc, dest), sum)
        } else {
            f_col = visitation(samc, dest = dest)
            fjj = f_col[dest]
            f_col[dest] = f_col[dest] - 1

            result = as.vector(f_col / fjj)
        }
        names(result) = samc$names

        return(result)
    })

# dispersal(samc, origin, dest) ----
#' @rdname dispersal
setMethod(
    "dispersal",
    signature(samc = "samc", init = "missing", origin = "location", dest = "location", time = "missing"),
    function(samc, origin, dest) {
        .disable_conv(samc)

        origin = .process_locations(samc, origin)
        dest = .process_dest(samc, dest)

        n_origin = .validate_origin_dest(origin, dest)

        result = vector(mode = "numeric", length = n_origin)

        if (is.matrix(origin)) {
            # The dispersal from each CRW state of the (cell, heading) rows
            states = .crw_states(samc, origin)

            for (d in unique(dest)) {
                t = .dispersal_dest_crw(samc, d)
                result[dest == d] = t[states[dest == d]]
            }
        } else {
            for (d in unique(dest)) {
                # Using dispersal(samc, dest) because dispersal(samc, origin) is not optimized
                t = dispersal(samc, dest = d)
                result[dest == d] = t[origin[dest == d]]
            }
        }

        return(result)
    })

# dispersal(samc, init) ----
#' @rdname dispersal
setMethod(
    "dispersal",
    signature(samc = "samc", init = "ANY", origin = "missing", dest = "missing", time = "missing"),
    function(samc, init) {
        .disable_conv(samc)
        .disable_crw(samc)

        if (!samc@.cache$dgf_exists) {
            if (samc@solver == "iter") {
                dg = .diagf_par_iter(samc@data@f, samc@threads)
            } else {
                dg = .diagf_par(samc@data@f, samc@threads)
            }

            samc@.cache$dgf = dg
            samc@.cache$dgf_exists = TRUE
        }

        vis = visitation(samc, init)

        dg = samc@.cache$dgf
        init = .process_init(samc, init)

        return((vis - init) / dg)
    })


# dispersal(samc, init, dest) ----
#' @rdname dispersal
setMethod(
    "dispersal",
    signature(samc = "samc", init = "ANY", origin = "missing", dest = "location", time = "missing"),
    function(samc, init, dest) {
        .disable_conv(samc)

        pv = .process_init(samc, init)

        if (.is_crw(samc)) {
            # init is per state, so use the per-state probabilities
            dest = .process_dest(samc, dest)
            return(as.numeric(pv %*% .dispersal_dest_crw(samc, dest)))
        }

        dj = dispersal(samc, dest = dest)

        return(as.numeric(pv %*% dj))
    })


#' Long-term dispersal to a single dest cell for CRW models
#'
#' For each state, the probability of ever reaching the dest cell. With `S`
#' the states of the dest cell, this is \eqn{F_{\cdot S} F_{SS}^{-1} \mathbf{1}}.
#' For the states in `S`, it is the probability of returning to the cell.
#'
#' @param samc A samc-class object with a CRW model
#' @param dest A single dest cell, already processed
#'
#' @return A vector with one value per state (row of `samc@crw_map`)
#' @noRd
.dispersal_dest_crw = function(samc, dest) {
    if (is.matrix(dest) || length(dest) != 1)
        stop("dest can only contain a single location for this version of the function", call. = FALSE)

    n = nrow(samc@crw_map)
    S = which(samc@crw_map[, 1] == dest)

    # Columns S of the fundamental matrix
    f_cols = vapply(S, function(s) {
        vec = numeric(n)
        vec[s] = 1

        if (samc@solver == "iter") {
            .f_col_iter(samc@data@f, vec)
        } else {
            .f_col(samc@data@f, vec, samc@.cache$sc)
        }
    }, numeric(n))

    # Probability of ever entering S from each state. It is 1 for the states in S
    h = as.vector(f_cols %*% solve(f_cols[S, , drop = FALSE], rep(1, length(S))))

    # Return probability for the states in S: (Q h)[S], with samc@data@f = I - Q
    h[S] = 1 - as.vector(samc@data@f[S, , drop = FALSE] %*% h)

    h
}
