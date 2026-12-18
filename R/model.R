# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

# Model objects are validated lists with the class c("samc_model", "list").
# Registering the class lets them be used where S4 expects a "list", including
# the `model` slot of the samc class and the signatures of the samc() methods.

#' samc model class
#'
#' Class of the model objects stored in the \code{model} slot of the
#' samc-class
#'
#' @name samc_model-class
#' @keywords internal
#'
methods::setOldClass(c("samc_model", "list"))


# Named transition functions supported by the RW model. The names are the
# supported functions, and the values are whether each function is symmetric.
.rw_named_sym = c("1/mean(x)" = TRUE)
.rw_funs = names(.rw_named_sym)


#' Random walk model
#'
#' Create a random walk (RW) model for use with \code{\link{samc}()}
#'
#' The model describes how the values of the transition matrix are calculated
#' from the \code{data} input to \code{\link{samc}()}. It is passed to
#' \code{samc()} through the \code{model} argument.
#'
#' \strong{Kernel}
#'
#' \code{kernel} defines the neighbors of a cell. \code{kernel = 4} includes
#' the 4 orthogonal neighbors and \code{kernel = 8} adds the 4 diagonal
#' neighbors. Each included neighbor has a weight of 1. The distance between
#' the centers of two neighboring cells is 1 for orthogonal neighbors and
#' \code{sqrt(2)} for diagonal neighbors on projected rasters and matrices, and
#' the distance in meters on longitude/latitude rasters. An edge is one
#' direction of a pair of neighboring cells.
#'
#' \strong{Named functions}
#'
#' \code{fun} can be the name of a built-in function, given as a string. Named
#' functions are significantly faster to build than user defined functions. The
#' RW model supports \code{"1/mean(x)"}: the transition value of an edge is the
#' reciprocal of the arithmetic mean of the \code{data} values of the two
#' cells, divided by the distance between the cells. Named functions do not use
#' \code{args}. The \code{"conv"} method only supports the \code{"1/mean(x)"}
#' named function.
#'
#' \strong{User defined functions}
#'
#' A user defined function has the form \code{function(edge, layers, args)}. It
#' returns one numeric value for each edge, which is used as the transition
#' value of the edge. \code{NA} means there is no transition along the edge.
#' The returned value is not scaled by the weight or the distance of the edge.
#' The function is called once for each edge, unless \code{vectorized = TRUE}
#' (see \strong{Vectorized functions}).
#'
#' \code{edge} is a list describing the edge. Each element has length 1, unless
#' \code{vectorized = TRUE}:
#' \describe{
#'   \item{\code{from_cell}}{The cell number of the cell the transition is from.}
#'   \item{\code{to_cell}}{The cell number of the neighboring cell the
#'   transition is to. \code{NA} if the neighbor is outside the map. On global
#'   longitude/latitude rasters, the first and last columns are neighbors, and
#'   \code{to_cell} is the cell on the other side of the map.}
#'   \item{\code{row_offset}, \code{col_offset}}{The position of
#'   \code{to_cell} relative to \code{from_cell}, in rows and columns.
#'   \code{row_offset = -1} is the row above (toward the first row), and
#'   \code{col_offset = -1} is the column to the left (toward the first
#'   column). On global longitude/latitude rasters, the offsets of an edge that
#'   wraps across the map are still -1, 0, or 1.}
#'   \item{\code{kernel_index}}{The position of \code{to_cell} in a 3x3
#'   matrix centered on \code{from_cell}, whose rows and columns run in the same
#'   direction as the rows and columns of the raster, as an R (column-major)
#'   linear index. For a 3x3 matrix \code{m},
#'   \code{m[edge$kernel_index]} is
#'   \code{m[2 + edge$row_offset, 2 + edge$col_offset]}. For
#'   \code{kernel = 4}, the indices are 2, 4, 6, and 8.}
#'   \item{\code{weight}}{The value of the kernel for the neighbor (see
#'   \strong{Kernel}), which is 1 for every neighbor included in the
#'   kernel.}
#'   \item{\code{distance}}{The distance between the two cells (see
#'   \strong{Kernel}). On longitude/latitude rasters, \code{distance} can be
#'   \code{NA} when \code{to_cell} is \code{NA}.}
#' }
#'
#' Cell numbers are 1-based and count across each row before moving to the
#' next row, as with \code{terra::cellFromRowCol()}. For \code{matrix} input,
#' this is the order of \code{t(data)}, not the column-major order of the
#' matrix. The function is also called for edges that start or end at an
#' \code{NA} cell of \code{data} or that end outside the map. The transition
#' value of these edges is always \code{NA}, whatever the function returns.
#'
#' \code{layers} is a list of the values of \code{data}, with one numeric
#' vector of length \code{ncell} per layer, in cell number order. The values at
#' the two ends of an edge are \code{layers[[1]][edge$from_cell]} and
#' \code{layers[[1]][edge$to_cell]}. Either value can be \code{NA}. For raster
#' input, the elements of \code{layers} are named with the layer names of
#' \code{data}. For \code{matrix} input, they are unnamed. \code{data} currently
#' has a single layer.
#'
#' \code{args} is passed to the function unchanged. It can hold constants and
#' lookup tables, such as a 3x3 matrix indexed by \code{edge$kernel_index}.
#'
#' \strong{Vectorized functions}
#'
#' With \code{vectorized = TRUE}, the function is called with many edges at
#' once. The number of edges in a call is not fixed and should not be relied on.
#' Each element of \code{edge} is a vector with one value per edge, and all
#' elements have the same length. \code{layers} and \code{args} are passed as
#' when the function is called for one edge at a time. The function returns a
#' numeric vector with one value per edge, in the same order as the edges, and
#' the value of each edge must depend only on that edge. Use \code{ifelse()},
#' \code{pmin()}, and \code{pmax()} where a function for a single edge would
#' use \code{if}, \code{min()}, and \code{max()}. A constant value is written
#' as \code{rep(1, length(edge$from_cell))}.
#'
#' The transition values are the same as when the function is called for one
#' edge at a time, and the transition matrix is built faster. \code{samc()}
#' checks the length of the result, and recalculates a sample of the edges one
#' at a time and gives an error if the values differ. A function that gives
#' random values therefore cannot be vectorized. Named functions do not use
#' \code{vectorized}.
#'
#' \strong{Symmetry}
#'
#' For a user defined function, \code{symmetric} declares whether the function
#' gives the same value for both directions of each pair of neighboring cells.
#' It is stored as given, and defaults to \code{FALSE}. A user defined function
#' is called for both directions of every pair of neighboring cells, whatever
#' the value of \code{symmetric}. The symmetry of a named function is a fixed
#' property of the function, so \code{symmetric} cannot be set when \code{fun}
#' is a named function. The \code{symmetric} element of the model object holds
#' the symmetry of the named function.
#'
#' \strong{List form}
#'
#' \code{samc()} also accepts the list form
#' \code{model = list(fun = fun, dir = dir, sym = sym)}, where \code{dir} takes
#' the values of \code{kernel} and \code{sym} corresponds to \code{symmetric}.
#' The list may also contain \code{name = "RW"}.
#' \code{sym} is optional and defaults to \code{FALSE}, and it is used for a user
#' defined function. Giving \code{sym} with a named function in the list gives a
#' warning that \code{sym} has no effect and should be removed; the symmetry of
#' the named function is used.
#' \code{samc()} converts the list to a \code{samc_model} object, which is
#' stored in the \code{model} slot of the \code{\link{samc-class}} object. For
#' a named function, this is the same object as the equivalent
#' \code{.rw_model()} call. A user defined function in the list form takes a
#' single vector \code{x} and returns a single numeric value. \code{x[1]} is
#' the \code{data} value of the cell the transition is from, and \code{x[2]} is
#' the \code{data} value of the cell it is to. The transition value of the edge
#' is the returned value divided by the distance between the cells. The list form
#' has no \code{args} and no \code{vectorized}.
#'
#' @param fun A user defined function of the form
#' \code{function(edge, layers, args)}, or the name of a supported named
#' function as a string. A user defined function must accept the three
#' arguments \code{edge}, \code{layers}, and \code{args}. Defaults to
#' \code{"1/mean(x)"}.
#' @param kernel The neighbors of each cell. Must be either \code{4} or
#' \code{8}.
#' @param args A list passed unchanged to a user defined \code{fun}. Must be
#' empty for named functions.
#' @param ... Not used. Must be empty. \code{symmetric} and \code{vectorized}
#' must be given by name.
#' @param symmetric A single \code{TRUE} or \code{FALSE} value. Whether a user
#' defined \code{fun} gives the same value for both directions of each pair of
#' neighboring cells. Defaults to \code{FALSE}. Must not be given when
#' \code{fun} is a named function.
#' @param vectorized A single \code{TRUE} or \code{FALSE} value. Whether a
#' user defined \code{fun} is called with many edges at once (see
#' \strong{Vectorized functions}). Defaults to \code{FALSE}. Must be
#' \code{FALSE} when \code{fun} is a named function.
#'
#' @return A \code{samc_model} object (a list with elements \code{name},
#' \code{fun}, \code{kernel}, \code{args}, \code{symmetric}, and
#' \code{vectorized}) for use as the \code{model} argument of
#' \code{\link{samc}()}
#'
#' @seealso \code{\link{samc}()}
#'
#' @examples
#' res_data = samc::example_split_corridor$res
#' abs_data = samc::example_split_corridor$abs
#'
#' # Named transition function
#' model = .rw_model(fun = "1/mean(x)", kernel = 8)
#' samc_obj = samc(res_data, abs_data, model = model)
#'
#' # The equivalent list form gives the same model
#' samc_list = samc(res_data, abs_data, model = list(fun = "1/mean(x)", dir = 8))
#' identical(samc_obj@model, samc_list@model)
#'
#' # User defined transition function: the reciprocal of the mean of the values
#' # of the two cells, divided by the distance between the cells, which gives the
#' # same transition matrix as "1/mean(x)"
#' inv_mean = function(edge, layers, args) {
#'     res = layers[[1]]
#'     1 / (mean(c(res[edge$from_cell], res[edge$to_cell])) * edge$distance)
#' }
#' model = .rw_model(fun = inv_mean, kernel = 8, symmetric = TRUE)
#' samc_obj = samc(res_data, abs_data, model = model)
#'
#' # The same function written for many edges at once, which gives the same
#' # transition matrix and is built faster
#' inv_mean_vec = function(edge, layers, args) {
#'     res = layers[[1]]
#'     2 / ((res[edge$from_cell] + res[edge$to_cell]) * edge$distance)
#' }
#' model = .rw_model(fun = inv_mean_vec, kernel = 8, symmetric = TRUE, vectorized = TRUE)
#' samc_vec = samc(res_data, abs_data, model = model)
#' all.equal(samc_obj$p_matrix, samc_vec$p_matrix)
#'
#' # User defined transition function using `args`, with a 3x3 matrix of
#' # weights indexed by the position of the neighbor. Moving up (toward the
#' # first row) is favored.
#' weights = matrix(c(0, 2, 0,
#'                    1, 0, 1,
#'                    0, 0.5, 0), nrow = 3, byrow = TRUE)
#' weighted = function(edge, layers, args) {
#'     res = layers[[1]]
#'     args$weights[edge$kernel_index] / mean(c(res[edge$from_cell], res[edge$to_cell]))
#' }
#' model = .rw_model(fun = weighted, kernel = 4, args = list(weights = weights))
#' model$symmetric
#' samc_obj = samc(res_data, abs_data, model = model)
#'
#' @noRd

.rw_model = function(fun = "1/mean(x)", kernel = 8, args = list(), ..., symmetric = NULL, vectorized = FALSE) {
    .check_rw_dots(...length(), names(substitute(list(...)))[-1])

    if (!is.function(fun) && .is_single_string(fun) && fun %in% .rw_funs) {
        if (!is.null(symmetric))
            stop("`symmetric` cannot be set when `fun` is a named function", call. = FALSE)

        symmetric = .rw_named_sym[[fun]]
    } else if (is.null(symmetric)) {
        symmetric = FALSE
    }

    .validate_rw_model(list(name = "RW", fun = fun, kernel = kernel, args = args, symmetric = symmetric, vectorized = vectorized))
}


#' Check that the `...` of `.rw_model()` is empty
#'
#' Named arguments in `...` are reported by name, with a hint for the list form
#' names `dir` and `sym`. Unnamed arguments are reported as arguments that must
#' be named (`symmetric` and `vectorized`).
#'
#' @param n The number of arguments in `...`
#' @param nms The names of the arguments in `...`, or `NULL`
#' @noRd
.check_rw_dots = function(n, nms) {
    if (n == 0) return(invisible(NULL))

    nms = nms[!is.na(nms) & nzchar(nms)]

    hints = character(0)
    if ("dir" %in% nms) hints = c(hints, "`dir` is called `kernel` in `.rw_model()`")
    if ("sym" %in% nms) hints = c(hints, "`sym` is called `symmetric` in `.rw_model()`")
    if (length(hints) > 0)
        stop(paste(hints, collapse = "; "), call. = FALSE)

    unknown = nms[!(nms %in% c("dir", "sym"))]
    if (length(unknown) > 0)
        stop(paste("Unknown argument in `.rw_model()`:", paste(unknown, collapse = ", ")), call. = FALSE)

    stop("Arguments after `args` in `.rw_model()` must be named: `symmetric`, `vectorized`", call. = FALSE)
}


#' Validate an RW model
#'
#' Checks the elements of an RW model and returns them as a `samc_model`
#' object, in the order `name`, `fun`, `kernel`, `args`, `symmetric`,
#' `vectorized`. `vectorized` must be `FALSE` for a named function and for a
#' function wrapped by `.legacy_fun()`.
#'
#' @param x A list or `samc_model` object with elements `name`, `fun`,
#' `kernel`, `args`, `symmetric`, and `vectorized`
#' @return A `samc_model` object
#' @noRd
.validate_rw_model = function(x) {
    fields = c("name", "fun", "kernel", "args", "symmetric", "vectorized")
    x = unclass(x)
    x_names = names(x)

    missing_args = fields[!(fields %in% x_names)]
    if (length(missing_args) > 0)
        stop(paste("Missing argument in model:", paste(missing_args, collapse = ", ")), call. = FALSE)

    if (!identical(x$name, "RW"))
        stop("`name` must be \"RW\" for a random walk model", call. = FALSE)

    .check_model_fun(x$fun, .rw_funs, "RW")

    if (is.function(x$fun) && !.accepts_three_args(x$fun))
        stop("`fun` must be a function of three arguments: `function(edge, layers, args)`", call. = FALSE)

    if (!.is_valid_dir(x$kernel))
        stop("`kernel` must be set to either 4 or 8", call. = FALSE)

    if (!.is_single_logical(x$symmetric))
        stop("`symmetric` must be set to either TRUE or FALSE", call. = FALSE)

    if (!is.list(x$args))
        stop("`args` must be a list", call. = FALSE)

    if (!.is_single_logical(x$vectorized))
        stop("`vectorized` must be set to either TRUE or FALSE", call. = FALSE)

    if (!is.function(x$fun) && !identical(x$symmetric, unname(.rw_named_sym[x$fun])))
        stop(paste0("`symmetric` must be ", .rw_named_sym[[x$fun]], " for the named function \"", x$fun, "\""), call. = FALSE)

    if (!is.function(x$fun) && length(x$args) > 0)
        stop("`args` must be empty when `fun` is a named function", call. = FALSE)

    if (!is.function(x$fun) && x$vectorized)
        stop("`vectorized` must be FALSE when `fun` is a named function", call. = FALSE)

    if (is.function(x$fun) && x$vectorized && !is.null(attr(x$fun, "samc_legacy_fun", exact = TRUE)))
        stop("`vectorized` must be FALSE when `fun` is a function(x) from a model list", call. = FALSE)

    unknown_args = x_names[!(x_names %in% fields)]
    if (length(unknown_args) > 0)
        stop(paste("Unknown argument in model:", paste(unknown_args, collapse = ", ")), call. = FALSE)

    model = x[fields]
    class(model) = c("samc_model", "list")

    model
}


#' Check that a function accepts three positional arguments
#'
#' A function accepts three positional arguments if it has `...` or at least
#' three formals, and every formal without a default is filled by one of the
#' three arguments. Primitives are checked with `formals(args(fun))`.
#'
#' @param fun A function
#' @return `TRUE` or `FALSE`
#' @noRd
.accepts_three_args = function(fun) {
    fmls = formals(args(fun))
    nms = names(fmls)
    required = vapply(fmls, function(f) is.symbol(f) && !nzchar(as.character(f)), logical(1))
    has_dots = "..." %in% nms
    required = required & nms != "..."

    if (has_dots && any(required[seq_along(nms) > match("...", nms)])) return(FALSE)

    sum(required) <= 3 && (has_dots || length(nms) >= 3)
}


#' Wrap a function(x) transition function
#'
#' Wraps a user defined transition function of the form `function(x)`, where
#' `x` holds the values of the two cells of an edge, as a function of the form
#' `function(edge, layers, args)` that reads the values from the first layer.
#'
#' The wrapper has the attribute `samc_legacy_fun`, which holds `fun`.
#' `.tr_vals()` calls `fun` directly with the values of the two cells for a
#' function with this attribute, and divides the result by the distance between
#' the cells. This gives the same values as the wrapper divided by
#' `edge$distance`.
#'
#' @param fun A function of the form `function(x)`
#' @return A function of the form `function(edge, layers, args)`
#' @noRd
.legacy_fun = function(fun) {
    force(fun)

    wrapper = function(edge, layers, args) fun(c(layers[[1]][edge$from_cell], layers[[1]][edge$to_cell]))
    attr(wrapper, "samc_legacy_fun") = fun

    wrapper
}


#' Convert an RW model to a samc_model object
#'
#' A `samc_model` object is revalidated. An RW model list, already validated
#' by `.validate_rw()`, is converted with its `dir` as the `kernel`, an empty
#' `args`, its `sym` as `symmetric` for a user defined function, and
#' `vectorized = FALSE`. For a named function, `symmetric` comes from the named
#' function. A user defined `fun` of a list is wrapped with `.legacy_fun()`.
#'
#' @param x A `samc_model` object or a validated RW model list
#' @return A `samc_model` object
#' @noRd
.as_samc_model = function(x) {
    if (inherits(x, "samc_model")) return(.validate_rw_model(x))

    fun = x$fun
    if (is.function(fun)) fun = .legacy_fun(fun)

    symmetric = x$sym
    if (!is.function(fun) && .is_single_string(fun)) symmetric = .rw_named_sym[[fun]]

    .validate_rw_model(list(name = "RW", fun = fun, kernel = x$dir, args = list(), symmetric = symmetric, vectorized = FALSE))
}
