# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

# Model objects are validated lists with the class c("samc_model", "list").
# Registering the class lets them be used where S4 expects a "list", including
# the `model` slot of the samc class and the signatures of the samc() methods.
methods::setOldClass(c("samc_model", "list"))


# Named transition functions supported by the RW model
.rw_funs = c("1/mean(x)")


#' Random walk model
#'
#' Create a random walk (RW) model for use with \code{\link{samc}()}
#'
#' The model describes how the values of the transition matrix are calculated
#' from the \code{data} input to \code{\link{samc}()}.
#'
#' \strong{Kernel}
#'
#' \code{kernel} defines the neighbors of a cell. \code{kernel = 4} gives the 4
#' orthogonal neighbors and \code{kernel = 8} adds the 4 diagonal neighbors. The
#' transition value of an edge, where an edge is one direction of a pair of
#' neighboring cells, is the result of the transition function divided by the
#' distance between the centers of the two cells. The distance is 1 for
#' orthogonal neighbors and \code{sqrt(2)} for diagonal neighbors on projected
#' rasters and matrices, and the distance in meters on longitude/latitude
#' rasters.
#'
#' \strong{Named functions}
#'
#' \code{fun} can be the name of a built-in function, given as a string. Named
#' functions are significantly faster to build than user defined functions. The
#' RW model supports \code{"1/mean(x)"}, the reciprocal of the arithmetic mean
#' of the \code{data} values of the two cells. The \code{"conv"} method only
#' supports the \code{"1/mean(x)"} named function.
#'
#' \strong{User defined functions}
#'
#' User defined functions are not available through \code{rw_model()} in this
#' development version. In the list form, a user defined function takes a
#' single vector \code{x} and returns a single
#' numeric value. It is called once for each edge. \code{x[1]} is the
#' \code{data} value of the cell the transition is from, and \code{x[2]} is the
#' \code{data} value of the cell it is to. The transition value of an edge from
#' or to an \code{NA} cell, or to a cell outside the map, is always \code{NA},
#' whatever the function returns.
#'
#' \strong{Symmetry}
#'
#' \code{sym} declares whether the transition function gives the same value for
#' both directions of each pair of neighboring cells, so that
#' \code{fun(c(a, b))} equals \code{fun(c(b, a))}. It is stored as given, for
#' named and user defined functions alike.
#'
#' \strong{List form}
#'
#' \code{samc()} also accepts the list form
#' \code{model = list(fun = fun, dir = dir, sym = sym)}, where \code{dir} takes
#' the values of \code{kernel}. The list may also contain \code{name = "RW"}.
#' \code{samc()} converts the list to the same \code{samc_model} object as the
#' equivalent \code{rw_model()} call, which is stored in the \code{model} slot of
#' the \code{\link{samc-class}} object.
#'
#' @param fun The name of a supported named function as a string. Defaults to
#' \code{"1/mean(x)"}.
#' @param kernel The neighbors of each cell. Must be either \code{4} or
#' \code{8}.
#' @param sym A single \code{TRUE} or \code{FALSE} value. Whether \code{fun}
#' gives the same value for both directions of each pair of neighboring cells.
#' Defaults to \code{TRUE} for \code{fun = "1/mean(x)"} and \code{FALSE}
#' otherwise.
#'
#' @return A \code{samc_model} object (a list with elements \code{name},
#' \code{fun}, \code{kernel}, and \code{sym})
#'
#' @seealso \code{\link{samc}()}
#'
#' @examples
#' # Named transition function
#' model = rw_model(fun = "1/mean(x)", kernel = 8)
#' model$sym
#'
#' # Symmetry is stored as given
#' model = rw_model(fun = "1/mean(x)", kernel = 4, sym = FALSE)
#' model$sym
#'
#' # Create a samc object with a model
#' res_data = samc::example_split_corridor$res
#' abs_data = samc::example_split_corridor$abs
#'
#' samc_obj = samc(res_data, abs_data, model = rw_model(fun = "1/mean(x)", kernel = 8))
#'
#' # The equivalent list form gives the same model
#' samc_list = samc(res_data, abs_data, model = list(fun = "1/mean(x)", dir = 8, sym = TRUE))
#' identical(samc_obj@model, samc_list@model)
#'
#' @export

rw_model = function(fun = "1/mean(x)", kernel = 8, sym = identical(fun, "1/mean(x)")) {
    # Temporary: remove when the fun(edge, layers, args) interface is in place
    if (is.function(fun))
        stop("User defined functions in `rw_model()` are not available in this development version because the function interface is changing. Use a named function, or the list form of `model`.", call. = FALSE)

    .validate_rw_model(list(name = "RW", fun = fun, kernel = kernel, sym = sym))
}


#' Validate an RW model
#'
#' Checks the elements of an RW model and returns them as a `samc_model`
#' object, in the order `name`, `fun`, `kernel`, `sym`.
#'
#' @param x A list or `samc_model` object with elements `name`, `fun`,
#' `kernel`, and `sym`
#' @return A `samc_model` object
#' @noRd
.validate_rw_model = function(x) {
    fields = c("name", "fun", "kernel", "sym")
    x = unclass(x)
    x_names = names(x)

    missing_args = fields[!(fields %in% x_names)]
    if (length(missing_args) > 0)
        stop(paste("Missing argument in model:", paste(missing_args, collapse = ", ")), call. = FALSE)

    if (!identical(x$name, "RW"))
        stop("`name` must be \"RW\" for a random walk model", call. = FALSE)

    .check_model_fun(x$fun, .rw_funs, "RW")

    if (!.is_valid_dir(x$kernel))
        stop("`kernel` must be set to either 4 or 8", call. = FALSE)

    if (!.is_single_logical(x$sym))
        stop("`sym` must be set to either TRUE or FALSE", call. = FALSE)

    unknown_args = x_names[!(x_names %in% fields)]
    if (length(unknown_args) > 0)
        stop(paste("Unknown argument in model:", paste(unknown_args, collapse = ", ")), call. = FALSE)

    model = x[fields]
    class(model) = c("samc_model", "list")

    model
}


#' Wrap a function(x) transition function
#'
#' Wraps a user defined transition function of the form `function(x)`, where
#' `x` holds the values of the two cells of an edge, as a function of the form
#' `function(edge, layers, args)` that reads the values from the first layer.
#'
#' The wrapper has the attribute `samc_legacy_fun`, which holds `fun`.
#' `.tr_vals()` calls `fun` directly with the values of the two cells for a
#' function with this attribute, which gives the same values as calling the
#' wrapper.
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
#' by `.validate_rw()`, is converted with its `dir` as the `kernel` and its
#' `sym` as given. A user defined `fun` of a list is wrapped with
#' `.legacy_fun()`.
#'
#' @param x A `samc_model` object or a validated RW model list
#' @return A `samc_model` object
#' @noRd
.as_samc_model = function(x) {
    if (inherits(x, "samc_model")) return(.validate_rw_model(x))

    fun = x$fun
    if (is.function(fun)) fun = .legacy_fun(fun)

    .validate_rw_model(list(name = "RW", fun = fun, kernel = x$dir, sym = x$sym))
}
