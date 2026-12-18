# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

# Tests for .rw_model() and the samc_model class

# The reciprocal of the mean of the values of the two cells, in the list form
# function(x) and in the .rw_model() form function(edge, layers, args), where it
# is divided by the distance between the cells
inv_mean = function(x) 1 / mean(x)
inv_mean_edge = function(edge, layers, args) {
    res = layers[[1]]
    2 / ((res[edge$from_cell] + res[edge$to_cell]) * edge$distance)
}


test_that(".rw_model() returns a validated samc_model", {
    m = .rw_model()
    expect_s3_class(m, "samc_model")
    expect_identical(class(m), c("samc_model", "list"))
    expect_true(methods::is(m, "list"))
    expect_identical(unclass(m), list(name = "RW", fun = "1/mean(x)", kernel = 8, args = list(), symmetric = TRUE, vectorized = FALSE))
    expect_null(m$dir)

    expect_identical(.rw_model(kernel = 4)$kernel, 4)
    expect_identical(.rw_model(kernel = 8L)$kernel, 8L)

    mf = .rw_model(kernel = 4)
    expect_identical(unclass(mf), list(name = "RW", fun = "1/mean(x)", kernel = 4, args = list(), symmetric = TRUE, vectorized = FALSE))

    # User defined functions are stored as given
    mu = .rw_model(fun = inv_mean_edge, kernel = 4)
    expect_s3_class(mu, "samc_model")
    expect_identical(unclass(mu), list(name = "RW", fun = inv_mean_edge, kernel = 4, args = list(), symmetric = FALSE,
                                       vectorized = FALSE))

    a = list(w = 1:4, base = 2)
    mu = .rw_model(fun = inv_mean_edge, kernel = 8, args = a, symmetric = TRUE)
    expect_identical(unclass(mu), list(name = "RW", fun = inv_mean_edge, kernel = 8, args = a, symmetric = TRUE, vectorized = FALSE))

    # A primitive with ... is accepted, and a user defined function is not wrapped
    expect_identical(.rw_model(fun = max)$fun, max)
    expect_null(attr(.rw_model(fun = inv_mean_edge)$fun, "samc_legacy_fun"))
})

test_that("args is the third positional argument of .rw_model()", {
    m = .rw_model(inv_mean_edge, 8, list(a = 1))
    expect_identical(m$args, list(a = 1))
    expect_identical(m$kernel, 8)
    expect_false(m$symmetric)
})

test_that(".rw_model() requires the arguments after args to be named", {
    expect_error(.rw_model(inv_mean_edge, 8, list(), TRUE), "Arguments after `args` in `.rw_model()` must be named: `symmetric`, `vectorized`",
                 fixed = TRUE)
    expect_error(.rw_model(inv_mean_edge, 8, list(), TRUE, TRUE), "must be named", fixed = TRUE)
    expect_true(.rw_model(inv_mean_edge, 8, list(), symmetric = TRUE)$symmetric)
})

test_that(".rw_model() gives hints for the names of the list form", {
    expect_error(.rw_model(dir = 8), "`dir` is called `kernel` in `.rw_model()`", fixed = TRUE)
    expect_error(.rw_model(fun = inv_mean_edge, sym = TRUE), "`sym` is called `symmetric` in `.rw_model()`", fixed = TRUE)
    expect_error(.rw_model(fun = inv_mean_edge, dir = 8, sym = TRUE),
                 "`dir` is called `kernel` in `.rw_model()`; `sym` is called `symmetric` in `.rw_model()`", fixed = TRUE)
})

test_that(".rw_model() rejects unknown named arguments without partial matching", {
    expect_error(.rw_model(fun = inv_mean_edge, vectorised = TRUE), "Unknown argument in `.rw_model()`: vectorised", fixed = TRUE)
    expect_error(.rw_model(foo = 1), "Unknown argument in `.rw_model()`: foo", fixed = TRUE)
    expect_error(.rw_model(fun = inv_mean_edge, foo = 1, vectorised = TRUE), "Unknown argument in `.rw_model()`: foo, vectorised", fixed = TRUE)
    expect_error(.rw_model(fun = inv_mean_edge, symm = TRUE), "Unknown argument in `.rw_model()`: symm", fixed = TRUE)
    expect_error(.rw_model(fun = inv_mean_edge, symmetri = TRUE), "Unknown argument in `.rw_model()`: symmetri", fixed = TRUE)
})

test_that("a user defined fun must accept three arguments", {
    msg = "`fun` must be a function of three arguments: `function(edge, layers, args)`"

    expect_error(.rw_model(fun = function(x) 1 / mean(x)), msg, fixed = TRUE)
    expect_error(.rw_model(fun = function() 1), msg, fixed = TRUE)
    expect_error(.rw_model(fun = function(edge, layers, args, extra) 1), msg, fixed = TRUE)
    expect_error(.rw_model(fun = function(edge, ..., extra) 1), msg, fixed = TRUE)

    for (f in list(function(edge, layers, args) 1, function(e, l, a) 1, function(...) 1,
                   function(edge, ...) 1, function(edge, layers, args, extra = 1) 1, max, sum)) {
        expect_identical(.rw_model(fun = f)$fun, f)
    }

    # A list function(x) is wrapped and works
    res = samc::example_split_corridor$res
    abs = samc::example_split_corridor$abs
    listed = samc(res, abs, model = list(fun = inv_mean, dir = 8, sym = TRUE))
    expect_s4_class(listed, "samc")
    expect_equal(listed$p_matrix, samc(res, abs, model = .rw_model(fun = "1/mean(x)", kernel = 8))$p_matrix,
                 tolerance = 1e-12)

    # A modified samc_model is revalidated
    m = .rw_model(fun = inv_mean_edge)
    m$fun = inv_mean
    expect_error(samc(res, abs, model = m), msg, fixed = TRUE)
})

test_that("symmetric of a named function comes from the lookup and cannot be given", {
    expect_true(.rw_model(fun = "1/mean(x)")$symmetric)
    expect_identical(.rw_model(fun = "1/mean(x)")$symmetric, unname(samc:::.rw_named_sym["1/mean(x)"]))
    expect_identical(names(samc:::.rw_named_sym), samc:::.rw_funs)

    msg = "`symmetric` cannot be set when `fun` is a named function"
    expect_error(.rw_model(fun = "1/mean(x)", symmetric = TRUE), msg)
    expect_error(.rw_model(fun = "1/mean(x)", symmetric = FALSE), msg)
    expect_error(.rw_model(symmetric = NA), msg)

    # The lookup drives the value for any named function
    ns = asNamespace("samc")
    old = get(".rw_named_sym", ns)
    on.exit({unlockBinding(".rw_named_sym", ns); assign(".rw_named_sym", old, ns); lockBinding(".rw_named_sym", ns)})
    unlockBinding(".rw_named_sym", ns)
    assign(".rw_named_sym", c("1/mean(x)" = FALSE), ns)
    expect_false(.rw_model()$symmetric)
    expect_false(samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 8, sym = TRUE))$symmetric)
})

test_that(".rw_model() stores symmetric as given for user defined functions", {
    expect_false(.rw_model(fun = inv_mean_edge)$symmetric)
    expect_false(.rw_model(fun = inv_mean_edge, symmetric = FALSE)$symmetric)
    expect_true(.rw_model(fun = inv_mean_edge, symmetric = TRUE)$symmetric)

    # A list keeps sym as given for user defined functions
    expect_false(samc:::.as_samc_model(list(fun = inv_mean, dir = 4, sym = FALSE))$symmetric)
    expect_true(samc:::.as_samc_model(list(fun = inv_mean, dir = 4, sym = TRUE))$symmetric)
})

test_that(".rw_model() rejects invalid fun with a message naming the argument", {
    expect_error(.rw_model(fun = "x[2]"), "`fun` = \"x\\[2\\]\" is not a named function supported by the RW model")
    expect_error(.rw_model(fun = "foo"), "`fun` = \"foo\" is not a named function supported by the RW model")
    expect_error(.rw_model(fun = "foo"), "Supported names: \"1/mean\\(x\\)\"")
    expect_error(.rw_model(fun = 1), "`fun` must be a function or the name of a supported named function")
    expect_error(.rw_model(fun = c("1/mean(x)", "1/mean(x)")), "`fun` must be a function")
    expect_error(.rw_model(fun = NA_character_), "`fun` must be a function")
    expect_error(.rw_model(fun = NULL), "`fun` must be a function")
})

test_that(".rw_model() rejects invalid kernel with a message naming the argument", {
    msg = "`kernel` must be set to either 4 or 8"
    expect_error(.rw_model(kernel = 5), msg)
    expect_error(.rw_model(kernel = 0), msg)
    expect_error(.rw_model(kernel = c(4, 8)), msg)
    expect_error(.rw_model(kernel = NA), msg)
    expect_error(.rw_model(kernel = NA_real_), msg)
    expect_error(.rw_model(kernel = "8"), msg)
    expect_error(.rw_model(kernel = numeric(0)), msg)
    expect_error(.rw_model(kernel = NULL), msg)
    expect_error(.rw_model(kernel = list(8)), msg)
    expect_error(.rw_model(kernel = TRUE), msg)

    # Matrix kernels are not supported yet
    expect_error(.rw_model(kernel = matrix(8)), msg)
    expect_error(.rw_model(kernel = matrix(1, 3, 3)), msg)
    expect_error(.rw_model(kernel = array(4, c(1, 1, 1))), msg)

    # The same checks for a user defined function
    expect_error(.rw_model(fun = inv_mean_edge, kernel = 6), msg)
    expect_error(.rw_model(fun = inv_mean_edge, kernel = NULL), msg)
    expect_error(.rw_model(fun = inv_mean_edge, kernel = matrix(1, 3, 3)), msg)
})

test_that(".rw_model() rejects invalid symmetric and args with a message naming the argument", {
    msg = "`symmetric` must be set to either TRUE or FALSE"
    expect_error(.rw_model(fun = inv_mean_edge, symmetric = NA), msg)
    expect_error(.rw_model(fun = inv_mean_edge, symmetric = "TRUE"), msg)
    expect_error(.rw_model(fun = inv_mean_edge, symmetric = c(TRUE, FALSE)), msg)
    expect_error(.rw_model(fun = inv_mean_edge, symmetric = 1), msg)

    for (fun in list("1/mean(x)", inv_mean_edge)) {
        expect_error(.rw_model(fun = fun, args = 1), "`args` must be a list")
        expect_error(.rw_model(fun = fun, args = "a"), "`args` must be a list")
        expect_error(.rw_model(fun = fun, args = NULL), "`args` must be a list")
    }

    expect_error(.rw_model(fun = "1/mean(x)", args = list(a = 1)), "`args` must be empty when `fun` is a named function")
    expect_identical(.rw_model(fun = "1/mean(x)", args = list()), .rw_model())
})

test_that("errors from .rw_model() do not show the internal call", {
    exprs = list(quote(.rw_model(kernel = 5)), quote(.rw_model(fun = 1)), quote(.rw_model(fun = "foo")), quote(.rw_model(symmetric = TRUE)),
                 quote(.rw_model(fun = inv_mean_edge, symmetric = NA)), quote(.rw_model(dir = 8)), quote(.rw_model(sym = TRUE)),
                 quote(.rw_model(foo = 1)), quote(.rw_model(inv_mean_edge, 8, list(), TRUE)), quote(.rw_model(symm = TRUE)),
                 quote(.rw_model(args = 1)), quote(.rw_model(args = list(a = 1))), quote(.rw_model(fun = inv_mean_edge, kernel = 5)),
                 quote(.rw_model(fun = inv_mean_edge, vectorized = NA)), quote(.rw_model(vectorized = TRUE)),
                 quote(.rw_model(inv_mean_edge, 8, list(), TRUE, TRUE)), quote(.rw_model(fun = inv_mean_edge, vec = TRUE)))
    for (expr in exprs) {
        err = tryCatch(eval(expr), error = function(e) e)
        expect_s3_class(err, "error")
        expect_null(conditionCall(err))
    }
})

test_that("a modified samc_model is revalidated", {
    m = .rw_model()

    # A valid object is returned unchanged
    expect_identical(samc:::.validate_rw_model(m), m)

    # Fields are returned in a fixed order
    expect_identical(samc:::.validate_rw_model(list(vectorized = FALSE, args = list(), symmetric = TRUE, kernel = 8, fun = "1/mean(x)",
                                                     name = "RW")), m)

    bad = m
    bad$kernel = 5
    expect_error(samc:::.validate_rw_model(bad), "`kernel` must be set to either 4 or 8")

    bad = m
    bad$symmetric = NA
    expect_error(samc:::.validate_rw_model(bad), "`symmetric` must be set to either TRUE or FALSE")
    bad$symmetric = FALSE
    expect_error(samc:::.validate_rw_model(bad), "`symmetric` must be TRUE for the named function \"1/mean\\(x\\)\"")
    expect_error(samc(testlist[[1]]$res, testlist[[1]]$abs, model = bad), "`symmetric` must be TRUE for the named function")

    bad = m
    bad$fun = "x[2]"
    expect_error(samc:::.validate_rw_model(bad), "is not a named function supported by the RW model")

    bad = m
    bad$name = "CRW"
    expect_error(samc:::.validate_rw_model(bad), "`name` must be \"RW\" for a random walk model")

    bad = m
    bad$symmetric = NULL
    expect_error(samc:::.validate_rw_model(bad), "Missing argument in model: symmetric")

    bad = m
    bad$kernel = NULL
    bad$fun = NULL
    expect_error(samc:::.validate_rw_model(bad), "Missing argument in model: fun, kernel")

    bad = m
    bad$args = list(a = 1)
    expect_error(samc:::.validate_rw_model(bad), "`args` must be empty when `fun` is a named function")

    bad = .rw_model(fun = inv_mean_edge)
    bad$args = 1
    expect_error(samc:::.validate_rw_model(bad), "`args` must be a list")

    bad = .rw_model(fun = inv_mean_edge)
    bad$args = NULL
    expect_error(samc:::.validate_rw_model(bad), "Missing argument in model: args")

    bad = m
    bad$dir = 8
    bad$foo = list()
    expect_error(samc:::.validate_rw_model(bad), "Unknown argument in model: dir, foo")

    # Missing arguments are reported before invalid values, unknown arguments after
    expect_error(samc:::.validate_rw_model(list(name = "RW", fun = 1, kernel = 8)), "Missing argument in model: args, symmetric, vectorized$")
    expect_error(samc:::.validate_rw_model(list(name = "RW", fun = 1, kernel = 8, args = list(), symmetric = TRUE, vectorized = FALSE, dir = 8)),
                 "`fun` must be a function")
})


model_res = samc::example_split_corridor$res
model_abs = samc::example_split_corridor$abs

# Compares every slot of two samc objects except those that hold external
# pointers or environments
expect_same_samc = function(a, b) {
    for (s in setdiff(methods::slotNames(a), c("map", "conv_cache", ".cache"))) {
        testthat::expect_identical(methods::slot(a, s), methods::slot(b, s), label = paste0("slot ", s))
    }
    testthat::expect_identical(terra::values(a@map), terra::values(b@map))
}


test_that("RW lists are converted to the same samc_model as .rw_model()", {
    m = .rw_model()
    expect_identical(samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 8, sym = TRUE)), m)
    expect_identical(samc:::.as_samc_model(list(name = "RW", sym = TRUE, dir = 8, fun = "1/mean(x)")), m)
    expect_identical(samc:::.as_samc_model(m), m)

    # dir becomes kernel
    m4 = samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 4, sym = TRUE))
    expect_identical(m4, .rw_model(kernel = 4))
    expect_identical(m4$kernel, 4)
    expect_null(m4$dir)

    # A named function takes sym from the lookup, whatever the list holds
    expect_identical(samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 8, sym = FALSE)), m)
    expect_identical(samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 8, sym = FALSE)),
                     samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 8, sym = TRUE)))
    expect_true(samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 8, sym = FALSE))$symmetric)
    expect_identical(samc:::.validate_model(list(fun = "1/mean(x)", dir = 4), "direct"), .rw_model(kernel = 4))
    expect_error(samc:::.validate_model(list(fun = "1/mean(x)", dir = 8, sym = NA), "direct"), "`sym` must be set to either TRUE or FALSE")

    m_user = samc:::.as_samc_model(list(fun = inv_mean, dir = 4, sym = TRUE))
    expect_identical(unclass(m_user)[c("name", "kernel", "symmetric")], list(name = "RW", kernel = 4, symmetric = TRUE))

    # The user function of a list is stored in a wrapper that keeps the original
    expect_identical(attr(samc:::.as_samc_model(list(fun = inv_mean, dir = 8, sym = FALSE))$fun, "samc_legacy_fun"), inv_mean)
})

test_that(".validate_model() returns a samc_model for RW and a list for CRW and SSF", {
    expect_identical(samc:::.validate_model(list(fun = "1/mean(x)", dir = 8), "direct"), .rw_model())
    expect_identical(samc:::.validate_model(list(name = "RW", fun = "1/mean(x)", dir = 4), "iter"), .rw_model(kernel = 4))
    expect_identical(samc:::.validate_model(.rw_model(), "conv"), .rw_model())

    crw = list(name = "CRW", fun = "1/mean(x)", dir = 8, dist = "vonMises", kappa = 1)
    expect_identical(samc:::.validate_model(crw, "direct"), c(crw, list(sym = FALSE)))

    ssf = list(name = "SSF", fun = "x[2]", dir = 4, ssc = 1)
    expect_identical(samc:::.validate_model(ssf, "direct"), c(ssf, list(sym = FALSE)))

    expect_identical(samc:::.model_dir(.rw_model(kernel = 4)), 4)
    expect_identical(samc:::.model_dir(crw), 8)
    expect_identical(samc:::.model_dir(ssf), 4)
})

test_that(".model_sym() reads symmetric of a samc_model and sym of a list", {
    expect_true(samc:::.model_sym(.rw_model()))
    expect_false(samc:::.model_sym(.rw_model(fun = inv_mean_edge)))
    expect_true(samc:::.model_sym(.rw_model(fun = inv_mean_edge, symmetric = TRUE)))

    crw = samc:::.validate_model(list(name = "CRW", fun = inv_mean, dir = 8, sym = TRUE, dist = "vonMises", kappa = 1), "direct")
    ssf = samc:::.validate_model(list(name = "SSF", fun = inv_mean, dir = 4, sym = FALSE, ssc = 1), "direct")
    expect_true(samc:::.model_sym(crw))
    expect_false(samc:::.model_sym(ssf))
})

test_that("RW lists keep the list argument names in their messages", {
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 8, args = list())),
                 "Unknown argument in model: args$")
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 8, kernel = 8)),
                 "Unknown argument in model: kernel$")
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 8, symmetric = TRUE)),
                 "Unknown argument in model: symmetric$")
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", kernel = 8)),
                 "Missing argument in model: dir$")
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 5)),
                 "`dir` must be set to either 4 or 8")
})

test_that("a modified samc_model is revalidated by samc()", {
    m = .rw_model()
    m$kernel = 4
    expect_identical(samc(model_res, model_abs, model = m)@model, .rw_model(kernel = 4))

    m = .rw_model()
    m$kernel = 5
    expect_error(samc(model_res, model_abs, model = m), "`kernel` must be set to either 4 or 8")

    m = .rw_model()
    m$symmetric = NA
    expect_error(samc(model_res, model_abs, model = m), "`symmetric` must be set to either TRUE or FALSE")

    m = .rw_model()
    m$fun = "x[2]"
    expect_error(samc(model_res, model_abs, model = m), "is not a named function supported by the RW model")

    m = .rw_model()
    m$name = "CRW"
    expect_error(samc(model_res, model_abs, model = m), "`name` must be \"RW\" for a random walk model")

    m = .rw_model()
    m$kernel = NULL
    expect_error(samc(model_res, model_abs, model = m), "Missing argument in model: kernel$")

    m = .rw_model()
    m$dir = 8
    expect_error(samc(model_res, model_abs, model = m), "Unknown argument in model: dir$")

    m = .rw_model()
    m$args = list(a = 1)
    expect_error(samc(model_res, model_abs, model = m), "`args` must be empty when `fun` is a named function")

    m = .rw_model(fun = inv_mean_edge)
    m$args = NULL
    expect_error(samc(model_res, model_abs, model = m), "Missing argument in model: args$")

    m = .rw_model(fun = inv_mean_edge)
    m$args = "a"
    expect_error(samc(model_res, model_abs, model = m), "`args` must be a list")

    m = .rw_model()
    m[["kernel"]] = NULL
    m = c(m, kernel = 8, kernel = 4)
    class(m) = c("samc_model", "list")
    expect_error(samc(model_res, model_abs, model = m), "Duplicate argument in model: kernel$")
})

test_that("a named fun gives identical samc objects from a list and from .rw_model()", {
    for (k in c(4, 8)) {
        a = samc(model_res, model_abs, model = .rw_model("1/mean(x)", k))
        b = samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = k))
        expect_identical(a@model, .rw_model("1/mean(x)", k))
        expect_identical(samc:::.model_dir(a@model), k)
        expect_null(a@model$dir)
        expect_same_samc(a, b)
    }

    # sym in the list is not used for a named function
    a = samc(model_res, model_abs, model = .rw_model("1/mean(x)", 8))
    b = samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 8))
    expect_true(a@model$symmetric)
    expect_same_samc(a, b)

    # Raster inputs and the fidelity argument
    res_r = terra::rast(model_res, crs = "local")
    abs_r = terra::rast(model_abs, crs = "local")
    fid_r = abs_r
    fid_r[is.finite(fid_r)] = 0.1
    a = samc(res_r, abs_r, fid_r, model = .rw_model())
    b = samc(res_r, abs_r, fid_r, model = list(fun = "1/mean(x)", dir = 8))
    expect_identical(a@model, .rw_model())
    expect_same_samc(a, b)
})

test_that("a user defined fun gives identical samc objects from a list and from .rw_model()", {
    a = samc(model_res, model_abs, model = .rw_model(kernel = 4))
    b = samc(model_res, model_abs, model = list(fun = inv_mean, dir = 4, sym = FALSE))
    expect_identical(attr(b@model$fun, "samc_legacy_fun"), inv_mean)
    expect_equal(b$p_matrix, a$p_matrix, tolerance = 1e-12)

    res_r = terra::rast(model_res, crs = "local")
    abs_r = terra::rast(model_abs, crs = "local")
    a = samc(res_r, abs_r, model = .rw_model(kernel = 8))
    b = samc(res_r, abs_r, model = list(name = "RW", fun = inv_mean, dir = 8, sym = TRUE))
    expect_identical(attr(b@model$fun, "samc_legacy_fun"), inv_mean)
    expect_equal(b$p_matrix, a$p_matrix, tolerance = 1e-12)
})

test_that("a user defined 1/mean gives the same P matrix as the named function and the list form", {
    res_r = terra::rast(model_res, crs = "local")
    abs_r = terra::rast(model_abs, crs = "local")

    for (k in c(4, 8)) {
        named = samc(model_res, model_abs, model = .rw_model(kernel = k))
        user = samc(model_res, model_abs, model = .rw_model(fun = inv_mean_edge, kernel = k))
        listed = samc(model_res, model_abs, model = list(fun = inv_mean, dir = k, sym = TRUE))

        expect_identical(user@model$fun, inv_mean_edge)
        expect_false(user@model$symmetric)
        expect_identical(attr(listed@model$fun, "samc_legacy_fun"), inv_mean)

        expect_equal(user$p_matrix, named$p_matrix, tolerance = 1e-12)
        expect_equal(listed$p_matrix, named$p_matrix, tolerance = 1e-12)
        expect_equal(user$p_matrix, listed$p_matrix, tolerance = 1e-12)

        # SpatRaster input
        named_r = samc(res_r, abs_r, model = .rw_model(kernel = k))
        user_r = samc(res_r, abs_r, model = .rw_model(fun = inv_mean_edge, kernel = k, symmetric = TRUE))
        expect_equal(user_r$p_matrix, named_r$p_matrix, tolerance = 1e-12)
        expect_equal(user_r$p_matrix, user$p_matrix, tolerance = 1e-12)
    }

    # Asymmetric function, in the list form and in the .rw_model() form
    g = function(x) 1 / (mean(x) + x[1])
    h = function(edge, layers, args) {
        res = layers[[1]]
        1 / (((res[edge$from_cell] + res[edge$to_cell]) / 2 + res[edge$from_cell]) * edge$distance)
    }
    for (k in c(4, 8)) {
        a = samc(model_res, model_abs, model = list(fun = g, dir = k, sym = FALSE))
        b = samc(model_res, model_abs, model = .rw_model(fun = h, kernel = k))
        expect_equal(a$p_matrix, b$p_matrix, tolerance = 1e-12)
        expect_equal(samc:::.tr_vals(res_r, samc:::.legacy_fun(g), k), samc:::.tr_vals(res_r, h, k), tolerance = 1e-12)
    }
})

test_that("the value returned by a user defined function is the transition value, with no scaling by the weight or distance applied", {
    m = matrix(c(1, 2, 3, 4, 5, NA, 7, 8, 9, 10, 11, 12), nrow = 3, byrow = TRUE)
    abs = m * 0 + 0.05
    vals = as.vector(t(m)) # cell order
    r = terra::rast(m, crs = "local")
    nb = data.frame(dr = c(-1, -1, -1, 0, 0, 1, 1, 1), dc = c(-1, 0, 1, -1, 1, -1, 0, 1))

    const = function(edge, layers, args) 1
    inv_distance_const = function(edge, layers, args) 1 / edge$distance

    # Orthogonal and diagonal neighbors get the same value; edges from or to NA cells or off the map are NA
    tr = samc:::.tr_vals(r, const, 8)
    named_na = is.na(samc:::.tr_vals(r, "1/mean(x)", 8))
    expect_identical(is.na(tr), named_na)
    expect_true(all(tr[!named_na] == 1))

    # With the distance applied by the function, the values are 1 / distance, as for a list form function(x) 1
    expect_equal(samc:::.tr_vals(r, inv_distance_const, 8), samc:::.tr_vals(r, samc:::.legacy_fun(function(x) 1), 8),
                 tolerance = 1e-12)
    diag_dir = nb$dr != 0 & nb$dc != 0
    w = samc:::.tr_vals(r, inv_distance_const, 8)
    expect_equal(w[!named_na & rep(diag_dir, length(vals))], rep(1 / sqrt(2), sum(!named_na & rep(diag_dir, length(vals)))),
                 tolerance = 1e-12)

    # Explicit Q matrix: every edge between two non-NA cells has the value 1, normalized over those edges
    cells = which(!is.na(vals))
    q = matrix(0, length(cells), length(cells))
    for (s in seq_along(cells)) {
        row = (cells[s] - 1) %/% ncol(m) + 1
        col = (cells[s] - 1) %% ncol(m) + 1
        t = numeric(length(cells))
        for (d in seq_len(nrow(nb))) {
            r2 = row + nb$dr[d]
            c2 = col + nb$dc[d]
            if (r2 < 1 || r2 > nrow(m) || c2 < 1 || c2 > ncol(m)) next
            to = (r2 - 1) * ncol(m) + c2
            if (is.na(vals[to])) next
            t[match(to, cells)] = 1
        }
        q[s, ] = (1 - 0.05) * t / sum(t)
    }

    samc_obj = samc(m, abs, model = .rw_model(fun = const, kernel = 8, symmetric = TRUE))
    expect_equal(unname(as.matrix(samc_obj$q_matrix)), q, tolerance = 1e-12)

    # The list form function(x) 1 is divided by the distance, so its Q matrix differs
    listed = suppressWarnings(samc(m, abs, model = list(fun = function(x) 1, dir = 8, sym = TRUE)))
    expect_false(isTRUE(all.equal(unname(as.matrix(listed$q_matrix)), q)))
})

test_that(".rw_model() works with the direct, iter, and conv methods", {
    # The conv method does not support NA cells, so these use the helper fixture without NA cells
    res = testlist[[1]]$res
    abs = pmax(testlist[[1]]$abs, 0.00001)
    fid = testlist[[1]]$fid
    init = testlist[[1]]$init
    ref = samc(res, abs, fid, model = list(fun = "1/mean(x)", dir = 8))

    direct_obj = samc(res, abs, fid, model = .rw_model())
    expect_same_samc(direct_obj, ref)

    iter_obj = samc(res, abs, fid, model = .rw_model(), options = list(method = "iter"))
    expect_equal(iter_obj$solver, "iter")
    expect_equal(mortality(iter_obj, init = init), mortality(ref, init = init), tolerance = 1e-6)

    conv_obj = samc(res, abs, fid, model = .rw_model(), options = list(method = "conv", threads = 1))
    conv_list = samc(res, abs, fid, model = list(fun = "1/mean(x)", dir = 8), options = list(method = "conv", threads = 1))
    expect_identical(conv_obj@model, .rw_model())
    expect_identical(conv_obj@model, conv_list@model)
    expect_equal(mortality(conv_obj, init = init, time = time), mortality(conv_list, init = init, time = time), tolerance = 1e-12)
    expect_equal(mortality(conv_obj, init = init, time = time), mortality(ref, init = init, time = time), tolerance = 1e-6)
    expect_equal(mortality(conv_obj, init = init), mortality(ref, init = init), tolerance = 1e-6)

    conv4 = samc(res, abs, fid, model = .rw_model(kernel = 4), options = list(method = "conv", threads = 1))
    ref4 = samc(res, abs, fid, model = list(fun = "1/mean(x)", dir = 4))
    expect_equal(mortality(conv4, init = init), mortality(ref4, init = init), tolerance = 1e-6)

    # The sym of a list is not used for a named function
    conv_asym = samc(res, abs, fid, model = list(fun = "1/mean(x)", dir = 8), options = list(method = "conv", threads = 1))
    expect_identical(conv_asym@model, .rw_model())
    expect_equal(mortality(conv_asym, init = init, time = time), mortality(conv_list, init = init, time = time), tolerance = 1e-12)

    conv_msg = "Convolution currently only supports the '1/mean\\(x\\)' named function"
    expect_error(samc(res, abs, fid, model = list(fun = inv_mean, dir = 8, sym = TRUE), options = list(method = "conv")), conv_msg)
    expect_error(samc(res, abs, fid, model = .rw_model(fun = inv_mean_edge), options = list(method = "conv")), conv_msg)
    expect_error(samc(res, abs, fid, model = .rw_model(fun = inv_mean_edge, kernel = 4, symmetric = TRUE), options = list(method = "conv")),
                 conv_msg)

    # A user defined function works with the iter method
    user_iter = samc(res, abs, fid, model = .rw_model(fun = inv_mean_edge, symmetric = TRUE), options = list(method = "iter"))
    expect_equal(mortality(user_iter, init = init), mortality(ref, init = init), tolerance = 1e-6)
})

test_that("CRW and SSF lists are stored as lists", {
    res_r = terra::rast(testlist[[1]]$res, crs = "local")
    abs_r = terra::rast(testlist[[1]]$abs, crs = "local")

    ssf = list(name = "SSF", fun = "x[2]", dir = 4, ssc = 1)
    obj = samc(res_r, abs_r, model = ssf)
    expect_identical(obj@model, c(ssf, list(sym = FALSE)))
    expect_false(inherits(obj@model, "samc_model"))
})

test_that("RW lists with a user defined fun are wrapped", {
    obj = samc(model_res, model_abs, model = list(fun = inv_mean, dir = 4, sym = FALSE))
    f = obj@model$fun

    expect_s3_class(obj@model, "samc_model")
    expect_identical(names(formals(f)), c("edge", "layers", "args"))
    expect_identical(attr(f, "samc_legacy_fun"), inv_mean)

    # Calling the wrapper reads the values of the two cells from the first layer
    layers = list(c(2, 4, 8))
    expect_equal(f(list(from_cell = 1, to_cell = 3), layers, list()), 1 / 5, tolerance = 1e-12)
    expect_equal(f(list(from_cell = 3, to_cell = 2), layers, list()), 1 / 6, tolerance = 1e-12)

    # Named functions are not wrapped
    expect_identical(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 4))@model$fun, "1/mean(x)")
})

test_that("list form functions give the same transition values as the per-pair formula", {
    # The transition values of a list form function(x) are fun(c(from, to)) divided by the distance (RW, CRW) or
    # multiplied by distance^ssc (SSF), with from and to the values of the two cells
    reference = function(r, fun, k, ssc = NULL) {
        dist = samc:::.build_lookup_mat(r, k)
        if (!is.null(ssc)) dist = dist^ssc
        nb_cols = if (k == 4) c(2, 4, 6, 8) else c(1:4, 6:9)
        vals = terra::focalValues(r, 3)
        rows = terra::rowFromCell(r, seq_len(terra::ncell(r)))
        out = matrix(0, k, terra::ncell(r))
        for (j in seq_len(k)) {
            v = vapply(seq_len(nrow(vals)), function(i) fun(c(vals[i, 5], vals[i, nb_cols[j]])), numeric(1))
            step = dist[rows, nb_cols[j]]
            out[j, ] = if (is.null(ssc)) v / step else v * step
        }
        as.vector(out)
    }

    g = function(x) 1 / (mean(x) + x[1])
    h = function(x) x[2]
    m = matrix(c(1, 2, 3, 4, 5, NA, 7, 8, 9, 10, 11, 12), nrow = 3, byrow = TRUE)
    gl = terra::rast(nrows = 4, ncols = 6, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "EPSG:4326")
    terra::values(gl) = c(1:7, NA, 9:24)

    for (r in list(terra::rast(m, crs = "local"), gl)) {
        for (k in c(4, 8)) {
            # The masked values are those from or to NA cells or off the map
            tr = samc:::.tr_vals(r, samc:::.legacy_fun(g), k)
            ref = reference(r, g, k)
            expect_identical(is.na(tr), is.na(ref))
            expect_identical(tr[!is.na(tr)], ref[!is.na(ref)])

            # SSF: x[2] is NA for edges to NA cells or off the map; the edges from NA cells are masked
            ssf_tr = samc:::.tr_vals(r, samc:::.legacy_fun(h), k, ssc = 2)
            ssf_ref = reference(r, h, k, ssc = 2)
            from_na = rep(is.na(terra::values(r, mat = FALSE)), each = k)
            expect_identical(ssf_tr[!from_na], ssf_ref[!from_na])
            expect_true(all(is.na(ssf_tr[from_na])))
        }
    }

    expect_equal(samc:::.tr_vals(gl, samc:::.legacy_fun(inv_mean), 8), samc:::.tr_vals(gl, "1/mean(x)", 8), tolerance = 1e-12)
})

test_that("list form functions are called directly with the same results as the wrapper scaled by the distance", {
    # A function that gives values for NA inputs, so that the NA masking is covered on both paths
    f = function(x) sum(x, na.rm = TRUE) + x[1] / 3
    wrapped = samc:::.legacy_fun(f)
    unwrapped = wrapped
    attr(unwrapped, "samc_legacy_fun") = NULL
    unmarked = function(edge, layers, args) unwrapped(edge, layers, args) / edge$distance
    unmarked_ssf = function(edge, layers, args) unwrapped(edge, layers, args) * edge$distance^-0.7

    m = matrix(c(1, 2, 3, 4, 5, NA, 7, 8, 9, 10, 11, 12), nrow = 3, byrow = TRUE)
    gl = terra::rast(nrows = 4, ncols = 6, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "EPSG:4326")
    terra::values(gl) = c(1:7, NA, 9:24)

    for (r in list(terra::rast(m, crs = "local"), gl)) {
        for (k in c(4, 8)) {
            expect_equal(samc:::.tr_vals(r, wrapped, k), samc:::.tr_vals(r, unmarked, k), tolerance = 1e-12)
            expect_identical(samc:::.tr_vals(r, wrapped, k, ssc = -0.7), samc:::.tr_vals(r, unmarked_ssf, k, ssc = -0.7))
        }
    }
})

# Records every call of a transition function in `args$env`, and returns 1/mean(x)
recorder = function(edge, layers, args) {
    env = args$env
    env$n = env$n + 1L
    env$edges[[env$n]] = edge
    env$layer_names = names(layers)
    env$layer_length = length(layers)
    env$layer_values = layers[[1]]
    env$args = args
    2 / (layers[[1]][edge$from_cell] + layers[[1]][edge$to_cell])
}

new_recording = function() {
    env = new.env()
    env$n = 0L
    env$edges = list()
    env
}

# Collects the edges recorded by `recorder` as a data frame
edge_table = function(rec) {
    data.frame(
        from_cell = vapply(rec$edges, function(e) as.numeric(e$from_cell), numeric(1)),
        to_cell = vapply(rec$edges, function(e) as.numeric(e$to_cell), numeric(1)),
        row_offset = vapply(rec$edges, function(e) as.numeric(e$row_offset), numeric(1)),
        col_offset = vapply(rec$edges, function(e) as.numeric(e$col_offset), numeric(1)),
        kernel_index = vapply(rec$edges, function(e) as.numeric(e$kernel_index), numeric(1)),
        weight = vapply(rec$edges, function(e) e$weight, numeric(1)),
        distance = vapply(rec$edges, function(e) e$distance, numeric(1))
    )
}

test_that("edge, layers, and args are passed as documented", {
    edge_names = c("from_cell", "to_cell", "row_offset", "col_offset", "kernel_index", "weight", "distance")
    kernel_offsets = list(
        "4" = data.frame(row_offset = c(-1, 0, 0, 1), col_offset = c(0, -1, 1, 0)),
        "8" = data.frame(row_offset = c(-1, -1, -1, 0, 0, 1, 1, 1), col_offset = c(-1, 0, 1, -1, 1, -1, 0, 1))
    )

    m = matrix(c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12), nrow = 3, byrow = TRUE)
    abs = matrix(0.01, 3, 4)
    m_r = terra::rast(m, crs = "local")
    names(m_r) = "res"
    abs_r = terra::rast(abs, crs = "local")
    km = matrix(seq(10, 90, by = 10), 3, 3)

    for (k in c(4, 8)) {
        offsets = kernel_offsets[[as.character(k)]]

        for (input in c("matrix", "raster")) {
            rec = new_recording()
            a = list(env = rec, other = 1:3)
            if (input == "matrix") {
                obj = samc(m, abs, model = .rw_model(fun = recorder, kernel = k, args = a))
            } else {
                obj = samc(m_r, abs_r, model = .rw_model(fun = recorder, kernel = k, args = a))
            }

            # The model keeps args
            expect_identical(obj@model$args, a)

            # One call per cell and neighbor
            expect_equal(rec$n, length(m) * k)

            # args is passed unchanged
            expect_identical(rec$args, a)

            # One layer with the values in cell order, named only for raster input
            expect_identical(rec$layer_length, 1L)
            expect_identical(rec$layer_values, as.numeric(t(m)))
            if (input == "matrix") {
                expect_null(rec$layer_names)
            } else {
                expect_identical(rec$layer_names, "res")
            }

            expect_true(all(vapply(rec$edges, function(e) identical(names(e), edge_names), logical(1))))
            expect_true(all(vapply(rec$edges, function(e) all(lengths(e) == 1L), logical(1))))
            edges = edge_table(rec)

            # Every cell and neighbor exactly once
            key = paste(edges$from_cell, edges$row_offset, edges$col_offset)
            expect_false(anyDuplicated(key) > 0)
            expect_setequal(key, paste(rep(seq_along(m), each = k), offsets$row_offset, offsets$col_offset))

            # to_cell is the cell at the offsets from from_cell (row-major cell numbers), NA off the map
            row = (edges$from_cell - 1) %/% ncol(m) + 1
            col = (edges$from_cell - 1) %% ncol(m) + 1
            to_row = row + edges$row_offset
            to_col = col + edges$col_offset
            expected_to = ifelse(to_row < 1 | to_row > nrow(m) | to_col < 1 | to_col > ncol(m), NA, (to_row - 1) * ncol(m) + to_col)
            expect_identical(edges$to_cell, expected_to)

            # kernel_index is the R linear index of [2 + row_offset, 2 + col_offset] in a 3x3 matrix
            expect_identical(km[edges$kernel_index], km[cbind(2 + edges$row_offset, 2 + edges$col_offset)])
            expect_setequal(edges$kernel_index, if (k == 4) c(2, 4, 6, 8) else c(1:4, 6:9))
            expect_true(all(edges$kernel_index[edges$row_offset == -1 & edges$col_offset == 0] == 4))
            expect_true(all(edges$kernel_index[edges$row_offset == 0 & edges$col_offset == -1] == 2))

            # distance in cell units, and the weight is the kernel value, 1 for every included neighbor
            expect_equal(edges$distance, sqrt(edges$row_offset^2 + edges$col_offset^2))
            orthogonal = edges$row_offset == 0 | edges$col_offset == 0
            expect_equal(edges$distance[orthogonal], rep(1, sum(orthogonal)))
            expect_equal(edges$distance[!orthogonal], rep(sqrt(2), sum(!orthogonal)))
            expect_identical(edges$weight, rep(1, nrow(edges)))
        }
    }

    # A missing args reaches the function as an empty list
    seen = new.env()
    f = function(edge, layers, args) {
        seen$args = args
        1
    }
    samc:::.tr_vals(m_r, f, 4, args = NULL)
    expect_identical(seen$args, list())
})

test_that("CRW and SSF lists accept function(x) and wrap it", {
    res_r = terra::rast(testlist[[1]]$res, crs = "local")
    abs_r = terra::rast(testlist[[1]]$abs, crs = "local")
    f = function(x) x[2]

    a = suppressWarnings(samc(res_r, abs_r, model = list(name = "SSF", fun = f, dir = 4, sym = FALSE, ssc = 1)))
    b = suppressWarnings(samc(res_r, abs_r, model = list(name = "SSF", fun = "x[2]", dir = 4, ssc = 1)))
    expect_identical(attr(a@model$fun, "samc_legacy_fun"), f)
    expect_equal(a$p_matrix, b$p_matrix, tolerance = 1e-12)

    crw = list(name = "CRW", fun = inv_mean, dir = 8, sym = TRUE, dist = "vonMises", kappa = 2)
    a = suppressWarnings(samc(res_r, abs_r, model = crw))
    crw$fun = "1/mean(x)"
    b = suppressWarnings(samc(res_r, abs_r, model = crw))
    expect_identical(attr(a@model$fun, "samc_legacy_fun"), inv_mean)
    expect_equal(a$p_matrix, b$p_matrix, tolerance = 1e-12)
})


test_that("sym is optional in RW lists", {
    # Named function: sym comes from the lookup
    m = samc:::.validate_model(list(fun = "1/mean(x)", dir = 8), "direct")
    expect_true(m$symmetric)
    expect_identical(m, .rw_model())
    expect_identical(samc:::.validate_model(list(name = "RW", fun = "1/mean(x)", dir = 4), "direct"), .rw_model(kernel = 4))

    # User defined function: sym defaults to FALSE
    mu = samc:::.validate_model(list(fun = inv_mean, dir = 4), "direct")
    expect_false(mu$symmetric)
    expect_identical(mu$symmetric, samc:::.validate_model(list(fun = inv_mean, dir = 4, sym = FALSE), "direct")$symmetric)

    res = testlist[[1]]$res
    abs = testlist[[1]]$abs
    a = samc(res, abs, model = list(fun = inv_mean, dir = 8))
    b = samc(res, abs, model = list(fun = inv_mean, dir = 8, sym = FALSE))
    expect_false(a@model$symmetric)
    expect_equal(a$p_matrix, b$p_matrix, tolerance = 1e-12)

    a = samc(res, abs, model = list(fun = "1/mean(x)", dir = 8))
    b = samc(res, abs, model = list(fun = "1/mean(x)", dir = 8))
    expect_true(a@model$symmetric)
    expect_equal(a$p_matrix, b$p_matrix, tolerance = 1e-12)

    # A supplied sym is still validated
    expect_error(samc:::.validate_model(list(fun = inv_mean, dir = 8, sym = NA), "direct"), "`sym` must be set to either TRUE or FALSE")
    expect_error(samc:::.validate_model(list(fun = "1/mean(x)", dir = 8, sym = NULL), "direct"), "`sym` must be set to either TRUE or FALSE")
})


sym_warned = function(expr) any(grepl("has no effect", testthat::capture_warnings(expr)))
sym_msg = "`sym` has no effect when `fun` is a named function and should be removed from the model list"

test_that("a model list with sym and a named function gives a warning", {
    res_r = terra::rast(testlist[[1]]$res, crs = "local")
    abs_r = terra::rast(testlist[[1]]$abs, crs = "local")

    rw = list(fun = "1/mean(x)", dir = 8)
    crw = list(name = "CRW", fun = "1/mean(x)", dir = 8, dist = "vonMises", kappa = 1)
    ssf = list(name = "SSF", fun = "x[2]", dir = 4, ssc = 1)

    for (m in list(rw, crw, ssf)) {
        base = suppressWarnings(samc(res_r, abs_r, model = m))

        for (s in c(TRUE, FALSE)) {
            expect_warning(with_sym <- samc(res_r, abs_r, model = c(m, list(sym = s))), sym_msg, fixed = TRUE)
            expect_identical(with_sym@model$fun, m$fun)
            expect_equal(survival(with_sym), survival(base), tolerance = 1e-12)
            expect_equal(dispersal(with_sym, origin = 1, dest = 5), dispersal(base, origin = 1, dest = 5), tolerance = 1e-12)
        }

        expect_false(sym_warned(samc(res_r, abs_r, model = m)))
    }

    # RW lists give the same model object with or without sym
    suppressWarnings(rw_sym <- samc(res_r, abs_r, model = c(rw, list(sym = FALSE))))
    expect_identical(rw_sym@model, samc(res_r, abs_r, model = rw)@model)
    expect_identical(rw_sym@model, samc(res_r, abs_r, model = .rw_model())@model)
    expect_true(rw_sym@model$symmetric)

    # The warning is given once per call
    expect_warning(samc(res_r, abs_r, model = c(rw, list(sym = TRUE))), sym_msg, fixed = TRUE)
    w = testthat::capture_warnings(samc(res_r, abs_r, model = c(crw, list(sym = TRUE))))
    expect_length(grep("has no effect", w), 1)

    # An invalid sym is still an error
    expect_error(samc(res_r, abs_r, model = c(rw, list(sym = NA))), "`sym` must be set to either TRUE or FALSE")
})

test_that("sym with a user defined function in a model list gives no warning", {
    res_r = terra::rast(testlist[[1]]$res, crs = "local")
    abs_r = terra::rast(testlist[[1]]$abs, crs = "local")

    expect_false(sym_warned(samc(res_r, abs_r, model = list(fun = inv_mean, dir = 8, sym = TRUE))))
    expect_false(sym_warned(samc(res_r, abs_r, model = list(fun = inv_mean, dir = 8, sym = FALSE))))
    expect_false(sym_warned(samc(res_r, abs_r, model = list(name = "CRW", fun = inv_mean, dir = 8, sym = TRUE, dist = "vonMises", kappa = 1))))
    expect_false(sym_warned(samc(res_r, abs_r, model = list(name = "SSF", fun = function(x) 1 / x[2], dir = 4, sym = FALSE, ssc = 1))))
})

test_that("a samc_model object does not give the sym warning", {
    res_r = terra::rast(testlist[[1]]$res, crs = "local")
    abs_r = terra::rast(testlist[[1]]$abs, crs = "local")

    expect_false(sym_warned(samc(res_r, abs_r, model = .rw_model())))
    expect_false(sym_warned(samc(res_r, abs_r, model = .rw_model(fun = inv_mean_edge, symmetric = TRUE))))
})

# Global lonlat raster with 3 rows and 4 columns, so that edges cross the date line
lonlat_edge_r = function() {
    r = terra::rast(nrows = 3, ncols = 4, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "EPSG:4326")
    terra::values(r) = seq_len(12)
    r
}

test_that("edge elements on a global lonlat raster use meters, weight 1, and wrapped cells", {
    r = lonlat_edge_r()
    nr = terra::nrow(r)
    nc = terra::ncol(r)

    for (k in c(4, 8)) {
        rec = new_recording()
        samc:::.tr_vals(r, recorder, k, args = list(env = rec))
        edges = edge_table(rec)
        expect_equal(nrow(edges), nr * nc * k)

        row = (edges$from_cell - 1) %/% nc + 1
        col = (edges$from_cell - 1) %% nc + 1
        to_row = row + edges$row_offset
        to_col = (col + edges$col_offset - 1) %% nc + 1 # wraps at the date line
        on_map = to_row >= 1 & to_row <= nr
        expected_to = ifelse(on_map, (to_row - 1) * nc + to_col, NA)
        expect_identical(edges$to_cell, expected_to)

        # Edges across the date line go to the wrapped cell of the same row
        crossing = on_map & (col + edges$col_offset < 1 | col + edges$col_offset > nc)
        expect_true(any(crossing))
        expect_true(all(edges$to_cell[crossing] %in% c(1, 4, 5, 8, 9, 12)))

        expect_identical(edges$weight, rep(1, nrow(edges)))

        # Distance is the geodesic distance between cell centers in meters
        ok = on_map
        from_xy = terra::xyFromCell(r, edges$from_cell[ok])
        to_xy = terra::xyFromCell(r, edges$to_cell[ok])
        expected_d = terra::distance(from_xy, to_xy, lonlat = TRUE, pairwise = TRUE)
        expect_equal(edges$distance[ok], expected_d, tolerance = 1e-6)

        # The distance of the same offset differs between latitudes
        east = edges$col_offset == 1 & edges$row_offset == 0
        expect_gt(length(unique(round(edges$distance[east]))), 1)
        expect_equal(edges$distance[east & row == 2], rep(edges$distance[east & row == 2][1], nc))
    }
})

test_that("an edge form function gives the same P matrix as the named function with NA cells and lonlat input", {
    # Planar raster with NA cells
    m = matrix(c(1, 2, NA, 4, 5, 6, 7, 8, 9, NA, 11, 12), nrow = 3, byrow = TRUE)
    abs = matrix(0.05, 3, 4)
    abs[is.na(m)] = NA
    na_cells = which(is.na(as.vector(t(m))))

    # Global lonlat raster with NA cells
    r = terra::rast(nrows = 4, ncols = 8, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "EPSG:4326")
    terra::values(r) = 1 + (seq_len(32) %% 5)
    r[c(1, 8, 12, 20)] = NA
    r_abs = r * 0 + 0.05

    for (k in c(4, 8)) {
        named = samc(m, abs, model = .rw_model(kernel = k))
        user = samc(m, abs, model = .rw_model(fun = inv_mean_edge, kernel = k))
        expect_equal(user$p_matrix, named$p_matrix, tolerance = 1e-12)
        expect_equal(nrow(user$p_matrix), sum(!is.na(m)) + 1)

        # NA cells have no state
        expect_equal(user@nodes, sum(!is.na(m)))

        named_r = samc(r, r_abs, model = .rw_model(kernel = k))
        user_r = samc(r, r_abs, model = .rw_model(fun = inv_mean_edge, kernel = k))
        expect_equal(user_r$p_matrix, named_r$p_matrix, tolerance = 1e-12)
        expect_equal(nrow(user_r$p_matrix), sum(!is.na(terra::values(r))) + 1)

        # Edge values from or to NA cells are NA even though the function returns a value
        tr = samc:::.tr_vals(terra::rast(m, crs = "local"), function(edge, layers, args) 1, k)
        from_na = rep(is.na(as.vector(t(m))), each = k)
        expect_true(all(is.na(tr[from_na])))
        expect_identical(is.na(tr), is.na(samc:::.tr_vals(terra::rast(m, crs = "local"), "1/mean(x)", k)))
    }
})

test_that("the P matrix of an edge form function follows the documented construction", {
    nr = 2
    nc = 3
    n = nr * nc
    abs = matrix(c(0.1, 0.2, 0.05, 0.3, 0.1, 0.15), nr, nc, byrow = TRUE)
    fid = matrix(c(0.05, 0.1, 0.2, 0.0, 0.25, 0.1), nr, nc, byrow = TRUE)
    m = matrix(1, nr, nc)

    # Asymmetric rule using the to cell, the offsets, and the kernel index
    rule = function(edge, layers, args) {
        edge$to_cell + 2 * edge$col_offset + edge$kernel_index / 10 + 5
    }

    for (k in c(4, 8)) {
        steps = if (k == 4) {
            data.frame(dr = c(-1, 0, 0, 1), dc = c(0, -1, 1, 0))
        } else {
            data.frame(dr = c(-1, -1, -1, 0, 0, 1, 1, 1), dc = c(-1, 0, 1, -1, 1, -1, 0, 1))
        }

        # Transition values by hand, from the documented edge elements
        expected = matrix(0, n + 1, n + 1)
        for (from in seq_len(n)) {
            row = (from - 1) %/% nc + 1
            col = (from - 1) %% nc + 1
            tr = numeric(n)
            for (s in seq_len(nrow(steps))) {
                r2 = row + steps$dr[s]
                c2 = col + steps$dc[s]
                if (r2 < 1 || r2 > nr || c2 < 1 || c2 > nc) next
                to = (r2 - 1) * nc + c2
                kernel_index = 2 + steps$dr[s] + 3 * (1 + steps$dc[s])
                tr[to] = to + 2 * steps$dc[s] + kernel_index / 10 + 5
            }
            a = abs[row, col]
            f = fid[row, col]
            expected[from, ] = c((1 - a - f) * tr / sum(tr), a)
            expected[from, from] = f
        }
        expected[n + 1, n + 1] = 1

        obj = samc(m, abs, fid, model = .rw_model(fun = rule, kernel = k))
        expect_equal(unname(as.matrix(obj$p_matrix)), expected, tolerance = 1e-12)
        expect_equal(unname(rowSums(as.matrix(obj$p_matrix))), rep(1, n + 1), tolerance = 1e-12)
    }
})


# Vectorized user defined functions

# An asymmetric function that uses from_cell (and not to_cell), the offsets, kernel_index (with a 3x3 matrix in
# args), weight, and distance. It is elementwise, so it works for one edge and for many edges at once.
asym_args = list(km = matrix(c(1.5, 2, 2.5, 3, 0, 3.5, 4, 4.5, 5), 3, 3))
asym_edge = function(edge, layers, args) {
    res = layers[[1]]
    args$km[edge$kernel_index] * (res[edge$from_cell] + 0.5 * edge$row_offset + 0.25 * edge$col_offset + 3) /
        (edge$weight * edge$distance)
}

# A projected raster with NA cells, and a global lonlat raster with NA cells
vec_proj_r = function() {
    m = matrix((seq_len(35) * 7) %% 11 + 1, nrow = 7, byrow = TRUE)
    m[c(3, 9, 17, 30)] = NA
    terra::rast(m, crs = "local")
}
vec_lonlat_r = function() {
    r = terra::rast(nrows = 4, ncols = 8, xmin = -180, xmax = 180, ymin = -90, ymax = 90, crs = "EPSG:4326")
    terra::values(r) = 1 + (seq_len(32) %% 5)
    r[c(1, 8, 12, 20)] = NA
    r
}

test_that(".rw_model() validates vectorized", {
    fields = c("name", "fun", "kernel", "args", "symmetric", "vectorized")

    msg = "`vectorized` must be set to either TRUE or FALSE"
    for (v in list(NA, "TRUE", c(TRUE, FALSE), 1, NULL, logical(0))) {
        expect_error(.rw_model(fun = inv_mean_edge, vectorized = v), msg, fixed = TRUE)
        expect_error(.rw_model(vectorized = v), msg, fixed = TRUE)
    }

    named_msg = "`vectorized` must be FALSE when `fun` is a named function"
    expect_error(.rw_model(vectorized = TRUE), named_msg, fixed = TRUE)
    expect_error(.rw_model(fun = "1/mean(x)", kernel = 4, vectorized = TRUE), named_msg, fixed = TRUE)
    expect_identical(.rw_model(vectorized = FALSE), .rw_model())
    expect_false(.rw_model()$vectorized)
    expect_false(.rw_model(fun = inv_mean_edge)$vectorized)

    # The fields of the object, in order
    mv = .rw_model(inv_mean_edge, 4, list(a = 1), symmetric = TRUE, vectorized = TRUE)
    expect_identical(names(mv), fields)
    expect_identical(unclass(mv), list(name = "RW", fun = inv_mean_edge, kernel = 4, args = list(a = 1), symmetric = TRUE, vectorized = TRUE))
    expect_identical(names(.rw_model()), fields)
    expect_identical(samc:::.validate_rw_model(rev(unclass(mv))), mv)

    # Named-only, and not partially matched
    expect_error(.rw_model(inv_mean_edge, 8, list(), TRUE, TRUE), "Arguments after `args` in `.rw_model()` must be named: `symmetric`, `vectorized`",
                 fixed = TRUE)
    expect_error(.rw_model(fun = inv_mean_edge, vec = TRUE), "Unknown argument in `.rw_model()`: vec", fixed = TRUE)
    expect_error(.rw_model(fun = inv_mean_edge, vectorize = TRUE), "Unknown argument in `.rw_model()`: vectorize", fixed = TRUE)

    # Lists are converted with vectorized = FALSE, and have no vectorized argument
    expect_false(samc:::.validate_model(list(fun = inv_mean, dir = 8), "direct")$vectorized)
    expect_false(samc:::.validate_model(list(fun = "1/mean(x)", dir = 8), "direct")$vectorized)
    expect_false(samc:::.as_samc_model(list(fun = inv_mean, dir = 8, sym = TRUE))$vectorized)
    expect_identical(names(samc:::.validate_model(list(fun = inv_mean, dir = 8), "direct")), fields)
    expect_error(samc(model_res, model_abs, model = list(fun = inv_mean, dir = 8, vectorized = TRUE)), "Unknown argument in model: vectorized$")
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 8, vectorized = FALSE)), "Unknown argument in model: vectorized$")

    # Modified objects are revalidated, also by samc()
    m = .rw_model(fun = inv_mean_edge)
    m$vectorized = NULL
    expect_error(samc:::.validate_rw_model(m), "Missing argument in model: vectorized$")
    expect_error(samc(model_res, model_abs, model = m), "Missing argument in model: vectorized$")

    m = .rw_model(fun = inv_mean_edge)
    m$vectorized = NA
    expect_error(samc(model_res, model_abs, model = m), msg, fixed = TRUE)

    m = .rw_model()
    m$vectorized = TRUE
    expect_error(samc:::.validate_rw_model(m), named_msg, fixed = TRUE)
    expect_error(samc(model_res, model_abs, model = m), named_msg, fixed = TRUE)

    legacy_msg = "`vectorized` must be FALSE when `fun` is a function(x) from a model list"
    m = samc:::.validate_model(list(fun = inv_mean, dir = 8), "direct")
    m$vectorized = TRUE
    expect_error(samc:::.validate_rw_model(m), legacy_msg, fixed = TRUE)
    expect_error(samc(model_res, model_abs, model = m), legacy_msg, fixed = TRUE)
    expect_error(.rw_model(fun = samc:::.legacy_fun(inv_mean), vectorized = TRUE), legacy_msg, fixed = TRUE)
    expect_false(.rw_model(fun = samc:::.legacy_fun(inv_mean))$vectorized)

    # Type checks come before the named function checks, and unknown arguments last
    expect_error(samc:::.validate_rw_model(list(name = "RW", fun = "1/mean(x)", kernel = 8, args = list(a = 1), symmetric = FALSE,
                                                vectorized = NA)), msg, fixed = TRUE)
    expect_error(samc:::.validate_rw_model(list(name = "RW", fun = "1/mean(x)", kernel = 8, args = list(), symmetric = TRUE,
                                                vectorized = TRUE, foo = 1)), named_msg, fixed = TRUE)
    expect_error(samc:::.validate_rw_model(list(name = "RW", fun = "1/mean(x)", kernel = 8, args = list(), symmetric = TRUE,
                                                vectorized = FALSE, foo = 1)), "Unknown argument in model: foo$")
})

test_that("vectorized and per-edge calls give the same P matrix", {
    m = matrix(c(1, 2, NA, 4, 5, 6, 7, 8, 9, NA, 11, 12), nrow = 3, byrow = TRUE)
    m_abs = matrix(0.05, 3, 4)
    m_abs[is.na(m)] = NA
    gl = vec_lonlat_r()

    res = testlist[[1]]$res
    abs = testlist[[1]]$abs

    inputs = list(
        matrix = list(res, abs),
        raster = list(terra::rast(res, crs = "local"), terra::rast(abs, crs = "local")),
        na = list(m, m_abs),
        lonlat = list(gl, gl * 0 + 0.05))

    for (k in c(4, 8)) {
        for (input in inputs) {
            named = samc(input[[1]], input[[2]], model = .rw_model(kernel = k))

            per_edge = samc(input[[1]], input[[2]], model = .rw_model(inv_mean_edge, k))
            vec = samc(input[[1]], input[[2]], model = .rw_model(inv_mean_edge, k, vectorized = TRUE))
            expect_true(vec@model$vectorized)
            expect_equal(vec$p_matrix, per_edge$p_matrix, tolerance = 1e-12)
            expect_equal(vec$p_matrix, named$p_matrix, tolerance = 1e-12)

            per_edge = samc(input[[1]], input[[2]], model = .rw_model(asym_edge, k, asym_args))
            vec = samc(input[[1]], input[[2]], model = .rw_model(asym_edge, k, asym_args, vectorized = TRUE))
            expect_equal(vec$p_matrix, per_edge$p_matrix, tolerance = 1e-12)
        }
    }
})

test_that("vectorized .tr_vals() gives the per-edge values for any block size", {
    legacy = samc:::.legacy_fun(function(x) 1 / (mean(x) + x[1]))

    for (r in list(vec_proj_r(), vec_lonlat_r(), lonlat_edge_r())) {
        nc = terra::ncol(r)
        # One row per block, rows that do not divide the number of rows evenly, and a single block
        for (bc in c(1, nc, 3 * nc, 2.5e5)) {
            for (k in c(4, 8)) {
                for (f in list(list(inv_mean_edge, list()), list(asym_edge, asym_args))) {
                    per_edge = samc:::.tr_vals(r, f[[1]], k, args = f[[2]], block_cells = bc)
                    vec = samc:::.tr_vals(r, f[[1]], k, args = f[[2]], block_cells = bc, vectorized = TRUE)
                    expect_identical(is.na(vec), is.na(per_edge))
                    expect_equal(vec, per_edge, tolerance = 1e-12)
                    expect_identical(typeof(vec), "double")
                    expect_null(attributes(vec))
                }

                # Named and list functions do not use vectorized
                expect_identical(samc:::.tr_vals(r, "1/mean(x)", k, block_cells = bc, vectorized = TRUE),
                                 samc:::.tr_vals(r, "1/mean(x)", k, block_cells = bc))
                expect_identical(samc:::.tr_vals(r, legacy, k, block_cells = bc, vectorized = TRUE),
                                 samc:::.tr_vals(r, legacy, k, block_cells = bc))
                expect_identical(samc:::.tr_vals(r, legacy, k, ssc = 1.5, block_cells = bc, vectorized = TRUE),
                                 samc:::.tr_vals(r, legacy, k, ssc = 1.5, block_cells = bc))
            }
        }
    }
})

test_that("an asymmetric vectorized function gives the same values as the per-edge function", {
    r = vec_proj_r()
    vals = terra::values(r, mat = FALSE)
    nc = terra::ncol(r)

    for (k in c(4, 8)) {
        nb = samc:::.nb_steps(k)
        per_edge = samc:::.tr_vals(r, asym_edge, k, args = asym_args)
        vec = samc:::.tr_vals(r, asym_edge, k, args = asym_args, vectorized = TRUE)
        expect_equal(vec, per_edge, tolerance = 1e-12)

        # The values by hand, from the documented edge elements
        expected = matrix(NA_real_, k, length(vals))
        for (cell in seq_along(vals)) {
            row = (cell - 1) %/% nc + 1
            col = (cell - 1) %% nc + 1
            for (j in seq_len(k)) {
                r2 = row + nb$dr[j]
                c2 = col + nb$dc[j]
                if (r2 < 1 || r2 > terra::nrow(r) || c2 < 1 || c2 > nc) next
                to = (r2 - 1) * nc + c2
                if (is.na(vals[cell]) || is.na(vals[to])) next
                ki = 2 + nb$dr[j] + 3 * (1 + nb$dc[j])
                expected[j, cell] = asym_args$km[ki] * (vals[cell] + 0.5 * nb$dr[j] + 0.25 * nb$dc[j] + 3) /
                    sqrt(nb$dr[j]^2 + nb$dc[j]^2)
            }
        }
        expect_equal(vec, as.vector(expected), tolerance = 1e-12)

        # The values of the two directions of a pair of cells differ: west from cell 18 and east from cell 17
        dim(per_edge) = c(k, length(vals))
        w = which(nb$dr == 0 & nb$dc == -1)
        e = which(nb$dr == 0 & nb$dc == 1)
        expect_false(anyNA(c(per_edge[w, 18], per_edge[e, 17])))
        expect_false(isTRUE(all.equal(per_edge[w, 18], per_edge[e, 17])))
    }

    res_r = terra::rast(model_res, crs = "local")
    abs_r = terra::rast(model_abs, crs = "local")
    for (k in c(4, 8)) {
        a = samc(res_r, abs_r, model = .rw_model(asym_edge, k, asym_args))
        b = samc(res_r, abs_r, model = .rw_model(asym_edge, k, asym_args, vectorized = TRUE))
        expect_equal(b$p_matrix, a$p_matrix, tolerance = 1e-12)
        expect_false(isTRUE(all.equal(as.matrix(b$p_matrix), t(as.matrix(b$p_matrix)))))
    }
})

test_that("a vectorized function is called with vectors of the per-edge elements", {
    edge_names = c("from_cell", "to_cell", "row_offset", "col_offset", "kernel_index", "weight", "distance")

    # The first two rows are NA, so that the first blocks have no edges between two non-NA cells
    m = matrix(c(rep(NA, 10), 1:30), nrow = 8, byrow = TRUE)
    m[c(5, 6), c(2, 4)] = NA
    proj = terra::rast(m, crs = "local")

    for (r in list(proj, vec_lonlat_r(), lonlat_edge_r())) {
        nr = terra::nrow(r)
        nc = terra::ncol(r)

        for (bc in c(1, 3 * nc, 2.5e5)) {
            block_rows = max(1, bc %/% nc)
            nblocks = ceiling(nr / block_rows)

            for (k in c(4, 8)) {
                rec_e = new_recording()
                tr_e = samc:::.tr_vals(r, recorder, k, args = list(env = rec_e), block_cells = bc)
                rec_v = new_recording()
                tr_v = samc:::.tr_vals(r, recorder, k, args = list(env = rec_v), block_cells = bc, vectorized = TRUE)
                expect_equal(tr_v, tr_e, tolerance = 1e-12)

                # All seven elements, in order and with the same lengths, on every call
                expect_true(all(vapply(rec_v$edges, function(e) identical(names(e), edge_names), logical(1))))
                expect_true(all(vapply(rec_v$edges, function(e) length(unique(lengths(e))) == 1L, logical(1))))

                # The same storage types as the per-edge calls
                types = vapply(rec_e$edges[[1]], typeof, character(1))
                expect_true(all(vapply(rec_e$edges, function(e) identical(vapply(e, typeof, character(1)), types), logical(1))))
                expect_true(all(vapply(rec_v$edges, function(e) identical(vapply(e, typeof, character(1)), types), logical(1))))

                # Block calls have more than one edge (nc > 1); the spot-check calls have one
                n = vapply(rec_v$edges, function(e) length(e$from_cell), integer(1))
                block = n > 1L
                expect_equal(sum(block), nblocks * k)

                # The edges of the block calls, concatenated, are the per-edge edges in the same order
                for (nm in edge_names) {
                    expect_identical(do.call(c, lapply(rec_v$edges[block], `[[`, nm)), do.call(c, lapply(rec_e$edges, `[[`, nm)))
                }

                # Spot-check calls: at most ceiling(100 / k) per kernel entry, at least one for each kernel entry with an
                # edge between two non-NA cells, and each identical to the per-edge call for the same edge
                singles = rec_v$edges[!block]
                dim(tr_e) = c(k, nr * nc)
                checkable = samc:::.nb_steps(k)
                kernel_index = 2L + checkable$dr + 3L * (1L + checkable$dc)
                expected_ki = kernel_index[rowSums(!is.na(tr_e)) > 0]
                single_ki = vapply(singles, function(e) e$kernel_index, integer(1))
                expect_lte(length(singles), k * ceiling(100 / k))
                expect_setequal(single_ki, expected_ki)
                expect_true(all(table(single_ki) <= ceiling(100 / k)))

                per_edge_key = vapply(rec_e$edges, function(e) paste(e$from_cell, e$kernel_index), character(1))
                for (e in singles) {
                    expect_identical(e, rec_e$edges[[match(paste(e$from_cell, e$kernel_index), per_edge_key)]])
                    expect_false(is.na(e$to_cell))
                    expect_false(is.na(terra::values(r, mat = FALSE)[e$from_cell]) || is.na(terra::values(r, mat = FALSE)[e$to_cell]))
                }

                # With one block, each kernel entry is checked on all of its edges between two non-NA cells, or on the
                # sample size when there are more
                if (nblocks == 1) expect_equal(length(singles), sum(pmin(ceiling(100 / k), rowSums(!is.na(tr_e)))))
            }
        }
    }
})

test_that("a vectorized function must return one numeric value per edge", {
    r = terra::rast(matrix(1:12, 3, 4, byrow = TRUE), crs = "local")
    len_msg = function(len) paste0("With `vectorized = TRUE`, `fun` must return a numeric vector of length 12 (one value per edge), not length ", len)
    class_msg = function(cls) {
        paste0("With `vectorized = TRUE`, `fun` must return a numeric vector of length 12 (one value per edge), not an object of class \"", cls, "\"")
    }

    bad = list(
        list(function(edge, layers, args) 1, len_msg(1)),
        list(function(edge, layers, args) rep(1, length(edge$from_cell) + 1), len_msg(13)),
        list(function(edge, layers, args) numeric(0), len_msg(0)),
        list(function(edge, layers, args) rep(NA, length(edge$from_cell) - 1), len_msg(11)),
        list(function(edge, layers, args) rep("1", length(edge$from_cell)), class_msg("character")),
        list(function(edge, layers, args) as.list(rep(1, length(edge$from_cell))), class_msg("list")),
        list(function(edge, layers, args) NULL, class_msg("NULL")),
        list(function(edge, layers, args) rep(TRUE, length(edge$from_cell)), class_msg("logical")),
        list(function(edge, layers, args) factor(edge$from_cell), class_msg("factor")))

    for (b in bad) {
        for (k in c(4, 8)) {
            expect_error(samc:::.tr_vals(r, b[[1]], k, vectorized = TRUE), b[[2]], fixed = TRUE)
        }
        err = tryCatch(samc(r, r * 0 + 0.05, model = .rw_model(b[[1]], 4, vectorized = TRUE)), error = function(e) e)
        expect_s3_class(err, "error")
        expect_identical(conditionMessage(err), b[[2]])
        expect_null(conditionCall(err))
    }

    # An all-NA logical vector of the right length is no transitions
    for (k in c(4, 8)) {
        tr = samc:::.tr_vals(r, function(edge, layers, args) rep(NA, length(edge$from_cell)), k, vectorized = TRUE)
        expect_identical(tr, rep(NA_real_, 12 * k))
    }

    # Integer values and values with attributes are stored as plain doubles
    tr = samc:::.tr_vals(r, function(edge, layers, args) matrix(rep(2L, length(edge$from_cell)), ncol = 1), 4, vectorized = TRUE)
    expect_identical(tr, samc:::.tr_vals(r, function(edge, layers, args) 2, 4))
    expect_identical(samc:::.vec_result(structure(c(a = 1L, b = 2L), foo = "x"), 2), c(1, 2))
    expect_identical(samc:::.vec_result(c(NA, NA), 2), c(NA_real_, NA_real_))
})

test_that("a vectorized function that is not elementwise gives an error", {
    vals = c(3, 8, 1, 6, 2, 9, 4, 7, 5, 12, 10, 11)
    r = terra::rast(matrix(vals, 3, 4, byrow = TRUE), crs = "local")
    msg = "With `vectorized = TRUE`, the value of each edge must depend only on that edge"

    not_elementwise = list(
        function(edge, layers, args) cumsum(rep(1, length(edge$from_cell))),
        function(edge, layers, args) rev(layers[[1]][edge$from_cell]),
        function(edge, layers, args) rep(length(edge$from_cell), length(edge$from_cell)),
        function(edge, layers, args) layers[[1]][edge$from_cell] / max(layers[[1]][edge$from_cell], na.rm = TRUE),
        function(edge, layers, args) layers[[1]][edge$from_cell] * (1 + 1e-6 * (length(edge$from_cell) > 1)))

    for (f in not_elementwise) {
        for (k in c(4, 8)) {
            for (bc in c(1, 2.5e5)) {
                expect_error(samc:::.tr_vals(r, f, k, block_cells = bc, vectorized = TRUE), msg, fixed = TRUE)
                expect_length(samc:::.tr_vals(r, f, k, block_cells = bc), 12 * k)
            }
        }
        err = tryCatch(samc(r, r * 0 + 0.05, model = .rw_model(f, 8, vectorized = TRUE)), error = function(e) e)
        expect_s3_class(err, "error")
        expect_true(startsWith(conditionMessage(err), msg))
        expect_null(conditionCall(err))
    }

    # The first edge that differs, with both values. With kernel 4, the first direction is up (to the previous row),
    # and the first edge between two non-NA cells is from cell 5 to cell 1.
    expect_error(samc:::.tr_vals(r, not_elementwise[[3]], 4, vectorized = TRUE),
                 paste0(msg, ". For the edge from cell 5 to cell 1, `fun` returned 12 with all edges of the call and 1 with the edge alone"),
                 fixed = TRUE)

    # A single edge result that is not a single numeric value
    f = function(edge, layers, args) if (length(edge$from_cell) > 1) rep(1, length(edge$from_cell)) else "1"
    expect_error(samc:::.tr_vals(r, f, 4, vectorized = TRUE),
                 paste0(msg, ". For the edge from cell 5 to cell 1, `fun` returned 1 with all edges of the call and an object of class ",
                        "\"character\" and length 1 with the edge alone"), fixed = TRUE)
    f = function(edge, layers, args) if (length(edge$from_cell) > 1) rep(1, length(edge$from_cell)) else c(1, 1)
    expect_error(samc:::.tr_vals(r, f, 4, vectorized = TRUE), "an object of class \"numeric\" and length 2 with the edge alone", fixed = TRUE)
    f = function(edge, layers, args) if (length(edge$from_cell) > 1) rep(1, length(edge$from_cell)) else NA_real_
    expect_error(samc:::.tr_vals(r, f, 4, vectorized = TRUE), "returned 1 with all edges of the call and NA with the edge alone", fixed = TRUE)
    f = function(edge, layers, args) if (length(edge$from_cell) > 1) rep(NA, length(edge$from_cell)) else 1
    expect_error(samc:::.tr_vals(r, f, 4, vectorized = TRUE), "returned NA with all edges of the call and 1 with the edge alone", fixed = TRUE)
    f = function(edge, layers, args) if (length(edge$from_cell) > 1) rep(Inf, length(edge$from_cell)) else -Inf
    expect_error(samc:::.tr_vals(r, f, 4, vectorized = TRUE), "returned Inf with all edges of the call and -Inf with the edge alone", fixed = TRUE)
    f = function(edge, layers, args) if (length(edge$from_cell) > 1) rep(1e308, length(edge$from_cell)) else Inf
    expect_error(samc:::.tr_vals(r, f, 4, vectorized = TRUE), msg, fixed = TRUE)

    # Values that match: NA, Inf, 0, and differences within the tolerance
    ok = list(
        function(edge, layers, args) ifelse(layers[[1]][edge$from_cell] > 6, Inf, 0),
        function(edge, layers, args) ifelse(layers[[1]][edge$from_cell] > 6, NA, layers[[1]][edge$to_cell]),
        function(edge, layers, args) ifelse(layers[[1]][edge$from_cell] > 6, NA, 1L),
        function(edge, layers, args) layers[[1]][edge$from_cell] * (1 + 1e-12 * (length(edge$from_cell) > 1)),
        function(edge, layers, args) pmin(layers[[1]][edge$from_cell], layers[[1]][edge$to_cell]))
    for (f in ok) {
        for (k in c(4, 8)) {
            expect_equal(samc:::.tr_vals(r, f, k, vectorized = TRUE), samc:::.tr_vals(r, f, k), tolerance = 1e-9)
        }
    }

    # Errors raised by the function are passed on unchanged
    f = function(edge, layers, args) if (length(edge$from_cell) > 1) rep(1, length(edge$from_cell)) else stop("single edge failure")
    expect_error(samc:::.tr_vals(r, f, 4, vectorized = TRUE), "^single edge failure$")
    f = function(edge, layers, args) stop("block failure")
    expect_error(samc:::.tr_vals(r, f, 4, vectorized = TRUE), "^block failure$")
})

test_that("each kernel entry is spot-checked in the first block with an edge between two non-NA cells", {
    # The first two rows are NA. With one row per block, the upward edges of the third row end at NA cells, so the
    # upward kernel entries are first checked in the fourth row.
    m = matrix(c(rep(NA, 10), 1:30), nrow = 8, byrow = TRUE)
    r = terra::rast(m, crs = "local")

    # Not elementwise only for the edges to the previous row
    up_only = function(edge, layers, args) {
        v = layers[[1]][edge$from_cell]
        if (all(edge$row_offset == -1L)) v = rev(v)
        v
    }
    # Not elementwise only for the edges to the next row
    down_only = function(edge, layers, args) {
        v = layers[[1]][edge$from_cell]
        if (all(edge$row_offset == 1L)) v = rev(v)
        v
    }
    msg = "With `vectorized = TRUE`, the value of each edge must depend only on that edge"

    for (k in c(4, 8)) {
        for (bc in c(1, 5, 2.5e5)) {
            expect_error(samc:::.tr_vals(r, up_only, k, block_cells = bc, vectorized = TRUE), msg, fixed = TRUE)
            expect_error(samc:::.tr_vals(r, down_only, k, block_cells = bc, vectorized = TRUE), msg, fixed = TRUE)
        }

        # The spot-check calls of the upward entries are all in the fourth row with one row per block
        rec = new_recording()
        samc:::.tr_vals(r, recorder, k, args = list(env = rec), block_cells = 1, vectorized = TRUE)
        singles = Filter(function(e) length(e$from_cell) == 1L, rec$edges)
        up = Filter(function(e) e$row_offset == -1L, singles)
        expect_gt(length(up), 0)
        expect_true(all(vapply(up, function(e) (e$from_cell - 1) %/% 5 + 1 == 4, logical(1))))
        down = Filter(function(e) e$row_offset == 1L, singles)
        expect_true(all(vapply(down, function(e) (e$from_cell - 1) %/% 5 + 1 == 3, logical(1))))
    }

    # With one row per block and a single row of non-NA cells, the side entries are checked, and the upward and
    # downward entries have no edge between two non-NA cells
    m = matrix(NA_real_, 4, 5)
    m[3, ] = 1:5
    rec = new_recording()
    tr = samc:::.tr_vals(terra::rast(m, crs = "local"), recorder, 8, args = list(env = rec), block_cells = 1, vectorized = TRUE)
    singles = Filter(function(e) length(e$from_cell) == 1L, rec$edges)
    expect_setequal(vapply(singles, function(e) e$kernel_index, integer(1)), c(2L, 8L))
    expect_length(singles, 8)
    expect_equal(sum(!is.na(tr)), 8)
})

test_that("a vectorized function does not use the random number generator", {
    r = vec_proj_r()

    # Restore the state of the random number generator after the test
    old_seed = if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv()) else NULL
    on.exit(if (is.null(old_seed)) rm(".Random.seed", envir = globalenv()) else assign(".Random.seed", old_seed, envir = globalenv()))

    set.seed(123)
    before = get(".Random.seed", envir = globalenv())
    samc:::.tr_vals(r, inv_mean_edge, 8, block_cells = 1, vectorized = TRUE)
    samc:::.tr_vals(r, asym_edge, 4, args = asym_args, vectorized = TRUE)
    expect_identical(get(".Random.seed", envir = globalenv()), before)
})

test_that("a vectorized function works with the direct and iter methods and is rejected by conv", {
    res = testlist[[1]]$res
    abs = pmax(testlist[[1]]$abs, 0.00001)
    fid = testlist[[1]]$fid
    init = testlist[[1]]$init
    ref = samc(res, abs, fid, model = .rw_model())

    direct_obj = samc(res, abs, fid, model = .rw_model(fun = inv_mean_edge, vectorized = TRUE))
    expect_equal(direct_obj$p_matrix, ref$p_matrix, tolerance = 1e-12)
    expect_equal(mortality(direct_obj, init = init), mortality(ref, init = init), tolerance = 1e-10)

    sym_obj = samc(res, abs, fid, model = .rw_model(fun = inv_mean_edge, symmetric = TRUE, vectorized = TRUE))
    expect_true(sym_obj@model$symmetric)
    expect_true(sym_obj@model$vectorized)
    expect_equal(sym_obj$p_matrix, ref$p_matrix, tolerance = 1e-12)

    iter_obj = samc(res, abs, fid, model = .rw_model(fun = inv_mean_edge, symmetric = TRUE, vectorized = TRUE), options = list(method = "iter"))
    expect_equal(iter_obj$solver, "iter")
    expect_equal(mortality(iter_obj, init = init), mortality(ref, init = init), tolerance = 1e-6)

    conv_msg = "Convolution currently only supports the '1/mean\\(x\\)' named function"
    expect_error(samc(res, abs, fid, model = .rw_model(fun = inv_mean_edge, vectorized = TRUE), options = list(method = "conv")), conv_msg)
    expect_error(samc(res, abs, fid, model = .rw_model(fun = inv_mean_edge, symmetric = TRUE, vectorized = TRUE),
                      options = list(method = "conv")), conv_msg)
})
