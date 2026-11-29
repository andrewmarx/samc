# Copyright (c) 2024 Andrew Marx. All rights reserved.
# Licensed under AGPLv3.0. See LICENSE file in the project root for details.

# Tests for rw_model() and the samc_model class

inv_mean = function(x) 1 / mean(x)


test_that("rw_model() returns a validated samc_model", {
    m = rw_model()
    expect_s3_class(m, "samc_model")
    expect_identical(class(m), c("samc_model", "list"))
    expect_true(methods::is(m, "list"))
    expect_identical(unclass(m), list(name = "RW", fun = "1/mean(x)", kernel = 8, sym = TRUE))
    expect_null(m$dir)

    expect_identical(rw_model(kernel = 4)$kernel, 4)
    expect_identical(rw_model(kernel = 8L)$kernel, 8L)

    mf = rw_model(fun = inv_mean, kernel = 4)
    expect_identical(unclass(mf), list(name = "RW", fun = inv_mean, kernel = 4, sym = FALSE))

    mf = rw_model(fun = inv_mean, kernel = 4, sym = TRUE)
    expect_identical(unclass(mf), list(name = "RW", fun = inv_mean, kernel = 4, sym = TRUE))

    # The signature of a user defined function is not checked
    expect_identical(rw_model(fun = max)$fun, max)

    # rw_model() has no dir argument
    expect_error(rw_model(dir = 8), "unused argument")
})

test_that("rw_model() stores sym as given and defaults it by fun", {
    # Defaults: TRUE for "1/mean(x)", FALSE for user defined functions
    expect_true(rw_model(fun = "1/mean(x)")$sym)
    expect_false(rw_model(fun = inv_mean)$sym)

    # A given sym is never changed, for named and user defined functions alike
    expect_false(rw_model(fun = "1/mean(x)", sym = FALSE)$sym)
    expect_true(rw_model(fun = "1/mean(x)", sym = TRUE)$sym)
    expect_false(rw_model(fun = inv_mean, sym = FALSE)$sym)
    expect_true(rw_model(fun = inv_mean, sym = TRUE)$sym)
})

test_that("rw_model() rejects invalid fun with a message naming the argument", {
    expect_error(rw_model(fun = "x[2]"), "`fun` = \"x\\[2\\]\" is not a named function supported by the RW model")
    expect_error(rw_model(fun = "foo"), "`fun` = \"foo\" is not a named function supported by the RW model")
    expect_error(rw_model(fun = "foo"), "Supported names: \"1/mean\\(x\\)\"")
    expect_error(rw_model(fun = 1), "`fun` must be a function or the name of a supported named function")
    expect_error(rw_model(fun = c("1/mean(x)", "1/mean(x)")), "`fun` must be a function")
    expect_error(rw_model(fun = NA_character_), "`fun` must be a function")
    expect_error(rw_model(fun = NULL), "`fun` must be a function")
})

test_that("rw_model() rejects invalid kernel with a message naming the argument", {
    msg = "`kernel` must be set to either 4 or 8"
    expect_error(rw_model(kernel = 5), msg)
    expect_error(rw_model(kernel = 0), msg)
    expect_error(rw_model(kernel = c(4, 8)), msg)
    expect_error(rw_model(kernel = NA), msg)
    expect_error(rw_model(kernel = NA_real_), msg)
    expect_error(rw_model(kernel = "8"), msg)
    expect_error(rw_model(kernel = numeric(0)), msg)
    expect_error(rw_model(kernel = NULL), msg)
    expect_error(rw_model(kernel = list(8)), msg)
    expect_error(rw_model(kernel = TRUE), msg)

    # Matrix kernels are not supported yet
    expect_error(rw_model(kernel = matrix(8)), msg)
    expect_error(rw_model(kernel = matrix(1, 3, 3)), msg)
    expect_error(rw_model(kernel = array(4, c(1, 1, 1))), msg)

    expect_error(rw_model(fun = inv_mean, kernel = 6), msg)
})

test_that("rw_model() rejects invalid sym with a message naming the argument", {
    msg = "`sym` must be set to either TRUE or FALSE"
    for (fun in list("1/mean(x)", inv_mean)) {
        expect_error(rw_model(fun = fun, sym = NA), msg)
        expect_error(rw_model(fun = fun, sym = "TRUE"), msg)
        expect_error(rw_model(fun = fun, sym = c(TRUE, FALSE)), msg)
        expect_error(rw_model(fun = fun, sym = 1), msg)
        expect_error(rw_model(fun = fun, sym = NULL), msg)
    }
})

test_that("errors from rw_model() do not show the internal call", {
    exprs = list(quote(rw_model(kernel = 5)), quote(rw_model(fun = 1)), quote(rw_model(fun = "foo")), quote(rw_model(sym = NA)))
    for (expr in exprs) {
        err = tryCatch(eval(expr), error = function(e) e)
        expect_s3_class(err, "error")
        expect_null(conditionCall(err))
    }
})

test_that("a modified samc_model is revalidated", {
    m = rw_model()

    # A valid object is returned unchanged
    expect_identical(samc:::.validate_rw_model(m), m)

    # Fields are returned in a fixed order
    expect_identical(samc:::.validate_rw_model(list(sym = TRUE, kernel = 8, fun = "1/mean(x)", name = "RW")), m)

    bad = m
    bad$kernel = 5
    expect_error(samc:::.validate_rw_model(bad), "`kernel` must be set to either 4 or 8")

    bad = m
    bad$sym = NA
    expect_error(samc:::.validate_rw_model(bad), "`sym` must be set to either TRUE or FALSE")

    bad = m
    bad$fun = "x[2]"
    expect_error(samc:::.validate_rw_model(bad), "is not a named function supported by the RW model")

    bad = m
    bad$name = "CRW"
    expect_error(samc:::.validate_rw_model(bad), "`name` must be \"RW\" for a random walk model")

    bad = m
    bad$sym = NULL
    expect_error(samc:::.validate_rw_model(bad), "Missing argument in model: sym")

    bad = m
    bad$kernel = NULL
    bad$fun = NULL
    expect_error(samc:::.validate_rw_model(bad), "Missing argument in model: fun, kernel")

    bad = m
    bad$dir = 8
    bad$args = list()
    expect_error(samc:::.validate_rw_model(bad), "Unknown argument in model: dir, args")

    # Missing arguments are reported before invalid values, unknown arguments after
    expect_error(samc:::.validate_rw_model(list(name = "RW", fun = 1, kernel = 8)), "Missing argument in model: sym")
    expect_error(samc:::.validate_rw_model(list(name = "RW", fun = 1, kernel = 8, sym = TRUE, dir = 8)), "`fun` must be a function")
})
