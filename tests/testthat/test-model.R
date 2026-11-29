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

    mf = rw_model(kernel = 4, sym = FALSE)
    expect_identical(unclass(mf), list(name = "RW", fun = "1/mean(x)", kernel = 4, sym = FALSE))

    # rw_model() has no dir argument
    expect_error(rw_model(dir = 8), "unused argument")
})

test_that("rw_model() stores sym as given and defaults it by fun", {
    # Default: TRUE for "1/mean(x)"
    expect_true(rw_model(fun = "1/mean(x)")$sym)

    # A given sym is never changed
    expect_false(rw_model(fun = "1/mean(x)", sym = FALSE)$sym)
    expect_true(rw_model(fun = "1/mean(x)", sym = TRUE)$sym)

    # A list keeps sym as given for user defined functions
    expect_false(samc:::.as_samc_model(list(fun = inv_mean, dir = 4, sym = FALSE))$sym)
    expect_true(samc:::.as_samc_model(list(fun = inv_mean, dir = 4, sym = TRUE))$sym)
})

test_that("rw_model() does not accept user defined functions yet", {
    msg = "User defined functions in `rw_model\\(\\)` are not available"
    expect_error(rw_model(fun = inv_mean), msg)
    expect_error(rw_model(fun = inv_mean, kernel = 4, sym = TRUE), msg)
    expect_error(rw_model(fun = max), msg)

    err = tryCatch(rw_model(fun = inv_mean), error = function(e) e)
    expect_null(conditionCall(err))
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

})

test_that("rw_model() rejects invalid sym with a message naming the argument", {
    msg = "`sym` must be set to either TRUE or FALSE"
    for (fun in list("1/mean(x)")) {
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


test_that("RW lists are converted to the same samc_model as rw_model()", {
    m = rw_model()
    expect_identical(samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 8, sym = TRUE)), m)
    expect_identical(samc:::.as_samc_model(list(name = "RW", sym = TRUE, dir = 8, fun = "1/mean(x)")), m)
    expect_identical(samc:::.as_samc_model(m), m)

    # dir becomes kernel
    m4 = samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 4, sym = TRUE))
    expect_identical(m4, rw_model(kernel = 4))
    expect_identical(m4$kernel, 4)
    expect_null(m4$dir)

    # sym is kept as given, for named and user defined functions alike
    expect_identical(samc:::.as_samc_model(list(fun = "1/mean(x)", dir = 8, sym = FALSE)),
                     rw_model(fun = "1/mean(x)", kernel = 8, sym = FALSE))
    m_user = samc:::.as_samc_model(list(fun = inv_mean, dir = 4, sym = TRUE))
    expect_identical(unclass(m_user)[c("name", "kernel", "sym")], list(name = "RW", kernel = 4, sym = TRUE))

    # The user function of a list is stored in a wrapper that keeps the original
    expect_identical(attr(samc:::.as_samc_model(list(fun = inv_mean, dir = 8, sym = FALSE))$fun, "samc_legacy_fun"), inv_mean)
})

test_that(".validate_model() returns a samc_model for RW and a list for CRW and SSF", {
    expect_identical(samc:::.validate_model(list(fun = "1/mean(x)", dir = 8, sym = TRUE), "direct"), rw_model())
    expect_identical(samc:::.validate_model(list(name = "RW", fun = "1/mean(x)", dir = 4, sym = TRUE), "iter"), rw_model(kernel = 4))
    expect_identical(samc:::.validate_model(rw_model(), "conv"), rw_model())

    crw = list(name = "CRW", fun = "1/mean(x)", dir = 8, sym = TRUE, dist = "vonMises", kappa = 1)
    expect_identical(samc:::.validate_model(crw, "direct"), crw)

    ssf = list(name = "SSF", fun = "x[2]", dir = 4, sym = FALSE, ssc = 1)
    expect_identical(samc:::.validate_model(ssf, "direct"), ssf)

    expect_identical(samc:::.model_dir(rw_model(kernel = 4)), 4)
    expect_identical(samc:::.model_dir(crw), 8)
    expect_identical(samc:::.model_dir(ssf), 4)
})

test_that("RW lists keep the list argument names in their messages", {
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 8, sym = TRUE, args = list())),
                 "Unknown argument in model: args$")
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 8, sym = TRUE, kernel = 8)),
                 "Unknown argument in model: kernel$")
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", kernel = 8, sym = TRUE)),
                 "Missing argument in model: dir$")
    expect_error(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 5, sym = TRUE)),
                 "`dir` must be set to either 4 or 8")
})

test_that("a modified samc_model is revalidated by samc()", {
    m = rw_model()
    m$kernel = 4
    expect_identical(samc(model_res, model_abs, model = m)@model, rw_model(kernel = 4))

    m = rw_model()
    m$kernel = 5
    expect_error(samc(model_res, model_abs, model = m), "`kernel` must be set to either 4 or 8")

    m = rw_model()
    m$sym = NA
    expect_error(samc(model_res, model_abs, model = m), "`sym` must be set to either TRUE or FALSE")

    m = rw_model()
    m$fun = "x[2]"
    expect_error(samc(model_res, model_abs, model = m), "is not a named function supported by the RW model")

    m = rw_model()
    m$name = "CRW"
    expect_error(samc(model_res, model_abs, model = m), "`name` must be \"RW\" for a random walk model")

    m = rw_model()
    m$kernel = NULL
    expect_error(samc(model_res, model_abs, model = m), "Missing argument in model: kernel$")

    m = rw_model()
    m$dir = 8
    expect_error(samc(model_res, model_abs, model = m), "Unknown argument in model: dir$")

    m = rw_model()
    m[["kernel"]] = NULL
    m = c(m, kernel = 8, kernel = 4)
    class(m) = c("samc_model", "list")
    expect_error(samc(model_res, model_abs, model = m), "Duplicate argument in model: kernel$")
})

test_that("a named fun gives identical samc objects from a list and from rw_model()", {
    for (k in c(4, 8)) {
        a = samc(model_res, model_abs, model = rw_model("1/mean(x)", k))
        b = samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = k, sym = TRUE))
        expect_identical(a@model, rw_model("1/mean(x)", k))
        expect_identical(samc:::.model_dir(a@model), k)
        expect_null(a@model$dir)
        expect_same_samc(a, b)
    }

    # sym given as FALSE on both paths
    a = samc(model_res, model_abs, model = rw_model("1/mean(x)", 8, sym = FALSE))
    b = samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 8, sym = FALSE))
    expect_false(a@model$sym)
    expect_same_samc(a, b)

    # Raster inputs and the fidelity argument
    res_r = terra::rast(model_res, crs = "local")
    abs_r = terra::rast(model_abs, crs = "local")
    fid_r = abs_r
    fid_r[is.finite(fid_r)] = 0.1
    a = samc(res_r, abs_r, fid_r, model = rw_model())
    b = samc(res_r, abs_r, fid_r, model = list(fun = "1/mean(x)", dir = 8, sym = TRUE))
    expect_identical(a@model, rw_model())
    expect_same_samc(a, b)
})

test_that("a user defined fun gives identical samc objects from a list and from rw_model()", {
    a = samc(model_res, model_abs, model = rw_model(kernel = 4))
    b = samc(model_res, model_abs, model = list(fun = inv_mean, dir = 4, sym = FALSE))
    expect_identical(attr(b@model$fun, "samc_legacy_fun"), inv_mean)
    expect_equal(b$p_matrix, a$p_matrix, tolerance = 1e-12)

    res_r = terra::rast(model_res, crs = "local")
    abs_r = terra::rast(model_abs, crs = "local")
    a = samc(res_r, abs_r, model = rw_model(kernel = 8, sym = TRUE))
    b = samc(res_r, abs_r, model = list(name = "RW", fun = inv_mean, dir = 8, sym = TRUE))
    expect_identical(attr(b@model$fun, "samc_legacy_fun"), inv_mean)
    expect_equal(b$p_matrix, a$p_matrix, tolerance = 1e-12)
})

test_that("a user defined 1/mean in a list gives the same P matrix as the named function", {
    for (k in c(4, 8)) {
        named = samc(model_res, model_abs, model = rw_model(kernel = k))
        listed = samc(model_res, model_abs, model = list(fun = inv_mean, dir = k, sym = TRUE))

        expect_equal(listed$p_matrix, named$p_matrix, tolerance = 1e-12)
    }

    # Asymmetric function, compared with the per-pair formula
    g = function(x) 1 / (mean(x) + x[1])
    a = samc(model_res, model_abs, model = list(fun = g, dir = 4, sym = FALSE))
    data = terra::rast(model_res, crs = "local")
    wrapped = samc:::.tr_vals(data, a@model$fun, 4)
    expect_equal(wrapped, samc:::.tr_vals(data, g, 4), tolerance = 1e-12)
})

test_that("rw_model() works with the direct, iter, and conv methods", {
    # The conv method does not support NA cells, so these use the helper fixture without NA cells
    res = testlist[[1]]$res
    abs = pmax(testlist[[1]]$abs, 0.00001)
    fid = testlist[[1]]$fid
    init = testlist[[1]]$init
    ref = samc(res, abs, fid, model = list(fun = "1/mean(x)", dir = 8, sym = TRUE))

    direct_obj = samc(res, abs, fid, model = rw_model())
    expect_same_samc(direct_obj, ref)

    iter_obj = samc(res, abs, fid, model = rw_model(), options = list(method = "iter"))
    expect_equal(iter_obj$solver, "iter")
    expect_equal(mortality(iter_obj, init = init), mortality(ref, init = init), tolerance = 1e-6)

    conv_obj = samc(res, abs, fid, model = rw_model(), options = list(method = "conv", threads = 1))
    conv_list = samc(res, abs, fid, model = list(fun = "1/mean(x)", dir = 8, sym = TRUE), options = list(method = "conv", threads = 1))
    expect_identical(conv_obj@model, rw_model())
    expect_identical(conv_obj@model, conv_list@model)
    expect_equal(mortality(conv_obj, init = init, time = time), mortality(conv_list, init = init, time = time), tolerance = 1e-12)
    expect_equal(mortality(conv_obj, init = init, time = time), mortality(ref, init = init, time = time), tolerance = 1e-6)
    expect_equal(mortality(conv_obj, init = init), mortality(ref, init = init), tolerance = 1e-6)

    conv4 = samc(res, abs, fid, model = rw_model(kernel = 4), options = list(method = "conv", threads = 1))
    ref4 = samc(res, abs, fid, model = list(fun = "1/mean(x)", dir = 4, sym = TRUE))
    expect_equal(mortality(conv4, init = init), mortality(ref4, init = init), tolerance = 1e-6)

    # A sym given as FALSE is kept for conv, on both paths
    conv_asym = samc(res, abs, fid, model = list(fun = "1/mean(x)", dir = 8, sym = FALSE), options = list(method = "conv", threads = 1))
    expect_identical(conv_asym@model, rw_model(sym = FALSE))
    conv_asym_obj = samc(res, abs, fid, model = rw_model(sym = FALSE), options = list(method = "conv", threads = 1))
    expect_equal(mortality(conv_asym_obj, init = init), mortality(conv_asym, init = init), tolerance = 1e-12)

    conv_msg = "Convolution currently only supports the '1/mean\\(x\\)' named function"
    expect_error(samc(res, abs, fid, model = list(fun = inv_mean, dir = 8, sym = TRUE), options = list(method = "conv")), conv_msg)
})

test_that("CRW and SSF lists are stored as lists", {
    res_r = terra::rast(testlist[[1]]$res, crs = "local")
    abs_r = terra::rast(testlist[[1]]$abs, crs = "local")

    ssf = list(name = "SSF", fun = "x[2]", dir = 4, sym = FALSE, ssc = 1)
    obj = samc(res_r, abs_r, model = ssf)
    expect_identical(obj@model, ssf)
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
    expect_identical(samc(model_res, model_abs, model = list(fun = "1/mean(x)", dir = 4, sym = TRUE))@model$fun, "1/mean(x)")
})

test_that("wrapped list functions give the same transition values as the per-pair formula", {
    data = terra::rast(model_res, crs = "local")
    g = function(x) 1 / (mean(x) + x[1])

    for (k in c(4, 8)) {
        expect_equal(samc:::.tr_vals(data, samc:::.legacy_fun(g), k), samc:::.tr_vals(data, g, k), tolerance = 1e-12)
    }

    expect_equal(samc:::.tr_vals(data, samc:::.legacy_fun(inv_mean), 8), samc:::.tr_vals(data, "1/mean(x)", 8), tolerance = 1e-12)
})

test_that("CRW and SSF lists accept function(x) and wrap it", {
    res_r = terra::rast(testlist[[1]]$res, crs = "local")
    abs_r = terra::rast(testlist[[1]]$abs, crs = "local")
    f = function(x) x[2]

    a = suppressWarnings(samc(res_r, abs_r, model = list(name = "SSF", fun = f, dir = 4, sym = FALSE, ssc = 1)))
    b = suppressWarnings(samc(res_r, abs_r, model = list(name = "SSF", fun = "x[2]", dir = 4, sym = FALSE, ssc = 1)))
    expect_identical(attr(a@model$fun, "samc_legacy_fun"), f)
    expect_equal(a$p_matrix, b$p_matrix, tolerance = 1e-12)

    crw = list(name = "CRW", fun = inv_mean, dir = 8, sym = TRUE, dist = "vonMises", kappa = 2)
    a = suppressWarnings(samc(res_r, abs_r, model = crw))
    crw$fun = "1/mean(x)"
    b = suppressWarnings(samc(res_r, abs_r, model = crw))
    expect_identical(attr(a@model$fun, "samc_legacy_fun"), inv_mean)
    expect_equal(a$p_matrix, b$p_matrix, tolerance = 1e-12)
})
