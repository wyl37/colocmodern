## coloc_prior(), the checks behind it, and adjust_prior()

test_that("coloc_prior() holds the defaults", {
    p <- coloc_prior()
    expect_s3_class(p, "coloc_prior")
    expect_equal(c(p$p1, p$p2, p$p12), c(1e-4, 1e-4, 5e-6))
    expect_null(p$weights1)
})

test_that("p1, p2 and p12 must each be a scalar", {
    for (arg in c("p1", "p2", "p12")) {
        a <- list(rep(1e-4, 8))
        names(a) <- arg
        expect_error(do.call(coloc_prior, a),
                     "p1, p2 and p12 must each be a scalar; to vary the prior across SNPs, use weights1/weights2",
                     fixed = TRUE, label = arg)
    }
})

test_that("p1, p2 and p12 must each be a number above 0 and below 1", {
    bad <- list("a", factor("0.01"), NA, NaN, 0, 1, -1e-4, Inf)
    for (arg in c("p1", "p2", "p12"))
        for (v in bad) {
            ## a string or factor is quoted, so "0.01" doesn't read as the number
            shown <- if (is.character(v) || is.factor(v)) paste0('"', v, '"') else v
            msg <- paste0(arg, " must be a number above 0 and below 1; it is ", shown)
            a <- setNames(list(v), arg)
            expect_error(do.call(coloc_prior, a), msg, fixed = TRUE, label = msg)
        }
    ## given as NULL
    for (arg in c("p1", "p2", "p12")) {
        msg <- paste0(arg, " must be a number above 0 and below 1; it is missing")
        expect_error(do.call(coloc_prior, setNames(list(NULL), arg)), msg, fixed = TRUE, label = msg)
    }
    ## large values pass too, with p12 on its lower bound, p1 * p2
    expect_s3_class(coloc_prior(p1 = 0.5, p2 = 0.5, p12 = 0.25), "coloc_prior")
})

test_that("p12 may sit exactly on its bounds", {
    ## 0.2 * 0.2 rounds to 0.04000000000000001, just above a p12 of 0.04
    expect_s3_class(coloc_prior(p1 = 0.2, p2 = 0.2, p12 = 0.04), "coloc_prior")
    expect_s3_class(coloc_prior(p1 = 1e-4, p2 = 1e-4, p12 = 1e-4), "coloc_prior")
    expect_error(coloc_prior(p1 = 0.2, p2 = 0.2, p12 = 0.039),
                 "p12 must be at least p1 * p2 and at most the smaller of p1 and p2; it is 0.039",
                 fixed = TRUE)
    expect_error(coloc_prior(p12 = 2e-4),
                 "p12 must be at least p1 * p2 and at most the smaller of p1 and p2; it is 2e-04",
                 fixed = TRUE)
})

test_that("a refused p12 that was not given is called the default", {
    msg <- function(e) conditionMessage(expect_error(e))
    expect_identical(msg(coloc_prior(p2 = 1e-6)),
                     "p12 must be at least p1 * p2 and at most the smaller of p1 and p2; it is 5e-06 (the default)")
    ## given, even at the default's value
    expect_identical(msg(coloc_prior(p2 = 1e-6, p12 = 5e-6)),
                     "p12 must be at least p1 * p2 and at most the smaller of p1 and p2; it is 5e-06")
})

test_that("a refused prior shows no call", {
    e <- expect_error(coloc_prior(p1 = 0))
    expect_null(conditionCall(e))
})

test_that("prior weights must be finite numbers above 0, and not NA", {
    expect_equal(coloc_prior(weights1 = c(1, 2, 3))$weights1, c(1, 2, 3))
    expect_error(coloc_prior(weights1 = c(1, -1)),
                 "weights1 must be finite numbers above 0 with no missing values; weight 2 is -1", fixed = TRUE)
    expect_error(coloc_prior(weights1 = c(1, 0)),
                 "weights1 must be finite numbers above 0 with no missing values; weight 2 is 0", fixed = TRUE)
    expect_error(coloc_prior(weights2 = c(1, NA)),
                 "weights2 must be finite numbers above 0 with no missing values; weight 2 is NA", fixed = TRUE)
    expect_error(coloc_prior(weights1 = c(1, Inf)),
                 "weights1 must be finite numbers above 0 with no missing values; weight 2 is Inf", fixed = TRUE)
    expect_error(coloc_prior(weights1 = c("a", "b")),
                 "weights1 must be finite numbers above 0 with no missing values; weight 1 is \"a\"", fixed = TRUE)
    expect_error(coloc_prior(weights1 = factor(c("1", "2"))),
                 "weights1 must be finite numbers above 0 with no missing values; weight 1 is \"1\"", fixed = TRUE)
    expect_error(coloc_prior(weights2 = numeric(0)),
                 "weights2 must be finite numbers above 0 with no missing values; it is empty", fixed = TRUE)
})

test_that("weights for both traits warn", {
    ## the two traits' weights should come from independent sources
    expect_warning(coloc_prior(weights1 = c(1, 2), weights2 = c(1, 2)),
                   "Prior weights specified for both traits.\n  The two weight vectors should be derived from independent sources of\n  information, i.e. not computed using the same method.",
                   fixed = TRUE)
    expect_silent(coloc_prior(weights1 = c(1, 2)))
})

test_that("adjust_prior() leaves a prior that has room for no causal variant", {
    expect_silent(p <- adjust_prior(1e-4, 500, "1"))
    expect_identical(p, 1e-4)
})

test_that("adjust_prior() caps a prior at 1/(nsnps + 1) in a large region, with a warning", {
    expect_warning(p <- adjust_prior(1e-4, 20000, "1"),
                   "p1 * nsnps >= 1, setting p1=1/(nsnps + 1)", fixed = TRUE)
    expect_equal(p, 1 / 20001)
    ## a p * nsnps of exactly 1 is capped too
    expect_warning(p <- adjust_prior(0.5, 2, "12"),
                   "p12 * nsnps >= 1, setting p12=1/(nsnps + 1)", fixed = TRUE)
    expect_equal(p, 1 / 3)
})
