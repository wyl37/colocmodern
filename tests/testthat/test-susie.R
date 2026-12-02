## finemap() with engine = "susie", run_susie() and as_coloc_finemap() for a
## SuSiE fit

skip_if_not_installed("susieR")

d3 <- coloc_test_data$D3
D3 <- as_coloc_dataset(d3)
z3 <- d3$beta / sqrt(d3$varbeta)

## susieR's own fit of D3, as run_susie() makes it
fit3 <- susieR::susie_rss(z = setNames(z3, d3$snp), R = d3$LD[d3$snp, d3$snp], n = d3$N,
                          max_iter = 100)
## its log Bayes factors at its credible sets, without row names
lbf_at_cs <- function(fit) {
    bf <- fit$lbf_variable[fit$sets$cs_index, , drop = FALSE]
    rownames(bf) <- NULL
    bf
}
## a dataset of D3's snps with these z-scores in place of beta and varbeta
with_z <- function(z) {
    as_coloc_dataset(list(snp = d3$snp, position = d3$position, z = z, LD = d3$LD,
                          N = d3$N, type = "quant"))
}
## the message finemap() stops with for a setting SuSiE doesn't take
not_susie <- function(given) {
    paste0('finemap() with engine "susie" takes max_iter, rerun and ',
           "the settings of susieR::susie_rss() that don't come from the dataset; it was given ",
           given)
}

test_that("finemap() puts SuSiE's log Bayes factors at each credible set in a coloc_finemap", {
    f <- finemap(D3, engine = "susie")
    expect_s3_class(f, "coloc_finemap")
    expect_identical(f$bf, lbf_at_cs(fit3))
    expect_identical(f$idx, c(1L, 2L))
    expect_identical(f$engine, "susie")
    expect_identical(f$snps, data.frame(snp = d3$snp, position = d3$position, z = z3,
                                        stringsAsFactors = FALSE))
})

test_that("with z in the dataset, SuSiE reads z, and snps holds it", {
    f <- finemap(with_z(z3), engine = "susie")
    expect_identical(f$bf, lbf_at_cs(fit3))
    expect_identical(f$snps$z, z3)
})

test_that("LD is put in the dataset's snp order", {
    o <- rev(seq_along(d3$snp))
    d <- d3
    for (el in c("snp", "position", "beta", "varbeta", "MAF"))
        d[[el]] <- d3[[el]][o]
    f <- finemap(as_coloc_dataset(d), engine = "susie")
    expect_identical(colnames(f$bf), d3$snp[o])
    ## the snps are reversed, so SuSiE adds them up in another order and the
    ## log Bayes factors differ from fit3 by rounding, about 1e-7; with LD left
    ## in its own order they would differ by hundreds
    expect_equal(f$bf[, d3$snp, drop = FALSE], lbf_at_cs(fit3), tolerance = 1e-6)
    expect_identical(f$idx, c(1L, 2L))
})

test_that("with no credible set, bf has no rows and idx is empty", {
    expect_warning(d <- with_z(rep(0.1, length(d3$snp))), "the smallest p-value is")
    f <- finemap(d, engine = "susie")
    expect_identical(dim(f$bf), c(0L, length(d3$snp)))
    expect_identical(f$idx, integer(0))
    expect_identical(capture.output(print(f)),
                     c("coloc finemap: susie, 0 signals, 500 snps", "  no signals"))
})

test_that("a fit with a null column keeps it last in bf, and not in snps", {
    ## susieR warns for any null_weight above 0, as it adds a null column of
    ## zeros to the LD and cov2cor() of that column warns
    expect_warning(f <- finemap(D3, engine = "susie", null_weight = 0.1),
                   "diag\\(V\\) had non-positive or NA entries")
    expect_identical(colnames(f$bf), c(d3$snp, "null"))
    expect_identical(f$snps$snp, d3$snp)
    expect_length(f$args$prior_weights, length(d3$snp) + 1L)
    expect_identical(names(f$args$prior_weights), c(d3$snp, "null"))
})

test_that("args holds max_iter and rerun, the settings given, and prior_weights", {
    f <- finemap(D3, engine = "susie")
    expect_identical(names(f$args), c("max_iter", "rerun", "prior_weights"))
    expect_identical(f$args$max_iter, 100)
    expect_true(f$args$rerun)
    expect_identical(f$args$prior_weights, setNames(fit3$pi, d3$snp))
    f <- finemap(D3, engine = "susie", L = 3, coverage = 0.9)
    expect_identical(f$args[c("L", "coverage")], list(L = 3, coverage = 0.9))
    expect_identical(f$bf,
                     lbf_at_cs(susieR::susie_rss(z = setNames(z3, d3$snp), R = d3$LD, n = d3$N,
                                                 max_iter = 100, L = 3, coverage = 0.9)))
})

test_that("finemap() refuses a setting SuSiE doesn't take, or one SuSiE is given from the dataset", {
    for (s in c("effect_priors", "coverge", "n", "R", "z")) {
        e <- expect_error(do.call(finemap, c(list(D3, engine = "susie"), setNames(list(1), s))))
        expect_identical(conditionMessage(e), not_susie(s))
        expect_null(conditionCall(e))
    }
    e <- expect_error(finemap(D3, "susie", 3))
    expect_identical(conditionMessage(e),
                     paste0('finemap() with engine "susie" takes max_iter, rerun and ',
                            "the settings of susieR::susie_rss() that don't come from the dataset, ",
                            "by name; it was given a setting with no name"))
})

test_that("finemap() passes on standardize, X_colmeans and y_mean, which don't change bf", {
    f <- finemap(D3, engine = "susie", standardize = FALSE, X_colmeans = rep(1, length(z3)),
                 y_mean = 5)
    expect_identical(f$bf, lbf_at_cs(fit3))
    expect_identical(f$args$standardize, FALSE)
})

test_that("finemap() checks the dataset for SuSiE", {
    no_ld <- D3
    no_ld$LD <- NULL
    e <- expect_error(finemap(no_ld, engine = "susie"))
    expect_identical(conditionMessage(e), "LD is missing; SuSiE needs LD, the correlation matrix of the snps")
    no_n <- D3
    no_n$N <- NULL
    e <- expect_error(finemap(no_n, engine = "susie"))
    expect_identical(conditionMessage(e), "N is missing; SuSiE needs N, the sample size")
})

test_that("finemap() refuses a max_iter or rerun SuSiE can't use", {
    for (bad in list(0, -5, 2.5, NA, Inf, "a", c(10, 20))) {
        e <- expect_error(finemap(D3, engine = "susie", max_iter = bad))
        expect_identical(conditionMessage(e), "max_iter must be a whole number above 0")
        expect_null(conditionCall(e))
    }
    for (bad in list(NA, "yes", 1, c(TRUE, FALSE))) {
        e <- expect_error(finemap(D3, engine = "susie", rerun = bad))
        expect_identical(conditionMessage(e), "rerun must be TRUE or FALSE")
    }
})

test_that("SuSiE runs once more when it doesn't converge, and stops if that fails or when told not to", {
    expect_warning(
        expect_message(f <- finemap(D3, engine = "susie", max_iter = 2),
                       "^susie_rss\\(\\) did not converge in 2 iterations; running it again with up to 200\n$"),
        "IBSS algorithm did not converge in 2 iterations")
    expect_identical(f$bf, lbf_at_cs(fit3))
    expect_warning(
        e <- expect_error(finemap(D3, engine = "susie", max_iter = 2, rerun = FALSE)),
        "IBSS algorithm did not converge in 2 iterations")
    expect_identical(conditionMessage(e),
                     paste0("susie_rss() did not converge in 2 iterations; give a larger max_iter or ",
                            "rerun = TRUE, and please check the allele alignment between z and LD"))
    expect_null(conditionCall(e))
    ## with tol = -1 SuSiE never converges, so the second run fails too
    ## susieR warns once for each run
    warned <- character(0)
    withCallingHandlers(
        expect_message(e <- expect_error(finemap(D3, engine = "susie", max_iter = 1, tol = -1)),
                       "^susie_rss\\(\\) did not converge in 1 iteration; running it again with up to 100\n$"),
        warning = function(w) {
            warned <<- c(warned, conditionMessage(w))
            invokeRestart("muffleWarning")
        })
    expect_length(grep("IBSS algorithm did not converge", warned), 2L)
    expect_identical(conditionMessage(e),
                     "susie_rss() did not converge in 100 iterations; please check the allele alignment between z and LD")
    expect_null(conditionCall(e))
    ## a run that converges says nothing
    expect_silent(finemap(D3, engine = "susie"))
})

test_that("the messages give a large count of iterations in full", {
    ## a susie_rss() that never converges, so no fit runs 100000 iterations
    local_mocked_bindings(susie_rss = function(...) list(converged = FALSE), .package = "susieR")
    expect_message(e <- expect_error(finemap(D3, engine = "susie", max_iter = 1000)),
                   "^susie_rss\\(\\) did not converge in 1000 iterations; running it again with up to 100000\n$")
    expect_identical(conditionMessage(e),
                     "susie_rss() did not converge in 100000 iterations; please check the allele alignment between z and LD")
    e <- expect_error(finemap(D3, engine = "susie", max_iter = 100000, rerun = FALSE))
    expect_identical(conditionMessage(e),
                     paste0("susie_rss() did not converge in 100000 iterations; give a larger max_iter or ",
                            "rerun = TRUE, and please check the allele alignment between z and LD"))
})

test_that("without susieR, engine susie stops with how to install it, after x is checked", {
    local_mocked_bindings(.has_susieR = function() FALSE)
    e <- expect_error(finemap(D3, engine = "susie"))
    expect_identical(conditionMessage(e),
                     "engine 'susie' needs the susieR package; install it with install.packages('susieR')")
    expect_null(conditionCall(e))
    e <- expect_error(finemap(d3, engine = "susie"))
    expect_identical(conditionMessage(e),
                     "x is a list, not a coloc_dataset; make one with coloc_dataset() or as_coloc_dataset()")
    expect_s3_class(finemap(D3), "coloc_finemap")
})

test_that("as_coloc_finemap() takes a SuSiE fit, as finemap() does", {
    f <- as_coloc_finemap(fit3)
    expect_identical(f$bf, finemap(D3, engine = "susie")$bf)
    expect_identical(f$idx, c(1L, 2L))
    expect_identical(f$snps, data.frame(snp = d3$snp, stringsAsFactors = FALSE))
    expect_identical(f$engine, "susie")
    expect_identical(f$args, list(prior_weights = setNames(fit3$pi, d3$snp)))
})

test_that("as_coloc_finemap() refuses a SuSiE fit without snp ids, and any other argument", {
    fit <- susieR::susie_rss(z = z3, R = unname(d3$LD), n = d3$N)
    e <- expect_error(as_coloc_finemap(fit))
    expect_identical(conditionMessage(e),
                     paste0("the SuSiE fit has no snp ids; give susie_rss() an LD matrix with snp ids ",
                            "as dimnames, or give rows of lbf_variable to as_coloc_finemap() with snps and idx"))
    expect_null(conditionCall(e))
    e <- expect_error(as_coloc_finemap(fit3, idx = 1:2))
    expect_identical(conditionMessage(e), "unused argument: idx")
})
