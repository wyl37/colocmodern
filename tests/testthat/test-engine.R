## logsum(), logdiff(), and combine_bf(), which turns the log Bayes factors
## of two traits into the posteriors of H0 to H4.

## The posteriors by enumeration on the probability scale: every snp for
## trait 1 paired with every snp for trait 2. p1 and p2 hold each snp's prior
## for one trait, and p12 its prior for both.
enumerate_pp <- function(l1, l2, p1, p2, p12) {
    b1 <- exp(l1)
    b2 <- exp(l2)
    pairs <- outer(p1 * b1, p2 * b2)    # snp i for trait 1, snp j for trait 2
    h <- c(1, sum(p1 * b1), sum(p2 * b2), sum(pairs) - sum(diag(pairs)), sum(p12 * b1 * b2))
    setNames(h / sum(h), paste0("PP.H", 0:4, ".abf"))
}

l1 <- c(0.5, 4, -1, 2)
l2 <- c(1, 3, 0, -2)
n <- length(l1)
p1 <- 0.01
p2 <- 0.02
p12 <- 0.001
w1 <- c(1, 2, 3, 4)
w2 <- c(4, 1, 1, 2)

test_that("logsum() adds on the probability scale", {
    expect_equal(logsum(log(c(2, 3))), log(5))
})

test_that("logsum() takes logs too large to exponentiate", {
    expect_equal(logsum(c(1000, 1000)), 1000 + log(2))
})

test_that("logdiff() subtracts on the probability scale", {
    expect_equal(logdiff(log(5), log(2)), log(3))
})

test_that("logdiff() takes logs too large to exponentiate", {
    expect_equal(logdiff(1000 + log(5), 1000 + log(2)), 1000 + log(3))
})

test_that("logdiff() gives -Inf when the difference is not above 0", {
    expect_identical(logdiff(1, 1), -Inf)
    expect_identical(logdiff(1, 2), -Inf)
})

test_that("combine_bf() gives the posteriors of H0 to H4", {
    expect_equal(combine_bf(l1, l2, p1, p2, p12, quiet = TRUE),
                 enumerate_pp(l1, l2, rep(p1, n), rep(p2, n), rep(p12, n)))
})

test_that("combine_bf() takes log Bayes factors too large to exponentiate", {
    ## one snp with a huge log Bayes factor for both traits: H4
    pp <- combine_bf(c(800, 0, 0), c(800, 0, 0), p1, p2, p12, quiet = TRUE)
    expect_equal(pp, c(PP.H0.abf = 0, PP.H1.abf = 0, PP.H2.abf = 0, PP.H3.abf = 0, PP.H4.abf = 1))
})

test_that("combine_bf() with equal weights gives the posteriors without weights", {
    expect_equal(combine_bf(l1, l2, p1, p2, p12, rep(1, n), rep(1, n), quiet = TRUE),
                 combine_bf(l1, l2, p1, p2, p12, quiet = TRUE))
})

test_that("combine_bf() gives each snp its share of the prior", {
    ## the weights average 1 over the snps, and p12 keeps its ratio to p1 * p2
    q1 <- n * p1 * w1 / sum(w1)
    q2 <- n * p2 * w2 / sum(w2)
    expect_equal(combine_bf(l1, l2, p1, p2, p12, w1, w2, quiet = TRUE),
                 enumerate_pp(l1, l2, q1, q2, q1 * q2 * p12 / (p1 * p2)))
})

test_that("combine_bf() takes weights for one trait only", {
    q1 <- n * p1 * w1 / sum(w1)
    q2 <- rep(p2, n)
    expect_equal(combine_bf(l1, l2, p1, p2, p12, w1, NULL, quiet = TRUE),
                 enumerate_pp(l1, l2, q1, q2, q1 * q2 * p12 / (p1 * p2)))
})

test_that("combine_bf() reads the weights up to a constant", {
    expect_equal(combine_bf(l1, l2, p1, p2, p12, 10 * w1, w2 / 7, quiet = TRUE),
                 combine_bf(l1, l2, p1, p2, p12, w1, w2, quiet = TRUE))
})

test_that("combine_bf() stops when the lengths differ", {
    expect_error(combine_bf(l1, l2[-1], p1, p2, p12, quiet = TRUE),
                 "length(l2) == Q is not TRUE", fixed = TRUE)
    expect_error(combine_bf(l1, l2, p1, p2, p12, weights1 = 1, quiet = TRUE),
                 "length(weights1) == Q", fixed = TRUE)
    expect_error(combine_bf(l1, l2, p1, p2, p12, weights2 = 1, quiet = TRUE),
                 "length(weights2) == Q", fixed = TRUE)
})

test_that("combine_bf() prints the posteriors unless quiet", {
    expect_output(combine_bf(l1, l2, p1, p2, p12), "PP abf for shared variant")
    expect_silent(combine_bf(l1, l2, p1, p2, p12, quiet = TRUE))
    expect_output(combine_bf(l1, l2, p1, p2, p12, w1, w2), "PP abf for shared variant")
    expect_silent(combine_bf(l1, l2, p1, p2, p12, w1, w2, quiet = TRUE))
})

## .coloc_engine(), which compares each signal of trait 1 with each signal of
## trait 2 and returns a list of summary, results and prior.

## A matrix of log Bayes factors with one row per signal, named by snp
lbf <- function(rows, snps) {
    matrix(as.numeric(unlist(rows)), nrow = length(rows), ncol = length(snps), byrow = TRUE,
           dimnames = list(NULL, snps))
}
engine <- function(bf1, bf2, prior = coloc_prior(), overlap.min = 0.5, trim_by_posterior = TRUE) {
    .coloc_engine(bf1, bf2, prior, overlap.min, trim_by_posterior)
}
## each snp's posterior of being the shared causal snp under H4, on the
## probability scale
enumerate_col <- function(l1, l2, w1 = 1, w2 = 1) {
    b <- w1 * exp(l1) * w2 * exp(l2)
    b / sum(b)
}
snps4 <- paste0("s", 1:4)
## the five posteriors of a summary, as a named vector
pp_of <- function(s) unlist(as.list(s)[paste0("PP.H", 0:4)])

test_that("the engine stops for an input of the wrong class, a trait with no signal, or no colnames", {
    bf <- lbf(list(l1), snps4)
    expect_error(engine(bf[1, ], bf), "is.matrix(bf1) is not TRUE", fixed = TRUE)
    expect_error(engine(bf, as.data.frame(bf)), "is.matrix(bf2) is not TRUE", fixed = TRUE)
    expect_error(engine(bf[0, , drop = FALSE], bf), "trait 1 has no signal", fixed = TRUE)
    expect_error(engine(bf, bf[0, , drop = FALSE]), "trait 2 has no signal", fixed = TRUE)
    expect_error(engine(unname(bf), bf), "!is.null(colnames(bf1)) is not TRUE", fixed = TRUE)
    expect_error(engine(bf, unname(bf)), "!is.null(colnames(bf2)) is not TRUE", fixed = TRUE)
    expect_error(engine(bf, bf, prior = unclass(coloc_prior())),
                 'inherits(prior, "coloc_prior") is not TRUE', fixed = TRUE)
    expect_error(engine(bf, bf, overlap.min = "0.5"), "is.numeric(overlap.min) is not TRUE", fixed = TRUE)
    expect_error(engine(bf, bf, trim_by_posterior = "yes"),
                 "is.logical(trim_by_posterior) is not TRUE", fixed = TRUE)
})

test_that("the engine stops when the two traits share no snp", {
    msg <- "the two traits share no snp; their datasets may come from different regions, or use different snp ids"
    bf1 <- lbf(list(l1), snps4)
    bf2 <- lbf(list(l2), paste0("t", 1:4))
    expect_error(engine(bf1, bf2), msg, fixed = TRUE)
    expect_error(engine(bf1, bf2, trim_by_posterior = FALSE), msg, fixed = TRUE)
    ## a null column in both traits is not a shared snp
    expect_error(engine(cbind(bf1, null = 0), cbind(bf2, null = 0)), msg, fixed = TRUE)
})

test_that("one pair gives the posteriors and each snp's posterior for H4", {
    prior <- coloc_prior(p1, p2, p12)
    expect_no_warning(r <- engine(lbf(list(l1), snps4), lbf(list(l2), snps4), prior))
    s <- r$summary
    expect_identical(s$status, "ok")
    expect_identical(s$nsnps, 4L)
    expect_identical(c(s$hit1, s$hit2), c("s2", "s2"))
    expect_equal(pp_of(s),
                 enumerate_pp(l1, l2, rep(p1, n), rep(p2, n), rep(p12, n)),
                 ignore_attr = "names")
    expect_identical(c(s$idx1, s$idx2), c(1L, 1L))
    expect_identical(r$results$snp, snps4)
    expect_equal(r$results$SNP.PP.H4.row1, enumerate_col(l1, l2))
    expect_identical(r$prior, prior)
})

test_that("weights change each snp's posterior for H4 as they change PP.H4", {
    ## s4 to s8, with 100 times the weight on s7 in both traits
    snps <- paste0("s", 4:8)
    a1 <- c(0, 6, 0, 3, 0)
    a2 <- c(0, 4, 0, 3, 0)
    w <- c(1, 1, 1, 100, 1)
    bf1 <- lbf(list(a1), snps)
    bf2 <- lbf(list(a2), snps)
    r0 <- engine(bf1, bf2)
    expect_equal(round(r0$summary$PP.H4, 4), 0.0965)
    expect_warning(prior <- coloc_prior(weights1 = w, weights2 = w), "both traits")
    r <- engine(bf1, bf2, prior)
    q <- 5 * 1e-4 * w / sum(w)
    expect_equal(pp_of(r$summary),
                 enumerate_pp(a1, a2, q, q, q * q * 5e-6 / 1e-8),
                 ignore_attr = "names")
    expect_equal(round(r$summary$PP.H4, 4), 0.0439)
    expect_equal(r$results$SNP.PP.H4.row1, enumerate_col(a1, a2, w, w))
    expect_equal(round(r$results$SNP.PP.H4.row1[c(2, 4)], 4), c(0.0054, 0.9946))
})

test_that("the pairs go in the order of idx1, then idx2", {
    bf1 <- lbf(list(l1, rev(l1)), snps4)
    bf2 <- lbf(list(l2, rev(l2), l2 + 1), snps4)
    r <- engine(bf1, bf2)
    expect_identical(r$summary$idx1, rep(1:2, each = 3))
    expect_identical(r$summary$idx2, rep(1:3, times = 2))
    expect_identical(names(r$results), c("snp", paste0("SNP.PP.H4.row", 1:6)))
    expect_equal(r$results$SNP.PP.H4.row4, enumerate_col(rev(l1), l2))
})

test_that("a pair is trimmed when less than overlap.min of a signal's posterior is on shared snps", {
    ## trait 1's signal is at s1, which trait 2 doesn't have; s3 and s4 are shared
    bf1 <- lbf(list(c(3, 0, 0, 0)), snps4)
    bf2 <- lbf(list(c(0, 2, 0, 0)), c("s3", "s4", "s5", "s6"))
    prop <- 2 / (exp(3) + 3)
    expect_no_warning(engine(bf1, bf2, overlap.min = prop - 1e-9))
    expect_warning(r <- engine(bf1, bf2, overlap.min = prop + 1e-9),
                   "1 of 1 signal pair(s) trimmed", fixed = TRUE)
    s <- r$summary
    expect_identical(s$status, "trimmed")
    expect_identical(s$nsnps, 2L)
    ## each signal's own top snp, shared or not
    expect_identical(c(s$hit1, s$hit2), c("s1", "s4"))
    expect_true(all(is.na(pp_of(s))))
    expect_identical(r$results$snp, c("s3", "s4"))
    expect_identical(r$results$SNP.PP.H4.row1, c(NA_real_, NA_real_))
})

test_that("the trimming check weighs each snp's posterior by its weight", {
    bf1 <- lbf(list(c(3, 0, 0, 0)), snps4)
    ## trait 2 has 0.995 of its posterior on s3 and s4, so trait 1 decides
    bf2 <- lbf(list(c(0, 6, 0, 0)), c("s3", "s4", "s5", "s6"))
    w <- c(1, 1, 100, 100)
    prop <- 200 / (exp(3) + 201)
    prior <- coloc_prior(weights1 = w)
    ## without weights 0.087 of trait 1's posterior is on s3 and s4, and with them 0.905
    expect_identical(suppressWarnings(engine(bf1, bf2))$summary$status, "trimmed")
    expect_identical(engine(bf1, bf2, prior)$summary$status, "ok")
    expect_no_warning(r <- engine(bf1, bf2, prior, overlap.min = prop - 1e-9))
    expect_identical(r$summary$status, "ok")
    expect_warning(r <- engine(bf1, bf2, prior, overlap.min = prop + 1e-9), "trimmed")
    expect_identical(r$summary$status, "trimmed")
})

test_that("a trait with every snp shared is not trimmed at overlap.min = 1", {
    ## trait 2 lists the snps in reverse, so its sums over the shared snps run
    ## in another order; added that way, these give 0.99999999999999911
    snps <- paste0("s", 1:8)
    x <- c(-0.9, 0.7, 6.7, 0.1, 0.7, 2.2, -1.3, 0.7)
    r <- engine(lbf(list(x), snps), lbf(list(x), rev(snps)), overlap.min = 1)
    expect_identical(r$summary$status, "ok")
})

test_that("with trim_by_posterior = FALSE no pair is trimmed", {
    bf1 <- lbf(list(c(3, 0, 0, 0)), snps4)
    bf2 <- lbf(list(c(0, 2, 0, 0)), c("s3", "s4", "s5", "s6"))
    expect_no_warning(r <- engine(bf1, bf2, trim_by_posterior = FALSE))
    expect_identical(r$summary$status, "ok")
    expect_equal(r$results$SNP.PP.H4.row1, enumerate_col(c(0, 0), c(0, 2)))
})

test_that("the engine stops for a log Bayes factor more than 1e8 in size, or NaN", {
    msg <- function(trait, value)
        paste0("trait ", trait, " has a log Bayes factor of ", value,
               ", which is unrealistic; check the trait's beta and varbeta")
    bf <- lbf(list(l1), snps4)
    big <- function(x) lbf(list(c(x, 0, 0, 0)), snps4)
    expect_error(engine(big(5e11), bf), msg(1, "5e+11"), fixed = TRUE)
    expect_error(engine(bf, big(-5e11)), msg(2, "-5e+11"), fixed = TRUE)
    expect_error(engine(big(NaN), bf), msg(1, "NaN"), fixed = TRUE)
    ## one signal of two
    expect_error(engine(bf, lbf(list(l2, c(0, 0, 1e17, 0)), snps4)), msg(2, "1e+17"), fixed = TRUE)
    ## subtracting the null column overflows at s1
    expect_error(engine(lbf(list(c(1e308, 0, 0, 0, -1e308)), c(snps4, "null")), bf),
                 msg(1, "Inf"), fixed = TRUE)
})

test_that("log Bayes factors at 1e8 give accurate posteriors", {
    ## once trait 1's top log Bayes factor is past 1000, H0 and H2 are 0 and
    ## the other posteriors don't change with its size
    at <- function(x) engine(lbf(list(c(x, x - 1, 0, 0)), snps4), lbf(list(l2), snps4))
    r <- at(1e8)
    r0 <- at(1000)
    expect_identical(r$summary$status, "ok")
    expect_equal(pp_of(r$summary), pp_of(r0$summary), tolerance = 1e-7)
    expect_equal(r$results$SNP.PP.H4.row1, r0$results$SNP.PP.H4.row1, tolerance = 1e-7)
})

test_that("weights whose sum overflows give the posteriors of the same weights made smaller", {
    bf1 <- lbf(list(l1), snps4)
    bf2 <- lbf(list(l2), snps4)
    r <- engine(bf1, bf2, coloc_prior(weights1 = w1 * 4e307))
    r0 <- engine(bf1, bf2, coloc_prior(weights1 = w1))
    expect_equal(pp_of(r$summary), pp_of(r0$summary))
    expect_equal(r$results$SNP.PP.H4.row1, r0$results$SNP.PP.H4.row1)
})

test_that("ok and trimmed pairs share one result", {
    ## trait 2 has a signal on shared snps, and one at s9, which trait 1
    ## doesn't have
    bf1 <- lbf(list(l1, rev(l1)), snps4)
    bf2 <- lbf(list(c(l2, 0), c(0, 0, 0, 0, 8)), c(snps4, "s9"))
    w <- capture_warnings(r <- engine(bf1, bf2))
    expect_identical(w, paste("2 of 4 signal pair(s) trimmed, as less than overlap.min (0.5)",
                              "of a signal's posterior falls on the shared snps"))
    expect_identical(r$summary$status, c("ok", "trimmed", "ok", "trimmed"))
    expect_equal(r$results$SNP.PP.H4.row1, enumerate_col(l1, l2))
    expect_equal(r$results$SNP.PP.H4.row3, enumerate_col(rev(l1), l2))
    for (k in c(2, 4))
        expect_identical(r$results[[paste0("SNP.PP.H4.row", k)]], rep(NA_real_, 4))
})

test_that("a null column is subtracted from each signal and then left out", {
    bf1 <- lbf(list(c(l1, -1), c(rev(l1), 2)), c(snps4, "null"))
    bf2 <- lbf(list(l2), snps4)
    r <- engine(bf1, bf2)
    r0 <- engine(lbf(list(l1 + 1, rev(l1) - 2), snps4), bf2)
    expect_identical(r$summary, r0$summary)
    expect_identical(r$results, r0$results)
})

test_that("$results follows trait 1's snps, and the weights are cut to them and named", {
    bf1 <- lbf(list(c(0, 1, 2, 3, -5)), paste0("s", 1:5))
    bf2 <- lbf(list(c(-5, 3, 2, 1)), paste0("s", c(6, 4, 3, 2)))
    r <- engine(bf1, bf2, coloc_prior(weights1 = c(1, 2, 3, 4, 5)))
    expect_identical(r$results$snp, c("s2", "s3", "s4"))
    expect_identical(r$prior$weights1, c(s2 = 2, s3 = 3, s4 = 4))
    expect_null(r$prior$weights2)
    expect_equal(r$results$SNP.PP.H4.row1, enumerate_col(c(1, 2, 3), c(1, 2, 3), w1 = 2:4))
})

test_that("each trait's weights follow that trait's own snp order", {
    snps <- paste0("s", 1:5)
    a1 <- c(0, 6, 0, 3, 0)
    a2 <- c(0, 4, 0, 3, 0)
    w1 <- c(1, 1, 1, 100, 1)
    w2 <- c(1, 100, 3, 4, 5)
    ## trait 2 lists its snps in another order, with its weights in that order
    ord <- c(5, 3, 1, 4, 2)
    prior <- function(v2) suppressWarnings(coloc_prior(weights1 = w1, weights2 = v2))
    r <- engine(lbf(list(a1), snps), lbf(list(a2), snps), prior(w2))
    r2 <- engine(lbf(list(a1), snps), lbf(list(a2[ord]), snps[ord]), prior(w2[ord]))
    expect_identical(r2$summary, r$summary)
    expect_identical(r2$results, r$results)
    expect_identical(r2$prior$weights2, setNames(w2, snps))
    ## the same weights in trait 1's order go to other snps of trait 2
    r3 <- engine(lbf(list(a1), snps), lbf(list(a2[ord]), snps[ord]), prior(w2))
    expect_false(isTRUE(all.equal(r3$results, r$results)))
})
