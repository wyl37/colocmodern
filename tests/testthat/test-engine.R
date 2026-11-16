## logsum(), logdiff(), and the two functions that turn the log Bayes factors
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

test_that("combine.abf() gives the posteriors of H0 to H4", {
    expect_equal(combine.abf(l1, l2, p1, p2, p12, quiet = TRUE),
                 enumerate_pp(l1, l2, rep(p1, n), rep(p2, n), rep(p12, n)))
})

test_that("combine.abf() takes log Bayes factors too large to exponentiate", {
    ## one snp with a huge log Bayes factor for both traits: H4
    pp <- combine.abf(c(800, 0, 0), c(800, 0, 0), p1, p2, p12, quiet = TRUE)
    expect_equal(pp, c(PP.H0.abf = 0, PP.H1.abf = 0, PP.H2.abf = 0, PP.H3.abf = 0, PP.H4.abf = 1))
})

test_that("combine.abf() refuses log Bayes factors of different lengths", {
    expect_error(combine.abf(l1, l2[-1], p1, p2, p12, quiet = TRUE), "length")
})

test_that("combine.abf() prints the posteriors unless quiet", {
    expect_output(combine.abf(l1, l2, p1, p2, p12), "PP abf for shared variant")
    expect_silent(combine.abf(l1, l2, p1, p2, p12, quiet = TRUE))
})

test_that("combine_abf_weighted() without weights gives combine.abf()'s posteriors", {
    expect_equal(combine_abf_weighted(l1, l2, p1, p2, p12, NULL, NULL, quiet = TRUE),
                 combine.abf(l1, l2, p1, p2, p12, quiet = TRUE))
})

test_that("combine_abf_weighted() gives each snp its share of the prior", {
    ## the weights average 1 over the snps, and p12 keeps its ratio to p1 * p2
    q1 <- n * p1 * w1 / sum(w1)
    q2 <- n * p2 * w2 / sum(w2)
    expect_equal(combine_abf_weighted(l1, l2, p1, p2, p12, w1, w2, quiet = TRUE),
                 enumerate_pp(l1, l2, q1, q2, q1 * q2 * p12 / (p1 * p2)))
})

test_that("combine_abf_weighted() takes weights for one trait only", {
    q1 <- n * p1 * w1 / sum(w1)
    q2 <- rep(p2, n)
    expect_equal(combine_abf_weighted(l1, l2, p1, p2, p12, w1, NULL, quiet = TRUE),
                 enumerate_pp(l1, l2, q1, q2, q1 * q2 * p12 / (p1 * p2)))
})

test_that("combine_abf_weighted() reads the weights up to a constant", {
    expect_equal(combine_abf_weighted(l1, l2, p1, p2, p12, 10 * w1, w2 / 7, quiet = TRUE),
                 combine_abf_weighted(l1, l2, p1, p2, p12, w1, w2, quiet = TRUE))
})

test_that("combine_abf_weighted() refuses weights that don't match the snps", {
    expect_error(combine_abf_weighted(l1, l2, p1, p2, p12, w1[-1], NULL, quiet = TRUE), "length")
    expect_error(combine_abf_weighted(l1, l2, p1, p2, p12, NULL, w2[-1], quiet = TRUE), "length")
    expect_error(combine_abf_weighted(l1, l2, p1, p2, p12, w1[-1], w2[-1], quiet = TRUE), "length")
    expect_error(combine_abf_weighted(l1, l2[-1], p1, p2, p12, NULL, NULL, quiet = TRUE), "length")
})

test_that("combine_abf_weighted() prints the posteriors unless quiet", {
    expect_output(combine_abf_weighted(l1, l2, p1, p2, p12, w1, w2), "PP abf for shared variant")
    expect_silent(combine_abf_weighted(l1, l2, p1, p2, p12, w1, w2, quiet = TRUE))
})
