## coloc(): two coloc_finemaps, or two coloc_datasets and an engine

D1 <- as_coloc_dataset(coloc_test_data$D1)
D2 <- as_coloc_dataset(coloc_test_data$D2)

snps5 <- paste0("s", 1:5)
## two signals of trait 1 and one of trait 2, on the same five snps
bf1 <- matrix(c(0, 6, 0, 3, 0,
                1, 0, 5, 0, 0), nrow = 2, byrow = TRUE, dimnames = list(NULL, snps5))
bf2 <- matrix(c(0, 4, 0, 3, 0), nrow = 1, dimnames = list(NULL, snps5))
x1 <- as_coloc_finemap(bf1, idx = c(2, 5))
x2 <- as_coloc_finemap(bf2, idx = 3)
## a coloc_finemap of bf with positions, or other columns, in snps
with_snps <- function(bf, ...) as_coloc_finemap(bf, snps = data.frame(snp = colnames(bf), ...))

## the value of expr, and the warnings it gave, in order
warnings_of <- function(expr) {
    w <- character(0)
    value <- withCallingHandlers(expr, warning = function(cnd) {
        w <<- c(w, conditionMessage(cnd))
        invokeRestart("muffleWarning")
    })
    list(value = value, warnings = w)
}
## the message coloc() stops with, without its call
refusal <- function(expr) {
    e <- expect_error(expr)
    expect_null(conditionCall(e))
    conditionMessage(e)
}

test_that("two coloc_finemaps give the engine's result, with idx1 and idx2 mapped to each $idx", {
    res <- coloc(x1, x2)
    eng <- .coloc_engine(bf1, bf2, coloc_prior(), 0.5, TRUE, c("external", "external"))
    expect_s3_class(res, "coloc_results")
    expect_identical(res$summary$idx1, c(2L, 5L))
    expect_identical(res$summary$idx2, c(3L, 3L))
    for (nm in setdiff(names(eng$summary), c("idx1", "idx2")))
        expect_identical(res$summary[[nm]], eng$summary[[nm]], label = nm)
    expect_equal(as.data.frame(res$results), as.data.frame(eng$results))
    expect_identical(res$meta, list(engine = c("external", "external")))
    expect_identical(res$messages, character(0))
})

test_that("coloc() refuses two inputs of different classes, or an input of another class", {
    expect_identical(refusal(coloc(D1, x2)),
                     "x1 is a coloc_dataset and x2 a coloc_finemap; coloc() takes two coloc_finemaps, or two coloc_datasets")
    expect_identical(refusal(coloc(x1, D2)),
                     "x1 is a coloc_finemap and x2 a coloc_dataset; coloc() takes two coloc_finemaps, or two coloc_datasets")
    takes <- paste("coloc() takes two coloc_finemaps, made with finemap() or as_coloc_finemap(),",
                   "or two coloc_datasets, made with coloc_dataset() or as_coloc_dataset()")
    expect_identical(refusal(coloc(bf1, x2)), paste0("x1 is a numeric matrix; ", takes))
    expect_identical(refusal(coloc(D1, coloc_test_data$D2)), paste0("x2 is a list; ", takes))
    expect_identical(refusal(coloc(NULL, NULL)), paste0("x1 is NULL; ", takes))
})

test_that("an edited coloc_finemap that breaks a rule is refused, named by its place", {
    edited <- x2
    edited$snps$snp[1] <- "zz"
    expect_identical(refusal(coloc(x1, edited)),
                     "finemap 2: snps$snp must be the column names of bf, in the same order, without null")
    edited <- x1
    edited$idx <- 1L
    expect_identical(refusal(coloc(edited, x2)), "finemap 1: idx has 1 value but bf has 2 rows")
})

test_that("coloc() refuses a coloc_finemap with no signal, named by its place", {
    none <- as_coloc_finemap(bf1[0, , drop = FALSE])
    msg <- function(k) paste0("finemap ", k, ": bf has no rows, so there is no signal to colocalise; ",
                              "with SuSiE, this means no credible set")
    expect_identical(refusal(coloc(none, x2)), msg(1))
    expect_identical(refusal(coloc(x1, none)), msg(2))
})

test_that("coloc() refuses a plain list as the prior, and an edited one that breaks a rule", {
    expect_identical(refusal(coloc(x1, x2, prior = unclass(coloc_prior()))),
                     "prior is a list, not a coloc_prior; make one with coloc_prior()")
    pr <- coloc_prior()
    pr$p1 <- 2
    expect_identical(refusal(coloc(x1, x2, prior = pr)),
                     "p1 must be a number above 0 and below 1; it is 2")
    pr <- coloc_prior()
    pr$p12 <- 1e-3
    expect_identical(refusal(coloc(x1, x2, prior = pr)),
                     "p12 must be at least p1 * p2 and at most the smaller of p1 and p2; it is 0.001")
    ## $<- NULL takes p1 out of the list
    pr <- coloc_prior()
    pr$p1 <- NULL
    expect_identical(refusal(coloc(x1, x2, prior = pr)),
                     "p1 must be a number above 0 and below 1; it is missing")
})

test_that("coloc() refuses a prior with an element it doesn't take", {
    ## weights1 misspelt, which would otherwise leave the prior without weights
    pr <- coloc_prior()
    pr$weight1 <- c(1, 10, 1, 1, 1)
    expect_identical(refusal(coloc(x1, x2, prior = pr)),
                     "prior has an element it doesn't take: weight1; a prior holds p1, p2, p12, weights1 and weights2")
    pr <- coloc_prior()
    pr$w1 <- 1
    pr$w2 <- 1
    expect_identical(refusal(coloc(x1, x2, prior = pr)),
                     "prior has elements it doesn't take: w1, w2; a prior holds p1, p2, p12, weights1 and weights2")
    ## [[<- by position keeps the class, and gives the element no name
    pr <- coloc_prior()
    pr[[6]] <- 1
    expect_identical(refusal(coloc(x1, x2, prior = pr)),
                     "prior has an element it doesn't take: (unnamed); a prior holds p1, p2, p12, weights1 and weights2")
})

test_that("coloc() takes overlap.min in (0, 1], and TRUE or FALSE for trim_by_posterior", {
    expect_s3_class(suppressWarnings(coloc(x1, x2, overlap.min = 1)), "coloc_results")
    msg <- "overlap.min must be a single number above 0 and at most 1"
    expect_identical(refusal(coloc(x1, x2, overlap.min = 0)), msg)
    expect_identical(refusal(coloc(x1, x2, overlap.min = 1.5)), msg)
    expect_identical(refusal(coloc(x1, x2, overlap.min = NA_real_)), msg)
    expect_identical(refusal(coloc(x1, x2, overlap.min = c(0.5, 0.6))), msg)
    expect_identical(refusal(coloc(x1, x2, overlap.min = "0.5")), msg)
    msg <- "trim_by_posterior must be TRUE or FALSE"
    expect_identical(refusal(coloc(x1, x2, trim_by_posterior = NA)), msg)
    expect_identical(refusal(coloc(x1, x2, trim_by_posterior = "yes")), msg)
})

test_that("overlap.min trims a pair, unless trim_by_posterior is FALSE", {
    ## trait 2 has s1 to s3 only, where trait 1's first signal has 0.95 of
    ## its posterior and its second 0.99
    x2short <- as_coloc_finemap(bf2[, 1:3, drop = FALSE])
    res <- suppressWarnings(coloc(x1, x2short, overlap.min = 0.96))
    expect_identical(res$summary$status, c("trimmed", "ok"))
    res <- suppressWarnings(coloc(x1, x2short, trim_by_posterior = FALSE))
    expect_identical(res$summary$status, c("ok", "ok"))
})

test_that("p1, p2 and p12 are capped at 1/(nsnps + 1) in a large region, with each warning kept", {
    snps200 <- paste0("s", 1:200)
    bf <- matrix(stats::rnorm(200), nrow = 1, dimnames = list(NULL, snps200))
    g <- as_coloc_finemap(bf)
    got <- warnings_of(coloc(g, g, prior = coloc_prior(p1 = 0.01, p2 = 0.01, p12 = 0.01)))
    capped <- c("p1 * nsnps >= 1, setting p1=1/(nsnps + 1)",
                "p2 * nsnps >= 1, setting p2=1/(nsnps + 1)",
                "p12 * nsnps >= 1, setting p12=1/(nsnps + 1)")
    expect_identical(got$warnings, capped)
    expect_identical(got$value$messages, capped)
    expect_equal(c(got$value$prior$p1, got$value$prior$p2, got$value$prior$p12), rep(1 / 201, 3))
    ## p1 counts trait 1's snps, p2 trait 2's, and p12 the shared snps; with
    ## trimming off, as trait 1's signal is mostly on snps trait 2 lacks
    h <- as_coloc_finemap(bf[, 1:50, drop = FALSE])
    got <- warnings_of(coloc(g, h, prior = coloc_prior(p1 = 0.01, p2 = 0.01, p12 = 0.004),
                             trim_by_posterior = FALSE))
    expect_identical(got$warnings, capped[1])
    expect_equal(got$value$prior$p1, 1 / 201)
    expect_identical(c(got$value$prior$p2, got$value$prior$p12), c(0.01, 0.004))
})

test_that("p12 is then capped at the smaller of p1 and p2, with a warning", {
    snps200 <- paste0("s", 1:200)
    g <- as_coloc_finemap(matrix(stats::rnorm(200), nrow = 1, dimnames = list(NULL, snps200)))
    ## p1 and p2 are capped to 1/201, below p12, which is not capped
    got <- warnings_of(coloc(g, g, prior = coloc_prior(p1 = 0.005, p2 = 0.005, p12 = 0.999999 / 200)))
    expect_identical(got$warnings[3], "p12 > min(p1, p2) after the cap, setting p12=min(p1, p2)")
    expect_identical(got$value$messages, got$warnings)
    expect_equal(got$value$prior$p12, 1 / 201)
})

test_that("the prior is capped for SuSiE's fine-mapping too, and nothing else changes", {
    skip_if_not_installed("susieR")
    f3 <- finemap(as_coloc_dataset(coloc_test_data$D3), engine = "susie")
    f4 <- finemap(as_coloc_dataset(coloc_test_data$D4), engine = "susie")
    ## over 500 snps, p1 and p2 each add up to 5
    got <- warnings_of(coloc(f3, f4, prior = coloc_prior(p1 = 0.01, p2 = 0.01, p12 = 1e-4)))
    expect_identical(got$warnings, c("p1 * nsnps >= 1, setting p1=1/(nsnps + 1)",
                                     "p2 * nsnps >= 1, setting p2=1/(nsnps + 1)"))
    prior <- got$value$prior
    expect_equal(c(prior$p1, prior$p2, prior$p12), c(1 / 501, 1 / 501, 1e-4))
    ref <- coloc(f3, f4, prior = coloc_prior(p1 = 1 / 501, p2 = 1 / 501, p12 = 1e-4))
    expect_equal(as.data.frame(got$value$summary), as.data.frame(ref$summary))
})

test_that("weights named in another order give the result of weights in snp order", {
    w <- c(1, 2, 3, 4, 5)
    a <- coloc(x1, x2, prior = coloc_prior(weights1 = w))
    b <- coloc(x1, x2, prior = coloc_prior(weights1 = rev(stats::setNames(w, snps5))))
    expect_equal(as.data.frame(a$summary), as.data.frame(b$summary))
    expect_equal(as.data.frame(a$results), as.data.frame(b$results))
    expect_identical(b$prior$weights1, stats::setNames(w, snps5))
    ## and the weights change the result
    none <- coloc(x1, x2)
    expect_false(isTRUE(all.equal(a$summary$PP.H4, none$summary$PP.H4)))
})

test_that("each trait's weights follow its own snps", {
    ## trait 2's snps in reverse order, with its weights named
    x2rev <- as_coloc_finemap(bf2[, 5:1, drop = FALSE], idx = 3)
    w2 <- c(s1 = 1, s2 = 1, s3 = 1, s4 = 100, s5 = 1)
    a <- coloc(x1, x2, prior = coloc_prior(weights2 = w2))
    b <- coloc(x1, x2rev, prior = coloc_prior(weights2 = w2))
    expect_equal(as.data.frame(a$summary), as.data.frame(b$summary))
    ## unnamed, they are taken in trait 2's own order
    c2 <- coloc(x1, x2rev, prior = coloc_prior(weights2 = unname(w2[5:1])))
    expect_equal(as.data.frame(a$summary), as.data.frame(c2$summary))
})

test_that("the order of a trait's snps doesn't change the posteriors", {
    set.seed(2)
    a <- stats::setNames(stats::rnorm(10), paste0("s", 1:10))
    b <- stats::setNames(stats::rnorm(10), paste0("s", 1:10))
    pp <- paste0("PP.H", 0:4)
    r1 <- coloc(as_coloc_finemap(a), as_coloc_finemap(b))
    r2 <- coloc(as_coloc_finemap(a), as_coloc_finemap(rev(b)))
    expect_equal(as.data.frame(r1$summary)[pp], as.data.frame(r2$summary)[pp])
})

test_that("unnamed weights follow each dataset's snps when the datasets' rows are shuffled", {
    set.seed(1)
    w <- stats::runif(500)
    perm <- sample(500)
    shuffle <- function(d) {
        for (v in c("beta", "varbeta", "MAF", "snp", "position"))
            d[[v]] <- d[[v]][perm]
        d$LD <- d$LD[perm, perm]
        as_coloc_dataset(d)
    }
    S1 <- shuffle(coloc_test_data$D1)
    S2 <- shuffle(coloc_test_data$D2)
    a <- coloc(D1, D2, prior = coloc_prior(weights1 = w))
    b <- coloc(S1, S2, prior = coloc_prior(weights1 = w[perm]))
    expect_equal(as.data.frame(a$summary), as.data.frame(b$summary))
    a <- coloc(D1, D2, prior = coloc_prior(weights2 = w))
    b <- coloc(S1, S2, prior = coloc_prior(weights2 = w[perm]))
    expect_equal(as.data.frame(a$summary), as.data.frame(b$summary))
})

test_that("coloc() stops when the two traits share no snp", {
    msg <- "the two traits share no snp; their datasets may come from different regions, or use different snp ids"
    expect_identical(refusal(coloc(x1, as_coloc_finemap(c(t1 = 1, t2 = 2)))), msg)
    expect_identical(refusal(coloc(x1, as_coloc_finemap(c(t1 = 1, t2 = 2)), trim_by_posterior = FALSE)),
                     msg)
    ## the same region, with trait 2's snps named by position
    d <- coloc_test_data$D2
    d$snp <- paste0("1_", d$position)
    dimnames(d$LD) <- list(d$snp, d$snp)
    expect_identical(refusal(coloc(D1, as_coloc_dataset(d))), msg)
})

test_that("coloc() refuses weights that don't match a trait's snps", {
    expect_identical(refusal(coloc(x1, x2, prior = coloc_prior(weights1 = c(1, 2, 3, 4)))),
                     paste("weights1 has 4 weights, but trait 1 has 5 snps; give one weight per snp,",
                           "in the order of the trait's snps, or name each weight by its snp id"))
    expect_identical(refusal(coloc(x1, x2, prior = coloc_prior(weights2 = 1))),
                     paste("weights2 has 1 weight, but trait 2 has 5 snps; give one weight per snp,",
                           "in the order of the trait's snps, or name each weight by its snp id"))
    expect_identical(refusal(coloc(x1, x2, prior = coloc_prior(weights2 = c(s1 = 1, s2 = 1, s3 = 1, s4 = 1, s7x = 1)))),
                     "weights2 names s7x, which is not a snp of trait 2")
    expect_identical(refusal(coloc(x1, x2, prior = coloc_prior(weights1 = stats::setNames(1:5, c("s1", "", "s3", "s4", "s5"))))),
                     'weights1 names "", which is not a snp of trait 1')
    expect_identical(refusal(coloc(x1, x2, prior = coloc_prior(weights1 = stats::setNames(1:5, c("s1", NA, "s3", "s4", "s5"))))),
                     "weights1 names NA, which is not a snp of trait 1")
    expect_identical(refusal(coloc(x1, x2, prior = coloc_prior(weights1 = c(s1 = 1, s2 = 1, s3 = 1, s4 = 1)))),
                     "weights1 has no weight for s5, a snp of trait 1")
    expect_identical(refusal(coloc(x1, x2, prior = coloc_prior(weights1 = c(s1 = 1, s1 = 2, s2 = 1, s3 = 1, s4 = 1, s5 = 1)))),
                     "weights1 names s1 twice")
})

test_that("position comes from trait 1, or from trait 2 where trait 1 has none", {
    pos <- c(100, 200, 300, 400, 500)
    from1 <- coloc(with_snps(bf1, position = pos), x2)
    expect_identical(from1$results$position, pos)
    from2 <- coloc(x1, with_snps(bf2, position = pos))
    expect_identical(from2$results$position, pos)
    ## per snp: trait 1 has no position for s2
    mixed <- coloc(with_snps(bf1, position = replace(pos, 2, NA)), with_snps(bf2, position = pos))
    expect_identical(mixed$results$position, pos)
    neither <- coloc(x1, x2)
    expect_identical(neither$results$position, rep(NA_real_, 5))
    ## an integer position is kept as a number
    expect_identical(coloc(with_snps(bf1, position = 1:5), x2)$results$position, as.numeric(1:5))
})

test_that("coloc() refuses a position that is not a number", {
    expect_identical(refusal(coloc(with_snps(bf1, position = as.character(1:5)), x2)),
                     "finemap 1: position must be numbers; it is a character vector")
    expect_identical(refusal(coloc(x1, with_snps(bf2, position = factor(1:5)))),
                     "finemap 2: position must be numbers; it is a factor")
    ## finemap() doesn't check position, so it passes a bad one on
    broken <- D2
    broken$position <- as.character(broken$position)
    expect_identical(refusal(coloc(D1, broken)),
                     "dataset 2: position must be numbers; it is a character vector")
})

test_that("positions that differ between the traits give a warning, and trait 1's are kept", {
    pos <- c(100, 200, 300, 400, 500)
    moved <- pos + c(0, 1e6, 0, 1e6, 0)
    got <- warnings_of(coloc(with_snps(bf1, position = pos), with_snps(bf2, position = moved)))
    msg <- paste("position differs between the two traits at 2 of 5 shared snps",
                 "(first: s2, 200 in trait 1 and 1000200 in trait 2); $results uses trait 1's.",
                 "The two datasets may use different genome builds")
    expect_identical(got$warnings, msg)
    expect_identical(got$value$messages, msg)
    expect_identical(got$value$results$position, pos)
    ## the posteriors don't depend on positions
    same <- coloc(x1, x2)
    expect_identical(got$value$summary$PP.H4, same$summary$PP.H4)
    ## a snp with a position in one trait only is not counted
    got <- warnings_of(coloc(with_snps(bf1, position = replace(pos, 2, NA)),
                             with_snps(bf2, position = moved)))
    expect_match(got$warnings, "at 1 of 5 shared snps (first: s4, 400 in trait 1 and 1000400 in trait 2)",
                 fixed = TRUE)
})

test_that("the tables coloc() returns take := without a warning", {
    res <- coloc(with_snps(bf1, position = 1:5), x2)
    ## data.table's := runs outside a package, or in one that imports
    ## data.table. colocmodern only calls data.table::, so the test evaluates
    ## := in the global env
    expect_silent(eval(quote(s[, d := 1L]), list(s = res$summary), globalenv()))
    expect_silent(eval(quote(r[, d := 1L]), list(r = res$results), globalenv()))
})

test_that("$messages holds the warnings in the order coloc() gave them", {
    snps200 <- paste0("s", 1:200)
    g <- as_coloc_finemap(matrix(stats::rnorm(200), nrow = 1, dimnames = list(NULL, snps200)))
    ## trait 2 has 2 of trait 1's 200 snps, which hold little of its posterior
    other <- as_coloc_finemap(c(s1 = 1, s2 = 2))
    got <- warnings_of(coloc(g, other, prior = coloc_prior(p1 = 0.01)))
    expect_identical(got$warnings, c("p1 * nsnps >= 1, setting p1=1/(nsnps + 1)",
                                     paste("1 of 1 signal pair was trimmed, as less than overlap.min (0.5)",
                                           "of a signal's posterior falls on the shared snps")))
    expect_identical(got$value$messages, got$warnings)
})

test_that("each trait keeps its own engine in $meta", {
    f1 <- finemap(D1)
    res <- coloc(as_coloc_finemap(f1$bf), f1)
    expect_identical(res$meta$engine, c("external", "wakefield"))
})

## ---- two coloc_datasets ----------------------------------------------------

## a quantitative and a case-control trait of 400 people, simulated with S1
## as the causal snp of both, each given as beta and varbeta or as p-values
set.seed(42)
X <- do.call("cbind", lapply(stats::runif(100, 0.05, 0.5), function(maf) stats::rbinom(400, 2, maf)))
colnames(X) <- paste0("S", 1:ncol(X))
maf <- colMeans(X) / 2
Y <- stats::rnorm(nrow(X), mean = X[, 1], sd = 4) + stats::rnorm(nrow(X), sd = 2)
cc <- stats::rbinom(nrow(X), 1, p = (1 + X[, 1]) / 4)
## beta and varbeta of each snp, from a regression of y on it
fit_each <- function(y, family) {
    m <- sapply(1:ncol(X), function(i) {
        mod <- stats::glm(y ~ X[, i], family = family)
        c(stats::coef(mod)[-1], stats::vcov(mod)[-1, -1])
    })
    list(beta = m[1, ], varbeta = m[2, ],
         pvalues = stats::pchisq(m[1, ]^2 / m[2, ], df = 1, lower.tail = FALSE))
}
q <- fit_each(Y, stats::gaussian())
b <- fit_each(cc, stats::binomial())
sdY <- suppressWarnings(sdY.est(vbeta = q$varbeta, maf = maf, n = nrow(X)))
sim <- list(
    DQ = list(beta = q$beta, varbeta = q$varbeta, type = "quant", snp = colnames(X), sdY = sdY,
              N = nrow(X)),
    DCC = list(beta = b$beta, varbeta = b$varbeta, type = "cc", snp = colnames(X), MAF = maf,
               s = mean(cc), N = nrow(X)),
    PQ = list(pvalues = q$pvalues, type = "quant", MAF = maf, snp = colnames(X), sdY = sdY,
              N = nrow(X)),
    PCC = list(pvalues = b$pvalues, type = "cc", MAF = maf, snp = colnames(X), s = mean(cc),
               N = nrow(X)))

test_that("a quantitative and a case-control trait sharing a causal snp give H4 the largest posterior", {
    ## the smallest p-value of the quantitative trait is above 1e-6, which
    ## the dataset warns of when it is made, and coloc() doesn't repeat
    expect_warning(as_coloc_dataset(sim$DQ), "the smallest p-value is", fixed = TRUE)
    made <- lapply(sim, function(d) suppressWarnings(as_coloc_dataset(d)))
    for (pair in list(c("DQ", "DCC"), c("DQ", "PCC"), c("PQ", "DCC"), c("PQ", "PCC"))) {
        expect_silent(res <- coloc(made[[pair[1]]], made[[pair[2]]]))
        s <- res$summary
        expect_identical(s$status, "ok", label = paste(pair, collapse = " v "))
        expect_identical(s$nsnps, ncol(X))
        pp <- unlist(as.data.frame(s)[paste0("PP.H", 0:4)])
        expect_identical(names(which.max(pp)), "PP.H4", label = paste(pair, collapse = " v "))
    }
})

test_that("two coloc_datasets give the result of finemap() on each, then coloc()", {
    expect_equal(coloc(D1, D2), coloc(finemap(D1), finemap(D2)))
    expect_equal(coloc(D1, D2, engine = "wakefield"), coloc(D1, D2))
})

test_that("with SuSiE, two coloc_datasets give the result of finemap() on each, then coloc()", {
    skip_if_not_installed("susieR")
    D3 <- as_coloc_dataset(coloc_test_data$D3)
    D4 <- as_coloc_dataset(coloc_test_data$D4)
    a <- suppressWarnings(coloc(D3, D4, engine = "susie"))
    b <- suppressWarnings(coloc(finemap(D3, engine = "susie"), finemap(D4, engine = "susie")))
    expect_equal(a, b)
    expect_identical(a$meta$engine, c("susie", "susie"))
})

test_that("with SuSiE, a dataset with no credible set is fine-mapped again with Wakefield's ABF, with a warning", {
    skip_if_not_installed("susieR")
    ## D3 with its effects shrunk tenfold, in which SuSiE finds no credible set
    d <- coloc_test_data$D3
    d$beta <- d$beta / 10
    expect_warning(weak <- as_coloc_dataset(d), "the smallest p-value is")
    D4 <- as_coloc_dataset(coloc_test_data$D4)
    msg <- "dataset 2: SuSiE found no credible set, so coloc() fine-maps this dataset with Wakefield's ABF instead"
    got <- warnings_of(coloc(D4, weak, engine = "susie"))
    expect_identical(got$warnings, msg)
    expect_identical(got$value$messages, msg)
    expect_identical(got$value$meta$engine, c("susie", "wakefield"))
    ref <- coloc(finemap(D4, engine = "susie"), finemap(weak))
    expect_equal(got$value$summary, ref$summary)
    expect_equal(got$value$results, ref$results)
})

test_that("with SuSiE, a dataset with no credible set that Wakefield's ABF can't fine-map is refused", {
    skip_if_not_installed("susieR")
    ## z, LD, N and type: enough for SuSiE, which finds no credible set with
    ## z this small, but not for Wakefield's ABF
    d3 <- coloc_test_data$D3
    expect_warning(z_only <- as_coloc_dataset(list(snp = d3$snp, position = d3$position,
                                                   z = rep(0.1, length(d3$snp)), LD = d3$LD,
                                                   N = d3$N, type = "quant")),
                   "the smallest p-value is")
    D4 <- as_coloc_dataset(coloc_test_data$D4)
    msg <- paste("dataset 1: SuSiE found no credible set, so coloc() tried Wakefield's ABF, which can't",
                 "fine-map this dataset: pvalues and MAF are missing; without beta and varbeta, coloc",
                 "needs pvalues, MAF and N, the sample size")
    expect_identical(suppressWarnings(refusal(coloc(z_only, D4, engine = "susie"))), msg)
})

test_that("coloc() refuses an engine it doesn't know", {
    expect_error(coloc(D1, D2, engine = "abf"), "'arg' should be one of")
})

test_that("engine given with two coloc_finemaps gives a warning, kept in $messages", {
    msg <- "engine applies only to two coloc_datasets; it is ignored for two coloc_finemaps"
    got <- warnings_of(coloc(x1, x2, engine = "susie"))
    expect_identical(got$warnings, msg)
    expect_identical(got$value$messages, msg)
    ## the default, given by name, too
    expect_identical(warnings_of(coloc(x1, x2, engine = "wakefield"))$warnings, msg)
})

test_that("a dataset that finemap() refuses is named by its place", {
    broken <- D2
    broken$beta[1] <- NA
    expect_identical(refusal(coloc(D1, broken)), "dataset 2: beta contains missing values")
    expect_identical(refusal(coloc(broken, D1)), "dataset 1: beta contains missing values")
})

test_that("a warning from finemap() is named by its dataset, and kept in $messages", {
    d <- coloc_test_data$D2
    d$sdY <- NULL
    got <- warnings_of(coloc(D1, as_coloc_dataset(d)))
    msg <- "dataset 2: estimating sdY from maf and varbeta, please directly supply sdY if known"
    expect_identical(got$warnings, msg)
    expect_identical(got$value$messages, msg)
})

test_that("each status gives the result its help describes", {
    cols <- c(status = "character", nsnps = "integer", hit1 = "character", hit2 = "character",
              PP.H0 = "double", PP.H1 = "double", PP.H2 = "double",
              PP.H3 = "double", PP.H4 = "double", idx1 = "integer", idx2 = "integer")
    pp <- paste0("PP.H", 0:4)
    got <- suppressWarnings(coloc(x1, as_coloc_finemap(bf2[, 1:3, drop = FALSE]), overlap.min = 0.96))
    s <- got$summary
    r <- got$results
    expect_identical(s$status, c("trimmed", "ok"))
    expect_identical(vapply(s, typeof, ""), cols)
    k <- seq_len(nrow(s))
    expect_identical(names(r), c("snp", "position", sprintf("SNP.PP.H4.row%d", k)))
    for (i in k) {
        row <- unlist(s[i, pp, with = FALSE])
        col <- r[[paste0("SNP.PP.H4.row", i)]]
        if (s$status[i] == "ok") {
            expect_equal(sum(row), 1)
            expect_equal(sum(col), 1)
            expect_true(all(c(s$hit1[i], s$hit2[i]) %in% r$snp))
            expect_identical(s$nsnps[i], nrow(r))
        } else {
            expect_true(all(is.na(row)))
            expect_true(all(is.na(col)))
        }
    }
})

test_that("coloc() stops for a dataset whose varbeta is far too small", {
    d <- coloc_test_data$D1
    d$varbeta[1] <- 1e-14
    expect_match(refusal(coloc(as_coloc_dataset(d), D2)),
                 "^trait 1 has a log Bayes factor of .*, which is unrealistic; check the trait's beta and varbeta$")
})

test_that("print() shows the engines, the prior, the pairs and the messages", {
    out <- capture.output(print(coloc(x1, x2)))
    expect_identical(out[1], "coloc results: external and external, 2 signal pairs")
    expect_identical(out[2], "  prior: p1 = 1e-04, p2 = 1e-04, p12 = 5e-06")
    expect_true(any(grepl("status nsnps", out, fixed = TRUE)))
    expect_true(any(grepl("^1: +ok +5 +s2 +s2", out)))
    expect_false(any(grepl("message:", out, fixed = TRUE)))

    res <- suppressWarnings(coloc(x1, as_coloc_finemap(bf2[, 1:3, drop = FALSE]), overlap.min = 0.96))
    out <- capture.output(print(res))
    expect_true(any(grepl("^1: +trimmed", out)))
    expect_identical(tail(out, 1), paste0("  message: ", res$messages))
})

test_that("print() says which traits have weights", {
    line2 <- function(p) capture.output(print(coloc(x1, x2, prior = p)))[2]
    expect_identical(line2(coloc_prior(weights1 = 1:5)),
                     "  prior: p1 = 1e-04, p2 = 1e-04, p12 = 5e-06, with weights for trait 1")
    expect_identical(line2(coloc_prior(weights2 = 1:5)),
                     "  prior: p1 = 1e-04, p2 = 1e-04, p12 = 5e-06, with weights for trait 2")
    expect_identical(suppressWarnings(line2(coloc_prior(weights1 = 1:5, weights2 = 1:5))),
                     "  prior: p1 = 1e-04, p2 = 1e-04, p12 = 5e-06, with weights for both traits")
})

test_that("print() says when there is one signal pair, and returns its argument invisibly", {
    res <- coloc(x2, x2)
    out <- capture.output(v <- withVisible(print(res)))
    expect_identical(out[1], "coloc results: external and external, 1 signal pair")
    expect_false(v$visible)
    expect_identical(v$value, res)
})
