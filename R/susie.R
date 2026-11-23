## The SuSiE engine of finemap(): run_susie() fits one coloc_dataset, d, with
## susieR::susie_rss(), and as_coloc_finemap() turns a SuSiE fit, from
## run_susie() or made elsewhere, into a coloc_finemap with one signal per
## credible set.

## Arguments of susie_rss() and susie_suff_stat() that finemap() refuses for
## SuSiE:
## * z, R and n, which run_susie() gives from d, and XtX, Xty and yty, which
##   susie_rss() gives susie_suff_stat() itself. Given again, R stops with
##   "formal argument matched by multiple actual arguments".
## * bhat, shat and var_y, which give the data in place of z.
## * maf and maf_thresh, which drop snps before the fit, so the fit no longer
##   matches d's snps.
## * X_colmeans, y_mean and standardize, which don't change the log Bayes
##   factors of a fit from z.
.susie_set_by_run <- c("z", "R", "n", "bhat", "shat", "var_y", "XtX", "Xty", "yty",
                       "X_colmeans", "y_mean", "maf", "maf_thresh", "standardize")

## The settings finemap() passes on to susie_rss(), which passes most of them on
## in its ... to susie_suff_stat(). Read from susieR, so they follow its version.
## susie_rss() ignores a name it doesn't know, so finemap() checks them.
.susie_settings <- function() {
    setdiff(union(names(formals(susieR::susie_rss)), names(formals(susieR::susie_suff_stat))),
            c("...", .susie_set_by_run))
}

## A function, so a test can stand in for a missing susieR
.has_susieR <- function() requireNamespace("susieR", quietly = TRUE)

## The z-scores SuSiE fine-maps from: the dataset's z, or beta / sqrt(varbeta)
.susie_z <- function(d) {
    if ("z" %in% names(d)) d$z else d$beta / sqrt(d$varbeta)
}

## Runs SuSiE on d with susieR::susie_rss(), with LD in the dataset's snp
## order and n = N, and passes SuSiE's other settings in ... on to it. A fit
## that has not converged in max_iter iterations is run once more with 100
## times as many, unless rerun is FALSE. If that run fails too, or rerun is
## FALSE, run_susie() stops.
run_susie <- function(d, max_iter = 100, rerun = TRUE, ...) {
    if (!is.numeric(max_iter) || length(max_iter) != 1L || !is.finite(max_iter) ||
        max_iter < 1 || max_iter != round(max_iter))
        stop("max_iter must be a whole number above 0", call. = FALSE)
    if (!isTRUE(rerun) && !isFALSE(rerun))
        stop("rerun must be TRUE or FALSE", call. = FALSE)
    check_dataset(d, engine = "susie")
    z <- stats::setNames(.susie_z(d), d$snp)
    LD <- d$LD[d$snp, d$snp, drop = FALSE]
    tries <- if (rerun) c(max_iter, max_iter * 100) else max_iter
    ## format() keeps a count such as 100000 from printing as 1e+05
    count <- function(n) format(n, scientific = FALSE)
    not_in <- function(n)
        paste0("susie_rss() did not converge in ", count(n), if (n == 1) " iteration" else " iterations")
    for (i in seq_along(tries)) {
        fit <- susieR::susie_rss(z = z, R = LD, n = d$N, max_iter = tries[i], ...)
        if (isTRUE(fit$converged))
            return(fit)
        if (i < length(tries))
            message(not_in(tries[i]), "; running it again with up to ", count(tries[i + 1L]))
    }
    if (rerun)
        stop(not_in(tries[2L]), "; please check the allele alignment between z and LD",
             call. = FALSE)
    stop(not_in(max_iter), "; give a larger max_iter or rerun = TRUE, ",
         "and please check the allele alignment between z and LD", call. = FALSE)
}

##' @rdname as_coloc_finemap
##' @export
as_coloc_finemap.susie <- function(x, ...) {
    .no_dots(...)
    lbf <- x$lbf_variable
    cn <- colnames(lbf)
    if (is.null(cn))
        stop("the SuSiE fit has no snp ids; give susie_rss() an LD matrix with snp ids as ",
             "dimnames, or give rows of lbf_variable to as_coloc_finemap() with snps and idx",
             call. = FALSE)
    idx <- x$sets$cs_index
    if (is.null(idx))
        idx <- integer(0)
    new_coloc_finemap(lbf[idx, , drop = FALSE], idx,
                      data.frame(snp = cn[cn != "null"], stringsAsFactors = FALSE),
                      "susie", list(prior_weights = stats::setNames(x$pi, cn)))
}
