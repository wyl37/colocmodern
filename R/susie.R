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
.susie_set_by_run <- c("z", "R", "n", "bhat", "shat", "var_y", "XtX", "Xty", "yty",
                       "maf", "maf_thresh")

## The settings finemap() passes on to susie_rss(), which passes most of them on
## in its ... to susie_suff_stat(). Read from susieR, so they follow its version.
## susie_rss() ignores a name it doesn't know, so finemap() checks them.
.susie_settings <- function() {
    setdiff(union(names(formals(susieR::susie_rss)), names(formals(susieR::susie_suff_stat))),
            c("...", .susie_set_by_run))
}

## The z-scores SuSiE fine-maps from: the dataset's z, or beta / sqrt(varbeta)
.susie_z <- function(d) {
    if ("z" %in% names(d)) d$z else d$beta / sqrt(d$varbeta)
}

## Runs SuSiE on d with susieR::susie_rss(), with LD in the dataset's snp
## order and n = N, and passes SuSiE's other settings in ... on to it. If the
## fit has not converged in max_iter iterations, run_susie() stops.
run_susie <- function(d, max_iter = 10000, ...) {
    if (!is.numeric(max_iter) || length(max_iter) != 1L || !is.finite(max_iter) ||
        max_iter < 1 || max_iter != round(max_iter))
        stop("max_iter must be a whole number above 0", call. = FALSE)
    check_dataset(d, engine = "susie")
    z <- stats::setNames(.susie_z(d), d$snp)
    LD <- d$LD[d$snp, d$snp, drop = FALSE]
    fit <- susieR::susie_rss(z = z, R = LD, n = d$N, max_iter = max_iter, ...)
    if (!isTRUE(fit$converged))
        ## format() keeps a count such as 100000 from printing as 1e+05
        stop("susie_rss() did not converge in ", format(max_iter, scientific = FALSE),
             if (max_iter == 1) " iteration" else " iterations",
             "; give a larger max_iter, and please check the allele alignment between z and LD, ",
             "for example with check_alignment()", call. = FALSE)
    fit
}

##' @rdname as_coloc_finemap
##' @export
as_coloc_finemap.susie <- function(x, snps = NULL, ...) {
    .no_dots(...)
    idx <- x$sets$cs_index
    if (is.null(idx))
        idx <- integer(0)
    bf <- x$lbf_variable[idx, , drop = FALSE]
    if (is.null(colnames(bf))) {
        if (is.null(snps))
            stop("the SuSiE fit has no snp ids; give them in snps", call. = FALSE)
        ## A fit with null_weight above 0 has a null column, at null_index
        ids <- if (is.data.frame(snps)) snps[["snp"]] else snps
        if (isTRUE(x$null_index > 0))
            ids <- append(as.character(ids), "null", after = x$null_index - 1L)
        ## When snps has too few or too many ids, bf stays unnamed, so
        ## as_coloc_finemap() below stops and gives the counts of snps and bf
        if (length(ids) == ncol(bf))
            colnames(bf) <- ids
    }
    f <- as_coloc_finemap(bf, snps = snps, idx = idx)
    new_coloc_finemap(f$bf, f$idx, f$snps, "susie",
                      list(prior_weights = stats::setNames(x$pi, colnames(bf))))
}
