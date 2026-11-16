## ---------------------------------------------------------------------------
## The prior and control objects.
##
## coloc_prior() holds p1, p2, p12 and any prior weights, and is the one place
## their defaults are written. A prior is checked when it is made, and will be
## checked again by coloc(), as a prior edited with $<- keeps its class.
## ---------------------------------------------------------------------------

new_coloc_prior <- function(p1, p2, p12, weights1, weights2, p12_default = FALSE) {
    x <- structure(list(p1 = p1, p2 = p2, p12 = p12,
                        weights1 = weights1, weights2 = weights2),
                   class = "coloc_prior")
    validate_coloc_prior(x, p12_default)
}

## p12_default is TRUE when the user gave no p12, so a p12 refused by its
## bounds is called the default, which the user may not know they used
validate_coloc_prior <- function(x, p12_default = FALSE) {
    fail <- function(...) stop(..., call. = FALSE)
    if (!is.list(x))
        fail("prior must be a list; it is ", .what_is(unclass(x)))
    ## a misspelt element, such as weight1 set with $<-, would otherwise be
    ## ignored
    .known_names(x, "prior", c("p1", "p2", "p12", "weights1", "weights2"), fail)
    ## an absent p1, p2 or p12 reads as NULL, of length 0, which the scalar
    ## check below would refuse as if it were a vector
    for (nm in c("p1", "p2", "p12"))
        if (is.null(x[[nm]]))
            fail(nm, " must be a number above 0 and below 1; it is missing")
    ## before the range check below, whose || stops with R's own error on a
    ## vector
    for (nm in c("p1", "p2", "p12"))
        if (length(x[[nm]]) != 1)
            fail("p1, p2 and p12 must each be a scalar; ",
                 "to vary the prior across SNPs, use weights1/weights2")
    ## is.numeric() first, as a string compares as text and "0.01" would
    ## pass; then is.na(), as NA would stop with R's own message
    for (nm in c("p1", "p2", "p12")) {
        v <- x[[nm]]
        if (!is.numeric(v) || is.na(v) || v <= 0 || v >= 1)
            fail(nm, " must be a number above 0 and below 1; it is ", .shown(v))
    }
    ## p12 may equal either bound, but p1 * p2 can round above it: 0.2 * 0.2 is
    ## 0.04000000000000001, so eps lets p12 = 0.04 pass
    eps <- sqrt(.Machine$double.eps)
    if (any(x$p12 < x$p1 * x$p2 * (1 - eps)) || any(x$p12 > pmin(x$p1, x$p2) * (1 + eps)))
        fail("p12 must be at least p1 * p2 and at most the smaller of p1 and p2; it is ", x$p12,
             if (p12_default) " (the default)")
    for (nm in c("weights1", "weights2")) {
        w <- x[[nm]]
        if (is.null(w))
            next
        msg <- paste(nm, "must be finite numbers above 0 with no missing values")
        if (!length(w))
            fail(msg, "; it is empty")
        ## weights that are not numbers are refused at the first one, before
        ## w <= 0, which warns on a factor
        bad <- if (is.numeric(w)) which(!is.finite(w) | w <= 0) else 1L
        if (length(bad))
            fail(msg, "; weight ", bad[1], " is ", .shown(w[bad[1]]))
    }
    x
}

## Stops when x has an element whose name is not in known. what names the
## object in the message.
.known_names <- function(x, what, known, fail) {
    nm <- names(x)
    if (is.null(nm))
        nm <- character(length(x))
    extra <- nm[!nm %in% known]
    if (!length(extra))
        return(invisible(NULL))
    extra[extra == ""] <- "(unnamed)"
    fail(what, " has ", if (length(extra) == 1L) "an element" else "elements",
         " it doesn't take: ", paste(extra, collapse = ", "), "; a ", what, " holds ",
         paste(known[-length(known)], collapse = ", "), " and ", known[length(known)])
}

## A value for a message, with a string or factor in quotes, so "0.01"
## doesn't read as the number
.shown <- function(v) if (is.character(v) || is.factor(v)) paste0('"', v, '"') else v

##' Prior probabilities for a colocalisation analysis
##'
##' `coloc_prior()` sets the prior probabilities for [coloc()], which say how
##' likely any one SNP is, before the data are seen, to be causal for one
##' trait or for both. Change the defaults when you have a reason. Otherwise,
##' [coloc()] uses `coloc_prior()`'s defaults.
##'
##' `p1` is the prior probability that any one SNP is causal for trait 1
##' only, `p2` for trait 2 only, and `p12` for both. Each is a single number
##' above 0 and below 1, and `p12` must be at least `p1 * p2` and at most the
##' smaller of `p1` and `p2`. To let the prior vary across SNPs, give
##' weights, which scale it SNP by SNP.
##'
##' @param p1 the prior probability that any one SNP is causal for trait 1
##'   only
##' @param p2 the prior probability that any one SNP is causal for trait 2
##'   only
##' @param p12 the prior probability that any one SNP is causal for both
##'   traits
##' @param weights1 optional: one weight per SNP of trait 1, a finite number
##'   above 0, no `NA`
##' @param weights2 optional: one weight per SNP of trait 2, a finite number
##'   above 0, no `NA`
##' @return an object of class coloc_prior
##' @export
##' @examples
##' coloc_prior()                    # the defaults
##' coloc_prior(p12 = 1e-5)          # a larger p12
##' ## favour SNP 3 of 5 for trait 1, ten to one
##' coloc_prior(weights1 = c(1, 1, 10, 1, 1))
coloc_prior <- function(p1 = 1e-4, p2 = 1e-4, p12 = 5e-6,
                        weights1 = NULL, weights2 = NULL) {
    prior <- new_coloc_prior(p1, p2, p12, weights1, weights2, p12_default = missing(p12))
    ## advice when weights are given for both traits
    if (!is.null(weights1) && !is.null(weights2))
        warning("Prior weights specified for both traits.\n",
                "  The two weight vectors should be derived from independent sources of\n",
                "  information, i.e. not computed using the same method.")
    prior
}

##' Control parameters for a colocalisation analysis
##'
##' @param overlap.min the smallest proportion of each signal's posterior that
##'   must fall on the SNPs both traits share for the pair to be compared
##' @param trim_by_posterior whether to leave out of the comparison a pair of
##'   signals in which either signal has less than `overlap.min` of its
##'   posterior on the shared SNPs
##' @return an object of class coloc_control
##' @export
##' @examples
##' coloc_control()
##' ## compare pairs of signals even when only 10% of a signal's posterior
##' ## falls on SNPs the other trait has
##' coloc_control(overlap.min = 0.1)
coloc_control <- function(overlap.min = 0.5, trim_by_posterior = TRUE) {
    validate_coloc_control(
        structure(list(overlap.min = overlap.min, trim_by_posterior = trim_by_posterior),
                  class = "coloc_control")
    )
}

## Stops with a message for the first rule x breaks, and otherwise returns x.
## A control edited with $<- keeps its class, so coloc() will check it again.
validate_coloc_control <- function(x) {
    fail <- function(...) stop(..., call. = FALSE)
    if (!is.list(x))
        fail("control must be a list; it is ", .what_is(unclass(x)))
    .known_names(x, "control", c("overlap.min", "trim_by_posterior"), fail)
    ## is.na() before the comparisons, so an NA gets this message rather than
    ## R's "missing value where TRUE/FALSE needed". A missing element reads as
    ## NULL and gets the same message.
    v <- x[["overlap.min"]]
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v <= 0 || v > 1)
        fail("overlap.min must be a single number above 0 and at most 1")
    v <- x[["trim_by_posterior"]]
    if (!is.logical(v) || length(v) != 1 || is.na(v))
        fail("trim_by_posterior must be TRUE or FALSE")
    x
}

## The cap on a prior in a large region. With nsnps snps,
## nsnps * p is the prior that some snp is causal, and at 1 or above it leaves
## nothing for "no causal variant". p then becomes 1/(nsnps + 1), with a
## warning. suffix names the prior in the warning: "1", "2" or "12".
adjust_prior=function(p,nsnps,suffix="") {
    if(nsnps * p >= 1) { ## for very large regions
        warning(paste0("p",suffix," * nsnps >= 1, setting p",suffix,"=1/(nsnps + 1)"))
        1/(nsnps + 1)
    } else {
        p
    }
}
