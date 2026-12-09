## ---------------------------------------------------------------------------
## coloc(), which compares two traits' fine-mapping with .coloc_engine(). It
## takes two coloc_finemaps, or two coloc_datasets, which it fine-maps first.
## Around the engine it checks its inputs, lines each trait's weights up with
## its snps, caps the prior in a large region, and fills in what the engine
## doesn't know: each signal's idx, and the snps' positions.
## ---------------------------------------------------------------------------

##' Colocalisation of two traits
##'
##' `coloc()` asks whether two traits share a causal snp in a region. It
##' compares each signal of trait 1 with each signal of trait 2, and gives
##' the posterior probability of each of five hypotheses for the pair:
##'
##' * H0: neither trait has a causal snp in the region;
##' * H1: only trait 1 has one;
##' * H2: only trait 2 has one;
##' * H3: both traits have one, and they are different snps;
##' * H4: both traits share one causal snp.
##'
##' @section Inputs:
##' `x1` and `x2` are two `coloc_finemap`s, made with [finemap()] or
##' [as_coloc_finemap()], or two datasets, made with [coloc_dataset()] or
##' [as_coloc_dataset()]. One of each is an error. Two datasets are each
##' fine-mapped with [finemap()], using `engine` at its default settings. To
##' change an engine's settings, or to use a different engine for each trait,
##' call [finemap()] yourself and give `coloc()` the two `coloc_finemap`s.
##'
##' Each trait needs a signal to compare. With `engine = "susie"`, when SuSiE
##' finds no credible set in a dataset, `coloc()` warns and fine-maps that
##' dataset again with `"wakefield"`, which gives every dataset one signal.
##' `$meta` then gives that trait's engine as `"wakefield"`. When the dataset
##' lacks what Wakefield's ABF needs, `coloc()` stops. It also stops when a
##' `coloc_finemap` has no signal, so choose yourself how to fine-map that
##' trait.
##'
##' The two traits are matched by snp id alone, and only the snps both have
##' are compared. Two traits that share no snp are an error, as their datasets
##' may come from different regions or use different snp ids.
##'
##' A trait with a log Bayes factor more than 1e8 in size is an error too, as
##' its posteriors may not be accurate. Check its `beta` and `varbeta`.
##'
##' @section The prior:
##' `p1`, `p2` and `p12` are priors for one snp. Over a large region, the
##' prior that some snp is causal, `nsnps * p`, can reach 1, and leave nothing
##' for no causal snp. `coloc()` then caps `p1` at `1/(n1 + 1)`, where `n1` is
##' the number of trait 1's snps, `p2` likewise for trait 2, and `p12` for
##' the snps both traits have, each with a warning. When `p12` is then above
##' the smaller of `p1` and `p2`, it is set to that, with a warning.
##'
##' Weights in the prior must give each snp of the trait exactly one weight.
##' Named weights are matched to the trait's snp ids. Unnamed weights are
##' taken in the order of the trait's snps.
##'
##' @section Positions:
##' `$results` takes each snp's position from trait 1, or from trait 2 where
##' trait 1 has none. When both have one and they differ, `coloc()` warns, as
##' the two datasets may use different genome builds.
##'
##' @param x1 trait 1, a `coloc_finemap` or a dataset
##' @param x2 trait 2, of the same class as `x1`
##' @param engine the fine-mapping method for two datasets, `"wakefield"` or
##'   `"susie"`, as in [finemap()]. Given with two `coloc_finemap`s, it is
##'   ignored, with a warning
##' @param prior the prior probabilities, made with [coloc_prior()]
##' @param overlap.min the smallest proportion of each signal's posterior that
##'   must fall on the snps both traits share for the pair to be compared, a
##'   number above 0 and at most 1
##' @param trim_by_posterior `TRUE` to compare only the pairs that reach
##'   `overlap.min`, or `FALSE` to compare every pair
##' @return A list of class `"coloc_results"` with these elements:
##'
##' * `summary`: a data.table with one row for each pair of signals, in the
##'   order of trait 1's signals, then trait 2's. Its columns are `status`,
##'   `nsnps`, the number of shared snps, `hit1` and `hit2`, the top snp of
##'   each signal by log Bayes factor, whatever the prior weights, `PP.H0` to
##'   `PP.H4`, and `idx1` and `idx2`, each signal's number in its
##'   `coloc_finemap`'s `idx`, such as its SuSiE credible set.
##' * `results`: a data.table with one row for each shared snp: `snp`,
##'   `position`, and `SNP.PP.H4.row<k>` for each pair, k being the pair's row
##'   of `summary`, with each snp's posterior of being the pair's shared
##'   causal snp under H4. `position` is `NA` where neither trait gives one.
##' * `prior`: the [coloc_prior()] as used, with `p1`, `p2` and `p12` after
##'   the cap, and any weights on the shared snps, named by snp id in the
##'   order of `results$snp`.
##' * `messages`: the warnings given while `coloc()` ran, in order, or
##'   `character(0)`. A loop over many regions can read them without catching
##'   warnings.
##' * `meta`: `list(engine = c(<trait 1's engine>, <trait 2's engine>))`.
##'
##' `status` says what happened to each pair:
##'
##' * `"ok"`: the pair was compared. `hit1` and `hit2` are the top shared
##'   snps.
##' * `"trimmed"`: the pair didn't reach `overlap.min`, so it was not compared
##'   and has no posteriors. `hit1` and `hit2` are each signal's own top snp,
##'   which the other trait may not have.
##'
##' Don't reorder `summary`, for example by sorting it on `PP.H4`. The columns
##' `SNP.PP.H4.row<k>` would then belong to other pairs, with no error. A
##' selection of rows is renumbered too, so keep the row numbers, such as
##' `k <- which(res$summary$status == "ok")`, and read the columns
##' `paste0("SNP.PP.H4.row", k)`.
##' @references Giambartolomei C et al (2014). Bayesian test for
##'   colocalisation between pairs of genetic association studies using
##'   summary statistics. PLOS Genetics 10(5), e1004383.
##'   \doi{10.1371/journal.pgen.1004383}
##'
##' Wallace C (2021). A more accurate method for colocalisation analysis
##' allowing for multiple causal variants. PLOS Genetics 17(9), e1009440.
##' \doi{10.1371/journal.pgen.1009440}
##' @seealso [finemap()], [coloc_prior()]
##' @export
##' @examples
##' D1 <- as_coloc_dataset(coloc_test_data$D1)
##' D2 <- as_coloc_dataset(coloc_test_data$D2)
##'
##' ## two datasets, each with at most one causal snp
##' res <- coloc(D1, D2)
##' res
##' res$summary$PP.H4
##'
##' ## the same two traits, from their coloc_finemaps, with a larger p12
##' f1 <- finemap(D1)
##' f2 <- finemap(D2)
##' coloc(f1, f2, prior = coloc_prior(p12 = 1e-5))
##'
##' if (requireNamespace("susieR", quietly = TRUE)) {
##'     D3 <- as_coloc_dataset(coloc_test_data$D3)
##'     D4 <- as_coloc_dataset(coloc_test_data$D4)
##'     ## SuSiE finds two credible sets in D3 and one in D4: two pairs
##'     res2 <- coloc(D3, D4, engine = "susie")
##'     res2$summary
##' }
coloc <- function(x1, x2, engine = c("wakefield", "susie"), prior = coloc_prior(),
                  overlap.min = 0.5, trim_by_posterior = TRUE) {
    engine_given <- !missing(engine)
    engine <- match.arg(engine)
    fail <- function(...) stop(..., call. = FALSE)
    ## every warning from here on is given, and kept in $messages too
    msgs <- character(0)
    res <- withCallingHandlers(warning = function(w) msgs <<- c(msgs, conditionMessage(w)), {
        if (!inherits(prior, "coloc_prior"))
            fail("prior is ", .what_is(prior), ", not a coloc_prior; make one with coloc_prior()")
        validate_coloc_prior(prior)
        ## is.na() before the comparisons, so an NA gets this message rather than
        ## R's "missing value where TRUE/FALSE needed"
        if (!is.numeric(overlap.min) || length(overlap.min) != 1 || is.na(overlap.min) ||
            overlap.min <= 0 || overlap.min > 1)
            fail("overlap.min must be a single number above 0 and at most 1")
        if (!is.logical(trim_by_posterior) || length(trim_by_posterior) != 1 ||
            is.na(trim_by_posterior))
            fail("trim_by_posterior must be TRUE or FALSE")

        kind <- c(.coloc_kind(x1), .coloc_kind(x2))
        for (k in 1:2)
            if (is.na(kind[k]))
                fail("x", k, " is ", .what_is(if (k == 1L) x1 else x2), "; coloc() takes two ",
                     "coloc_finemaps, made with finemap() or as_coloc_finemap(), or two ",
                     "coloc_datasets, made with coloc_dataset() or as_coloc_dataset()")
        if (kind[1] != kind[2])
            fail("x1 is a ", kind[1], " and x2 a ", kind[2],
                 "; coloc() takes two coloc_finemaps, or two coloc_datasets")

        if (kind[1] == "coloc_dataset") {
            x1 <- .finemap_dataset(x1, engine, 1L)
            x2 <- .finemap_dataset(x2, engine, 2L)
        } else {
            if (engine_given)
                warning("engine applies only to two coloc_datasets; ",
                        "it is ignored for two coloc_finemaps", call. = FALSE)
            ## a coloc_finemap edited with $<- keeps its class
            for (k in 1:2) {
                x <- if (k == 1L) x1 else x2
                tryCatch(validate_coloc_finemap(x), error = function(e)
                    fail("finemap ", k, ": ", conditionMessage(e)))
                if (!nrow(x$bf))
                    fail("finemap ", k, ": bf has no rows, so there is no signal to colocalise; ",
                         "with SuSiE, this means no credible set")
            }
        }
        for (k in 1:2) {
            pos <- (if (k == 1L) x1 else x2)$snps[["position"]]
            if (!is.null(pos) && !is.numeric(pos))
                fail(sub("coloc_", "", kind[k]), " ", k, ": position must be numbers; it is ",
                     .what_is(pos))
        }

        ## [<- with list() keeps an element that is NULL, where $<- would drop it
        prior["weights1"] <- list(.line_up_weights(prior$weights1, x1$snps$snp, 1L))
        prior["weights2"] <- list(.line_up_weights(prior$weights2, x2$snps$snp, 2L))
        ## cap the prior for the number of snps. adjust_prior() caps p1, p2 and
        ## p12 one at a time, which can leave p12 above a capped p1 or p2, where
        ## validate_coloc_prior() would refuse it
        prior$p1 <- adjust_prior(prior$p1, nrow(x1$snps), "1")
        prior$p2 <- adjust_prior(prior$p2, nrow(x2$snps), "2")
        prior$p12 <- adjust_prior(prior$p12, length(intersect(x1$snps$snp, x2$snps$snp)), "12")
        top <- min(prior$p1, prior$p2)
        if (prior$p12 > top) {
            warning("p12 > min(p1, p2) after the cap, setting p12=min(p1, p2)", call. = FALSE)
            prior$p12 <- top
        }

        res <- .coloc_engine(x1$bf, x2$bf, prior, overlap.min, trim_by_posterior,
                             c(x1$engine, x2$engine))

        ## the engine numbers each trait's signals by their rows in bf. set()
        ## changes a column in place: [[<- on a data.table copies it, and a
        ## later := on the copy warns
        data.table::set(res$summary, j = "idx1", value = x1$idx[res$summary$idx1])
        data.table::set(res$summary, j = "idx2", value = x2$idx[res$summary$idx2])
        data.table::set(res$results, j = "position",
                        value = .shared_positions(res$results$snp, x1, x2))
        res
    })
    res$messages <- msgs
    res
}

## "coloc_finemap", "coloc_dataset", or NA for anything else
.coloc_kind <- function(x) {
    if (inherits(x, "coloc_finemap"))
        "coloc_finemap"
    else if (inherits(x, "coloc_dataset"))
        "coloc_dataset"
    else
        NA_character_
}

## finemap() on dataset k, with "dataset k: " at the start of its errors and
## warnings. When SuSiE finds no credible set, dataset k is fine-mapped again
## with Wakefield's ABF, which gives every dataset one signal
.finemap_dataset <- function(x, engine, k) {
    at <- paste0("dataset ", k, ": ")
    withCallingHandlers(
        tryCatch({
            f <- finemap(x, engine = engine)
            ## only SuSiE gives no rows
            if (!nrow(f$bf)) {
                warning("SuSiE found no credible set, so coloc() fine-maps this dataset with ",
                        "Wakefield's ABF instead", call. = FALSE)
                f <- tryCatch(finemap(x, engine = "wakefield"), error = function(e)
                    stop("SuSiE found no credible set, so coloc() tried Wakefield's ABF, which ",
                         "can't fine-map this dataset: ", conditionMessage(e), call. = FALSE))
            }
            f
        }, error = function(e) stop(at, conditionMessage(e), call. = FALSE)),
        warning = function(w) {
            warning(at, conditionMessage(w), call. = FALSE)
            invokeRestart("muffleWarning")
        }
    )
}

## Trait k's weights in the order of its snps. Named weights are matched by
## name; unnamed ones are taken in snp order, as the engine reads them by
## position and a weight vector in another order would go to other snps.
.line_up_weights <- function(w, snps, k) {
    if (is.null(w))
        return(NULL)
    fail <- function(...) stop(..., call. = FALSE)
    nm <- paste0("weights", k)
    given <- names(w)
    if (is.null(given)) {
        if (length(w) != length(snps))
            fail(nm, " has ", length(w), if (length(w) == 1L) " weight" else " weights",
                 ", but trait ", k, " has ", length(snps), " snps; give one weight per snp, ",
                 "in the order of the trait's snps, or name each weight by its snp id")
        return(w)
    }
    ## an empty name counts as a name, of no snp
    bad <- which(!given %in% snps)
    if (length(bad)) {
        name <- given[bad[1]]
        fail(nm, " names ", if (is.na(name)) "NA" else if (name == "") '""' else name,
             ", which is not a snp of trait ", k)
    }
    dup <- anyDuplicated(given)
    if (dup > 0L)
        fail(nm, " names ", given[dup], " twice")
    lacks <- which(!snps %in% given)
    if (length(lacks))
        fail(nm, " has no weight for ", snps[lacks[1]], ", a snp of trait ", k)
    w[match(snps, given)]
}

## The position of each of the shared snps, from trait 1, or from trait 2
## where trait 1 has none, with a warning when both have one and they differ
.shared_positions <- function(snp, x1, x2) {
    pos_of <- function(x) {
        pos <- x$snps[["position"]]
        if (is.null(pos))
            rep(NA_real_, length(snp))
        else
            as.numeric(pos)[match(snp, x$snps$snp)]
    }
    pos1 <- pos_of(x1)
    pos2 <- pos_of(x2)
    differ <- which(!is.na(pos1) & !is.na(pos2) & pos1 != pos2)
    if (length(differ)) {
        i <- differ[1]
        shown <- function(v) format(v, scientific = FALSE, trim = TRUE)
        warning("position differs between the two traits at ", length(differ), " of ",
                length(snp), " shared snps (first: ", snp[i], ", ", shown(pos1[i]), " in trait 1 and ",
                shown(pos2[i]), " in trait 2); $results uses trait 1's. ",
                "The two datasets may use different genome builds", call. = FALSE)
    }
    gap <- is.na(pos1)
    pos1[gap] <- pos2[gap]
    pos1
}
