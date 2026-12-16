## The arithmetic of the coloc posteriors: sums and differences on the log
## scale, and the posteriors of H0 to H4 from the log Bayes factors of two
## traits. .coloc_engine() computes those posteriors for each pair of signals.

##' Internal function, logsum
##'
##' This function calculates the log of the sum of the exponentiated
##' logs taking out the max, i.e. insuring that the sum is not Inf
##' @title logsum
##' @param x numeric vector
##' @return max(x) + log(sum(exp(x - max(x))))
##' @author Claudia Giambartolomei
##' @noRd
logsum <- function(x) {
    my.max <- max(x)                              ##take out the maximum value in log form
    my.res <- my.max + log(sum(exp(x - my.max )))
    return(my.res)
}

##' Internal function, logdiff
##'
##' This function calculates the log of the difference of the exponentiated
##' logs taking out the max, i.e. insuring that the difference is not negative
##' @title logdiff
##' @param x numeric
##' @param y numeric
##' @return max(x, y) + log(max(exp(x - max(x, y)) - exp(y - max(x, y)), 0))
##' @author Chris Wallace
##' @noRd
logdiff <- function(x,y) {
    my.max <- max(x,y)                              ##take out the maximum value in log form
    my.res <- my.max + log(max(exp(x - my.max) - exp(y-my.max), 0))
    return(my.res)
}


##' Internal function, calculate posterior probabilities for configurations, given logABFs for each SNP and prior probs
##'
##' Without weights every snp has the same prior. A trait's weights alter its
##' snps' priors: the weights are scaled to average 1 over the snps. With s1
##' and s2 a snp's scaled weights, its priors are p1 * s1 for trait 1,
##' p2 * s2 for trait 2, and p12 * s1 * s2 for both.
##' @title combine_abf
##' @param l1 log Bayes factors for trait 1, one per snp
##' @param l2 log Bayes factors for trait 2, for the same snps in the same
##'     order
##' @param p1 prior probability a snp is associated with trait 1
##' @param p2 prior probability a snp is associated with trait 2
##' @param p12 prior probability a snp is associated with both traits
##' @param weights1 weights for trait 1, one per snp, above 0, or NULL
##' @param weights2 the same for trait 2
##' @param quiet don't print posterior summary if TRUE. default=FALSE
##' @return named numeric vector of posterior probabilities
##' @author Claudia Giambartolomei, Chris Wallace, Jeffrey Pullin
##' @noRd
combine_abf <- function(l1, l2, p1, p2, p12, weights1 = NULL, weights2 = NULL,
                        quiet = FALSE) {
    Q <- length(l1)
    ## not checked here, as the lengths always match. coloc() lines up each
    ## trait's weights with its snps, and .coloc_engine() passes l1, l2 and
    ## the weights cut to the same shared snps
    ## stopifnot(length(l2) == Q,
    ##           is.null(weights1) || length(weights1) == Q,
    ##           is.null(weights2) || length(weights2) == Q)
    ## each weight, scaled to average 1 over the snps, enters as a log offset
    ## to its snp's log Bayes factor; without weights the offset is 0. The
    ## scaling is on the log scale, as the sum of large weights can overflow
    lw1 <- if (is.null(weights1)) 0 else log(Q) + log(weights1) - logsum(log(weights1))
    lw2 <- if (is.null(weights2)) 0 else log(Q) + log(weights2) - logsum(log(weights2))
    a1 <- l1 + lw1
    a2 <- l2 + lw2
    lsum <- l1 + l2 + lw1 + lw2
    lH0.abf <- 0
    lH1.abf <- log(p1) + logsum(a1)
    lH2.abf <- log(p2) + logsum(a2)
    lH3.abf <- log(p1) + log(p2) + logdiff(logsum(a1) + logsum(a2), logsum(lsum))
    lH4.abf <- log(p12) + logsum(lsum)

    all.abf <- c(lH0.abf, lH1.abf, lH2.abf, lH3.abf, lH4.abf)
    my.denom.log.abf <- logsum(all.abf)
    pp.abf <- exp(all.abf - my.denom.log.abf)
    names(pp.abf) <- paste("PP.H", (1:length(pp.abf)) - 1, ".abf", sep = "")
    if(!quiet) {
        print(signif(pp.abf,3))
        print(paste("PP abf for shared variant: ", signif(pp.abf["PP.H4.abf"],3)*100 , '%', sep=''))
    }
    return(pp.abf)
}

## ---------------------------------------------------------------------------
## .coloc_engine() compares each signal of trait 1 with each signal of trait
## 2, from their matrices of log Bayes factors, and returns a coloc_results.
## It sees only the matrices, so each trait's log Bayes factors can come from
## a different engine. It checks the class of each input, that each trait has a
## signal, that no log Bayes factor is too large, and that the two traits share
## a snp. coloc() is its only caller and checks the values of the other inputs,
## and that each weight vector has one weight for each snp of its trait, in the
## order of the matrix's columns other than null. idx1 and idx2 are row numbers,
## which coloc() maps to $idx.
## ---------------------------------------------------------------------------

.coloc_engine <- function(bf1, bf2, prior, overlap.min, trim_by_posterior, engines) {
    stopifnot(is.matrix(bf1), !is.null(colnames(bf1)),
              is.matrix(bf2), !is.null(colnames(bf2)),
              inherits(prior, "coloc_prior"), is.numeric(overlap.min),
              is.logical(trim_by_posterior))
    empty <- which(c(nrow(bf1), nrow(bf2)) == 0)
    if (length(empty))
        stop("trait ", empty[1], " has no signal; with SuSiE, this means no credible set",
             call. = FALSE)
    msgs <- character(0)
    ## each message is a warning, and is kept in $messages too, so a loop over
    ## many regions can read what happened without catching warnings
    note <- function(...) {
        m <- paste0(...)
        warning(m, call. = FALSE)
        msgs <<- c(msgs, m)
    }
    pairs_of <- function(k, n) paste(k, "of", n, if (n == 1L) "signal pair" else "signal pairs")

    ## each signal's log Bayes factors less its "null", without the null column
    no_null <- function(bf) {
        snps <- setdiff(colnames(bf), "null")
        if (length(snps) == ncol(bf))
            return(bf)
        bf[, snps, drop = FALSE] - bf[, "null"]
    }
    bf1 <- no_null(bf1)
    bf2 <- no_null(bf2)
    ## Posteriors get less accurate as the log Bayes factors get larger, because
    ## R rounds large numbers. Log Bayes factors from real data should be far
    ## below 1e8, so a larger value is probably a mistake in the data
    check_bf_size <- function(bf, trait) {
        bad <- bf[is.na(bf) | abs(bf) > 1e8]
        if (length(bad))
            stop("trait ", trait, " has a log Bayes factor of ", signif(bad[1], 3),
                 ", which is unrealistic; check the trait's beta and varbeta",
                 call. = FALSE)
    }
    check_bf_size(bf1, 1)
    check_bf_size(bf2, 2)
    n1 <- nrow(bf1)
    n2 <- nrow(bf2)
    shared <- intersect(colnames(bf1), colnames(bf2))
    if (!length(shared))
        stop("the two traits share no snp; their datasets may come from different regions, ",
             "or use different snp ids", call. = FALSE)
    in1 <- match(shared, colnames(bf1))
    in2 <- match(shared, colnames(bf2))

    ## every pair, in the order of idx1, then idx2
    i <- rep(seq_len(n1), each = n2)
    j <- rep(seq_len(n2), times = n1)
    np <- length(i)
    status <- rep("ok", np)
    ## each signal's own top snp, which a pair compared below replaces with
    ## its top shared snp
    hit1 <- colnames(bf1)[max.col(bf1, ties.method = "first")][i]
    hit2 <- colnames(bf2)[max.col(bf2, ties.method = "first")][j]
    pp <- matrix(NA_real_, np, 5L)
    cols <- rep(list(rep(NA_real_, length(shared))), np)

    ## the proportion of each signal's posterior on the shared snps, with
    ## each snp's prior weight; the scale of the weights cancels. When
    ## every snp is shared it is exactly 1, which two sums in different
    ## orders can miss in the last digit
    prop_shared <- function(bf, w, keep) {
        if (length(keep) == ncol(bf))
            return(rep(1, nrow(bf)))
        lw <- if (is.null(w)) 0 else log(w)
        apply(bf, 1, function(x) exp(logsum((x + lw)[keep]) - logsum(x + lw)))
    }
    if (trim_by_posterior) {
        prop1 <- prop_shared(bf1, prior$weights1, in1)
        prop2 <- prop_shared(bf2, prior$weights2, in2)
        status[prop1[i] < overlap.min | prop2[j] < overlap.min] <- "trimmed"
    }
    v1 <- prior$weights1[in1]
    v2 <- prior$weights2[in2]
    ## the scale of the weights cancels when each snp's posterior is worked
    ## out below
    lw <- (if (is.null(v1)) 0 else log(v1)) + (if (is.null(v2)) 0 else log(v2))
    for (k in which(status == "ok")) {
        l1 <- bf1[i[k], in1]
        l2 <- bf2[j[k], in2]
        hit1[k] <- shared[which.max(l1)]
        hit2[k] <- shared[which.max(l2)]
        pp[k, ] <- combine_abf(l1, l2, prior$p1, prior$p2, prior$p12, v1, v2, quiet = TRUE)
        lsum <- l1 + l2 + lw
        cols[[k]] <- unname(exp(lsum - logsum(lsum)))
    }
    trimmed <- sum(status == "trimmed")
    if (trimmed)
        note(pairs_of(trimmed, np), if (trimmed == 1L) " was" else " were",
             " trimmed, as less than overlap.min (", overlap.min,
             ") of a signal's posterior falls on the shared snps")

    summary <- data.table::data.table(
        status = status, nsnps = length(shared),
        hit1 = hit1, hit2 = hit2,
        PP.H0 = pp[, 1], PP.H1 = pp[, 2], PP.H2 = pp[, 3],
        PP.H3 = pp[, 4], PP.H4 = pp[, 5],
        idx1 = as.integer(i), idx2 = as.integer(j))
    names(cols) <- paste0("SNP.PP.H4.row", seq_along(cols))
    results <- data.table::as.data.table(c(list(snp = shared, position = rep(NA_real_, length(shared))),
                                           cols))
    ## each trait's weights on the shared snps, named by snp id
    if (!is.null(prior$weights1))
        prior$weights1 <- stats::setNames(prior$weights1[in1], shared)
    if (!is.null(prior$weights2))
        prior$weights2 <- stats::setNames(prior$weights2[in2], shared)
    structure(list(summary = summary, results = results, prior = prior,
                   messages = msgs, meta = list(engine = engines)),
              class = "coloc_results")
}
