## The arithmetic of the coloc posteriors: sums and differences on the log
## scale, and the posteriors of H0 to H4 from the log Bayes factors of two
## traits.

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
    ## not checked here, as the lengths will always match. coloc() will line
    ## up each trait's weights with its snps, and .coloc_engine() will pass
    ## l1, l2 and the weights cut to the same shared snps
    ## stopifnot(length(l2) == Q,
    ##           is.null(weights1) || length(weights1) == Q,
    ##           is.null(weights2) || length(weights2) == Q)
    ## each weight, scaled to average 1 over the snps, enters as a log offset
    ## to its snp's log Bayes factor; without weights the offset is 0
    lw1 <- if (is.null(weights1)) 0 else log(Q * weights1 / sum(weights1))
    lw2 <- if (is.null(weights2)) 0 else log(Q * weights2 / sum(weights2))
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
