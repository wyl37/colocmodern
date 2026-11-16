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
##' @title combine.abf
##' @param l1 log Bayes factors for trait 1, one per snp
##' @param l2 log Bayes factors for trait 2, for the same snps in the same
##'     order
##' @param p1 prior probability a snp is associated with trait 1
##' @param p2 prior probability a snp is associated with trait 2
##' @param p12 prior probability a snp is associated with both traits
##' @param quiet don't print posterior summary if TRUE. default=FALSE
##' @return named numeric vector of posterior probabilities
##' @author Claudia Giambartolomei, Chris Wallace
##' @noRd
combine.abf <- function(l1, l2, p1, p2, p12, quiet=FALSE) {
    stopifnot(length(l1)==length(l2))
    lsum <- l1 + l2
    lH0.abf <- 0
    lH1.abf <- log(p1) + logsum(l1)
    lH2.abf <- log(p2) + logsum(l2)
    lH3.abf <- log(p1) + log(p2) + logdiff(logsum(l1) + logsum(l2), logsum(lsum))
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

##' Internal function, combine.abf() with a prior that varies by snp
##'
##' Each trait's weights are scaled to average 1 over the snps, so a snp's
##' prior for trait 1 is p1 times its scaled weight. Its prior for both
##' traits keeps the ratio p12 / (p1 * p2) to the product of its two priors.
##' Without weights the posteriors are those of combine.abf().
##' @title combine_abf_weighted
##' @inheritParams combine.abf
##' @param prior_weights1 weights for trait 1, one per snp, above 0, or NULL
##'     for the same prior at every snp
##' @param prior_weights2 the same for trait 2
##' @return named numeric vector of posterior probabilities
##' @author Jeffrey Pullin
##' @noRd
combine_abf_weighted <- function(l1, l2, p1, p2, p12,
                                prior_weights1, prior_weights2,
                                quiet = FALSE) {

  stopifnot(length(l1) == length(l2))

  Q <- length(l1)

  if (is.null(prior_weights1)) {
    p1_vec <- rep(p1, Q)
  } else {
    prior_weights1 <- prior_weights1 / sum(prior_weights1)
    p1_vec <- Q * p1 * prior_weights1
  }

  if (is.null(prior_weights2)) {
    p2_vec <- rep(p2, Q)
  } else {
    prior_weights2 <- prior_weights2 / sum(prior_weights2)
    p2_vec <- Q * p2 * prior_weights2
  }

  stopifnot(length(p1_vec) == length(p2_vec))
  stopifnot(length(p1_vec) == length(l1))

  p12_vec <- p1_vec * p2_vec * (p12 / (p1 * p2))

  lsum <- l1 + l2
  lH0_abf <- 0
  lH1_abf <- logsum(log(p1_vec) + l1)
  lH2_abf <- logsum(log(p2_vec) + l2)
  lH3_abf <- logdiff(logsum(log(p1_vec) + l1) + logsum(log(p2_vec) + l2),
                     logsum(log(p1_vec) + log(p2_vec) + lsum))
  lH4_abf <- logsum(log(p12_vec) + lsum)

  all_abf <- c(lH0_abf, lH1_abf, lH2_abf, lH3_abf, lH4_abf)
  denom_log_abf <- logsum(all_abf)
  pp_abf <- exp(all_abf - denom_log_abf)
  names(pp_abf) <- paste0("PP.H", (1:length(pp_abf)) - 1, ".abf")

  if(!quiet) {
    print(signif(pp_abf,3))
    print(paste("PP abf for shared variant: ", signif(pp_abf["PP.H4.abf"],3) * 100 ,
                "%", sep = ""))
  }

  pp_abf
}
