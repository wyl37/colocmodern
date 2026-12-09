## The coloc_results class: what coloc() returns for two traits, one row of
## $summary per signal pair, and one row of $results per shared snp. The help
## of coloc() describes each element.

##' @export
print.coloc_results <- function(x, ...) {
    s <- x[["summary"]]
    prior <- x[["prior"]]
    n <- nrow(s)
    cat("coloc results: ", paste(x[["meta"]][["engine"]], collapse = " and "), ", ",
        n, if (n == 1L) " signal pair" else " signal pairs", "\n", sep = "")
    w <- c(!is.null(prior[["weights1"]]), !is.null(prior[["weights2"]]))
    cat("  prior: p1 = ", format(signif(prior[["p1"]], 3)),
        ", p2 = ", format(signif(prior[["p2"]], 3)),
        ", p12 = ", format(signif(prior[["p12"]], 3)),
        if (all(w)) ", with weights for both traits"
        else if (w[1]) ", with weights for trait 1"
        else if (w[2]) ", with weights for trait 2",
        "\n", sep = "")
    print(s, class = FALSE)
    for (m in x[["messages"]])
        cat("  message: ", m, "\n", sep = "")
    invisible(x)
}
