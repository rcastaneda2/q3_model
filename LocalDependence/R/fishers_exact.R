#' Exact Test for Local Dependence
#'
#' An exact version of \code{\link{mantel_haenszel}} for small samples. Tests each
#' pair of dichotomous items for association within groups of persons of similar
#' ability, using the extension of Fisher's exact test to stratified tables.
#'
#' @details
#' With several strata, the p-value comes from the exact conditional test in
#' \code{\link[stats]{mantelhaen.test}}. With one stratum, this is Fisher's exact
#' test.
#'
#' Fisher's exact test on the unstratified table of two items is not a test of
#' local independence. Any two items that measure the same ability are associated
#' overall, so it rejects for nearly every pair on a sound test. The responses are
#' therefore always stratified.
#'
#' See the details of \code{\link{mantel_haenszel}} for why the default tests only
#' for positive association. The p-values are not adjusted for the number of pairs
#' tested.
#'
#' @inheritParams mantel_haenszel
#' @return A symmetric item-by-item matrix of p-values. Pairs with no informative
#'   strata are \code{NA}.
#' @seealso \code{\link{mantel_haenszel}}, which is faster for large samples.
#' @examples
#' set.seed(1)
#' theta <- rnorm(150)
#' p <- plogis(1.5 * outer(theta, seq(-1.5, 1.5, length.out = 8), "-"))
#' x <- 1 * (matrix(runif(length(p)), nrow(p)) < p)
#' x[, 2] <- ifelse(runif(150) < 0.7, x[, 1], x[, 2]) # item 2 often copies item 1
#' round(fishers_exact(x), 3)
#' @export
fishers_exact <- function(data, strata = NULL,
                          alternative = c("greater", "two.sided", "less")) {
  alternative <- match.arg(alternative)
  data <- check_responses(data, binary = TRUE)
  strata <- check_strata(data, strata)

  pairwise(colnames(data), function(i, j) {
    tab <- pair_table(data[, i], data[, j], strata)
    S <- dim(tab)[3L]
    if (S == 0L) return(NA_real_)
    if (S == 1L) {
      return(fisher.test(tab[, , 1L], alternative = alternative)$p.value)
    }
    mantelhaen.test(tab, alternative = alternative, exact = TRUE)$p.value
  })
}
