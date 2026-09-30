#' Yen's Q3 Statistic
#'
#' Computes Yen's Q3 statistic for local item dependence.
#'
#' @param model A fitted mirt model.
#' @return A matrix of Q3 statistics.
#' @export
yens_q3 <- function(model) {
  if (!requireNamespace("mirt", quietly = TRUE)) {
    stop("Package 'mirt' is required for this function.")
  }
  mirt::residuals(model, type = "Q3")
}
