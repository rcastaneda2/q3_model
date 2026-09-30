#' Chen & Thissen's LD Statistic
#'
#' Computes Chen & Thissen's LD statistics (LD-X2 and LD-G2).
#'
#' @param model A fitted mirt model.
#' @return A matrix/object of LD statistics.
#' @export
chen_thissen_ld <- function(model) {
  if (!requireNamespace("mirt", quietly = TRUE)) {
    stop("Package 'mirt' is required for this function.")
  }
  mirt::residuals(model, type = "LD")
}
