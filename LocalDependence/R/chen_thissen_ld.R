#' Chen and Thissen's LD-X2 and LD-G2 Statistics
#'
#' Compares the observed two-way table of each item pair with the table expected
#' under a unidimensional IRT model, using the Pearson (LD-X2) and likelihood
#' ratio (LD-G2) statistics of Chen and Thissen (1997).
#'
#' @details
#' Expected cell probabilities are marginal: the product of the two items'
#' response probabilities is integrated over a normal ability distribution by
#' numerical quadrature. Person estimates are not used. The ability distribution
#' must be the one under which the items were calibrated, which is standard
#' normal in most software.
#'
#' The p-values use a chi-square distribution with
#' \eqn{(K_i - 1)(K_j - 1)}{(Ki - 1)(Kj - 1)} degrees of freedom, where
#' \eqn{K}{K} is the number of categories (1 degree of freedom for a pair of
#' dichotomous items). They are meaningful only if the item parameters were
#' estimated from the same responses, in which case they are conservative. With
#' parameters from another source, such as an item bank or the true values in a
#' simulation, the test rejects far too often. No adjustment is made for the
#' number of pairs tested; see \code{\link[stats]{p.adjust}}.
#'
#' See \code{\link{yens_q3}} for the item parameterization, including polytomous
#' items.
#'
#' @inheritParams yens_q3
#' @param mean,sd Mean and standard deviation of the ability distribution.
#' @param n_quad Number of quadrature points, spread evenly over six standard
#'   deviations on either side of the mean.
#' @return A list of symmetric item-by-item matrices: \code{X2} and \code{G2}
#'   (the statistics), \code{df} (degrees of freedom), and \code{X2_p} and
#'   \code{G2_p} (p-values).
#' @references
#' Chen, W.-H., & Thissen, D. (1997). Local dependence indexes for item pairs
#' using item response theory. \emph{Journal of Educational and Behavioral
#' Statistics, 22}(3), 265-289. \doi{10.3102/10769986022003265}
#' @examples
#' set.seed(1)
#' a <- rep(1.5, 6)
#' b <- seq(-1.5, 1.5, length.out = 6)
#' theta <- rnorm(500)
#' p <- plogis(sweep(outer(theta, b, "-"), 2, a, "*"))
#' x <- 1 * (matrix(runif(length(p)), nrow(p)) < p)
#' ld <- chen_thissen_ld(x, a, b)
#' round(ld$X2, 2)
#' round(ld$X2_p, 3)
#' @export
chen_thissen_ld <- function(data, a, b, c = rep(0, length(a)),
                            mean = 0, sd = 1, n_quad = 61) {
  data <- check_responses(data)
  par <- check_items(data, a, b, c)
  if (!is.numeric(mean) || length(mean) != 1L || !is.finite(mean) ||
      !is.numeric(sd) || length(sd) != 1L || !is.finite(sd) || sd <= 0) {
    stop("`mean` and `sd` must be single numbers, with `sd` positive.", call. = FALSE)
  }
  if (!is.numeric(n_quad) || length(n_quad) != 1L || is.na(n_quad) || n_quad < 10) {
    stop("`n_quad` must be at least 10.", call. = FALSE)
  }

  z <- seq(-6, 6, length.out = n_quad)
  w <- dnorm(z) / sum(dnorm(z))
  probs <- lapply(seq_len(ncol(data)), function(j) {
    category_probs(mean + sd * z, par$a[j], par$b[j, ], par$c[j])
  })

  items <- colnames(data)
  ld_stat <- function(stat) {
    pairwise(items, function(i, j) {
      Ki <- par$n_thr[i] + 1L
      Kj <- par$n_thr[j] + 1L
      cell <- 1 + data[, i] + Ki * data[, j]
      O <- tabulate(cell[!is.na(cell)], Ki * Kj)
      if (sum(O) == 0) return(NA_real_)
      stat(O, sum(O) * as.vector(crossprod(probs[[i]], w * probs[[j]])))
    })
  }
  X2 <- ld_stat(function(O, E) sum((O - E)^2 / E))
  # Cells with no observations contribute 0 to G2
  G2 <- ld_stat(function(O, E) 2 * sum(ifelse(O > 0, O * log(pmax(O, 1) / E), 0)))
  df <- pairwise(items, function(i, j) par$n_thr[i] * par$n_thr[j])

  list(
    X2 = X2, G2 = G2, df = df,
    X2_p = pchisq(X2, df, lower.tail = FALSE),
    G2_p = pchisq(G2, df, lower.tail = FALSE)
  )
}
