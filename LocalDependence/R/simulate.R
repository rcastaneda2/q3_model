#' Simulate Item Responses with Local Dependence
#'
#' Generates dichotomous responses from a two-parameter logistic model in which a
#' chosen set of items can depend on more than the main ability.
#'
#' @details
#' There are two ways to add local dependence, and both can be used at once:
#' \itemize{
#'   \item \code{rho}: the suspect items measure a second trait that correlates
#'     \code{rho} with the main one. This is the design of Castaneda (2017), who
#'     used 1 for no dependence, .50 for mild and .20 for strong dependence.
#'   \item \code{loading}: the suspect items also load on a separate trait shared
#'     only by them, as in a bifactor model. 0 means no dependence.
#' }
#' With the defaults, the items are locally independent. Discriminations are drawn
#' from a normal distribution with mean 1.7 and standard deviation 0.3, and
#' difficulties from a normal distribution with mean 0 and standard deviation 1.5.
#'
#' @param n Number of persons.
#' @param items Number of items.
#' @param ld_items Positions of the items that share a source of dependence.
#' @param rho Correlation between the main trait and the trait measured by the
#'   suspect items.
#' @param loading Loading of the suspect items on a separate shared trait.
#' @return A list with \code{data} (the response matrix), \code{theta} (the main
#'   trait), and the item parameters \code{a} and \code{b}.
#' @references
#' Castaneda, R. (2017). \emph{A model-building approach to assessing Q3 values
#' for local item dependence} (Doctoral dissertation, University of California,
#' Merced). \url{https://escholarship.org/uc/item/8ng907hx}
#' @seealso \code{\link{run_ld_simulation}}
#' @examples
#' set.seed(1)
#' sim <- simulate_ld_data(n = 500, items = 10, ld_items = 1:3, rho = 0.2)
#' round(yens_q3(sim$data, sim$theta, sim$a, sim$b)[1:5, 1:5], 2)
#' @export
simulate_ld_data <- function(n = 1000, items = 15, ld_items = 1:2, rho = 1,
                             loading = 0) {
  if (!is_count(n, 2) || !is_count(items, 3)) {
    stop("`n` must be at least 2 and `items` at least 3.", call. = FALSE)
  }
  if (!is.numeric(ld_items) || !all(ld_items %in% seq_len(items)) ||
      length(unique(ld_items)) < 2L) {
    stop("`ld_items` must be the positions of at least two items.", call. = FALSE)
  }
  if (!is.numeric(rho) || length(rho) != 1L || is.na(rho) || abs(rho) > 1) {
    stop("`rho` must be a single number between -1 and 1.", call. = FALSE)
  }
  if (!is.numeric(loading) || length(loading) != 1L || !is.finite(loading)) {
    stop("`loading` must be a single number.", call. = FALSE)
  }

  a <- pmax(rnorm(items, 1.7, 0.3), 0.2)
  b <- rnorm(items, 0, 1.5)
  theta <- rnorm(n)
  trait <- matrix(theta, n, items)
  trait[, ld_items] <- rho * theta + sqrt(1 - rho^2) * rnorm(n)
  logit <- sweep(sweep(trait, 2L, b), 2L, a, "*")
  logit[, ld_items] <- logit[, ld_items] + loading * rnorm(n)

  data <- 1 * (matrix(runif(n * items), n) < plogis(logit))
  colnames(data) <- paste0("I", seq_len(items))
  list(data = data, theta = theta, a = a, b = b)
}

#' Simulate Error Rates and Power of Local Dependence Methods
#'
#' Repeatedly simulates a test, estimates a 2PL model, and applies each method
#' in the package, to show how often each one reports local dependence.
#'
#' @details
#' The model-building approach tests the whole set of suspect items. The other
#' methods test one pair at a time, so they are evaluated on the first two suspect
#' items with no adjustment for multiple testing.
#'
#' When the items are locally independent (\code{rho = 1} and
#' \code{loading = 0}), the rejection rate is the Type I error rate and should be
#' close to \code{alpha}. Otherwise it is the power.
#'
#' Each replication estimates the item parameters, which requires the \pkg{mirt}
#' package and takes about a second. Replications in which estimation fails are
#' dropped and counted in \code{failed}.
#'
#' @inheritParams simulate_ld_data
#' @param reps Number of replications.
#' @param alpha Significance level.
#' @param progress An optional function called after each replication with the
#'   number completed and the total.
#' @return A list containing \code{rates}, a data frame with the rejection rate of
#'   each method and its 95\% Wilson confidence limits; \code{p_values}, a data
#'   frame with one row per successful replication; \code{estimate}, the mean
#'   increase in transformed Q3 for the suspect items; and \code{failed}, the
#'   number of failed replications.
#' @seealso \code{\link{run_ld_app}} for an interactive version.
#' @examplesIf requireNamespace("mirt", quietly = TRUE)
#' set.seed(1)
#' run_ld_simulation(reps = 2, n = 300, items = 8, rho = 0.2)$rates
#' @export
run_ld_simulation <- function(reps = 100, n = 1000, items = 15, ld_items = 1:2,
                              rho = 1, loading = 0, alpha = 0.05,
                              progress = NULL) {
  need_package("mirt")
  if (!is_count(reps, 1)) stop("`reps` must be a positive whole number.", call. = FALSE)
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("`alpha` must be between 0 and 1.", call. = FALSE)
  }
  simulate_ld_data(10, items, ld_items, rho, loading) # validate before looping

  i <- ld_items[1L]
  j <- ld_items[2L]
  one <- function() {
    x <- simulate_ld_data(n, items, ld_items, rho, loading)$data
    fit <- fit_irt(x)
    model <- castaneda_q3_model(yens_q3(x, fit$theta, fit$a, fit$b), n, list(ld_items))
    ld <- chen_thissen_ld(x, fit$a, fit$b)
    pair <- x[, c(i, j)]
    total <- rowSums(x)
    c(
      "Model-building (QM)" = model$QM_p,
      "LD-X2" = ld$X2_p[i, j],
      "LD-G2" = ld$G2_p[i, j],
      "Mantel-Haenszel" = mantel_haenszel(pair, total)$p[1L, 2L],
      "Exact test" = fishers_exact(pair, total)[1L, 2L],
      estimate = model$beta[[2L]]
    )
  }
  out <- vector("list", reps)
  for (r in seq_len(reps)) {
    res <- tryCatch(one(), error = function(e) NULL)
    if (!is.null(res)) out[[r]] <- res
    if (!is.null(progress)) progress(r, reps)
  }
  out <- do.call(rbind, out)
  if (is.null(out)) {
    stop("The IRT model could not be estimated in any replication. Try more persons.",
         call. = FALSE)
  }

  p <- out[, colnames(out) != "estimate", drop = FALSE]
  valid <- colSums(!is.na(p))
  hits <- colSums(p < alpha, na.rm = TRUE)
  ci <- wilson_ci(hits, valid)
  list(
    rates = data.frame(method = colnames(p), rate = hits / valid,
                       lower = ci$lower, upper = ci$upper, row.names = NULL),
    p_values = as.data.frame(p),
    estimate = mean(out[, "estimate"]),
    failed = reps - nrow(out)
  )
}

wilson_ci <- function(x, n) {
  z <- qnorm(0.975)
  p <- x / n
  mid <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  list(lower = pmax(0, mid - half), upper = pmin(1, mid + half))
}

is_count <- function(x, min) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= min && x == round(x)
}

need_package <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("This function needs the %s package: install.packages(\"%s\")",
                 pkg, pkg), call. = FALSE)
  }
}

# Estimate a 2PL (two categories) or graded response model with mirt and return
# parameters in this package's format.
fit_irt <- function(data) {
  n_cat <- apply(data, 2L, function(x) length(unique(x[!is.na(x)])))
  top <- apply(data, 2L, max, na.rm = TRUE)
  bad <- n_cat < 2L | top != n_cat - 1
  if (any(bad)) {
    stop("These items are constant or skip a response category: ",
         paste(colnames(data)[bad], collapse = ", "),
         ". Responses must be coded 0, 1, ... with every category used.",
         call. = FALSE)
  }
  fit <- mirt::mirt(data, 1, ifelse(n_cat > 2L, "graded", "2PL"), verbose = FALSE)
  if (!mirt::extract.mirt(fit, "converged")) {
    stop("The IRT model did not converge.", call. = FALSE)
  }
  par <- mirt::coef(fit, IRTpars = TRUE, simplify = TRUE)$items
  b <- par[, grep("^b[0-9]+$", colnames(par)), drop = FALSE]
  if (!ncol(b)) {
    b <- par[, "b", drop = FALSE]
  } else if ("b" %in% colnames(par)) {
    b[n_cat == 2L, 1L] <- par[n_cat == 2L, "b"]
  }
  list(a = par[, "a"], b = b, theta = mirt::fscores(fit)[, 1L])
}
