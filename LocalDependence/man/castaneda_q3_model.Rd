% Documentation for this function is maintained in R/castaneda_q3.R
\name{castaneda_q3_model}
\alias{castaneda_q3_model}
\title{Castaneda's Model-Building Approach to Q3}
\usage{
castaneda_q3_model(q3_mat, N, moderator,
                   structure = c("simple", "complex"),
                   method = c("REML", "DL", "FE"))
}
\arguments{
\item{q3_mat}{A symmetric matrix of Q3 values, for example from
  \code{\link{yens_q3}}, or from \code{residuals(fit, type = "Q3")} for a model
  fitted with \pkg{mirt}.}

\item{N}{The number of persons used to compute the Q3 values. If responses are
  missing, this can be a matrix with the number of persons for each item pair,
  as computed by \code{crossprod(!is.na(data))}.}

\item{moderator}{The item pairs suspected of local dependence. Either a list
  of item groups, or a numeric vector or matrix with one value or row per item
  pair in the order of \code{q3_mat[upper.tri(q3_mat)]}, such as the result of
  \code{\link{ld_moderators}}.}

\item{structure}{Passed to \code{\link{ld_moderators}} when \code{moderator} is
  a list; ignored otherwise.}

\item{method}{The estimator: \code{"REML"} (the default), \code{"DL"}
  (DerSimonian-Laird) or \code{"FE"} (fixed effect).}
}
\value{
An object of class \code{"castaneda_q3"}, a list containing:
\item{beta, se, zval, pval}{Coefficients (on the Fisher z scale), standard
  errors, z statistics and two-sided p-values.}
\item{ci.lb, ci.ub}{Limits of the 95\% confidence intervals.}
\item{vcov}{Covariance matrix of the coefficients.}
\item{tau2}{Estimated between-pair variance.}
\item{QM, QM_df, QM_p}{Joint test of the moderators.}
\item{QE, QE_df, QE_p}{Test of residual heterogeneity.}
\item{k, method}{Number of item pairs used, and the estimator.}

\code{print}, \code{coef} and \code{vcov} methods are available.
}
\description{
Tests hypotheses about where local item dependence occurs by modeling Q3
values with a meta-regression (Castaneda, 2017). Each Q3 value is treated as an
effect size, and dummy-coded moderators identify the item pairs suspected of
local dependence. One model replaces a separate test for every item pair.
}
\details{
Q3 values are transformed with Fisher's r-to-z,
\eqn{z = \frac{1}{2}\log\frac{1 + Q_3}{1 - Q_3}}{z = 0.5 log((1 + Q3) / (1 - Q3))},
which has a sampling variance of approximately \eqn{1 / (N - 3)}. The model is
\deqn{z_i = \beta_0 + \beta_1 x_{1i} + \dots + \beta_p x_{pi} + u_i + e_i,}{z_i = b0 + b1 x1_i + ... + bp xp_i + u_i + e_i,}
where \eqn{u_i} has variance \eqn{\tau^2}{tau^2}. The intercept is the average
transformed Q3 of the pairs not flagged by any moderator, and is usually
slightly negative. With simple moderators, each slope is the difference
between the flagged pairs and that average, so a positive slope indicates
local dependence.

\code{QM} tests all moderators jointly. With a single simple moderator it is
the test of local dependence. With \code{structure = "complex"} it also covers
the item indicators, so look at the z tests of the group moderators instead.
\code{QE} tests for residual heterogeneity. It is nearly always significant,
even without local dependence, because Q3 values that share an item are
related.

Choose the moderators before looking at the Q3 values. The approach is
confirmatory, and picking the largest Q3 values as suspects invalidates the
p-values.

The likelihood treats Q3 values as independent, which is an approximation. In
the simulations of Castaneda (2017), the random-effects model with simple
moderators had a Type I error rate close to .05 for item pairs, but the rate
was about .10 for clusters of items, and .11 for 10-item tests with large
samples. Interpret borderline results accordingly.
}
\section{Choice of estimator}{
\code{"REML"} and \code{"DL"} fit the recommended random-effects model. They
give the same estimate when every pair has the same \code{N}.
\code{"FE"} fits a fixed-effect model (\eqn{\tau^2 = 0}{tau^2 = 0}). It had
inflated Type I error rates in the simulations, and should at least be combined
with \code{structure = "complex"}.
}
\examples{
# Simulate 10 items; items 1 to 3 measure a second, correlated trait
set.seed(1)
n <- 1000
a <- rep(1.7, 10)
b <- seq(-1.5, 1.5, length.out = 10)
theta <- rnorm(n)
second <- 0.5 * theta + sqrt(1 - 0.5^2) * rnorm(n)
trait <- cbind(matrix(second, n, 3), matrix(theta, n, 7))
p <- plogis(sweep(sweep(trait, 2, b), 2, a, "*"))
x <- 1 * (matrix(runif(length(p)), n) < p)

# In practice, use item and person estimates from your IRT software
q3 <- yens_q3(x, theta, a, b)
castaneda_q3_model(q3, N = n, moderator = list(passage = 1:3))
}
\references{
Castaneda, R. (2017). \emph{A model-building approach to assessing Q3 values
for local item dependence} (Doctoral dissertation, University of California,
Merced). \url{https://escholarship.org/uc/item/8ng907hx}

Viechtbauer, W. (2010). Conducting meta-analyses in R with the metafor
package. \emph{Journal of Statistical Software, 36}(3), 1-48.
\doi{10.18637/jss.v036.i03}
}
\seealso{
\code{\link{ld_moderators}}, \code{\link{yens_q3}}
}
