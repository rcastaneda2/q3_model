% Documentation for this function is maintained in R/chen_thissen_ld.R
\name{chen_thissen_ld}
\alias{chen_thissen_ld}
\title{Chen and Thissen's LD-X2 and LD-G2 Statistics}
\usage{
chen_thissen_ld(data, a, b, c = rep(0, length(a)),
                mean = 0, sd = 1, n_quad = 61)
}
\arguments{
\item{data}{A matrix or data frame of item responses (persons in rows, items
  in columns), coded 0/1, or 0, 1, 2, ... for polytomous items. Missing values
  are removed pair by pair.}

\item{a}{A numeric vector of item discriminations.}

\item{b}{A numeric vector of item difficulties, or a matrix of thresholds
  (items in rows) for polytomous items.}

\item{c}{A numeric vector of lower asymptotes (pseudo-guessing parameters).
  Defaults to 0 for all items.}

\item{mean,sd}{Mean and standard deviation of the ability distribution.}

\item{n_quad}{Number of quadrature points, spread evenly over six standard
  deviations on either side of the mean.}
}
\value{
A list of symmetric item-by-item matrices: \code{X2} and \code{G2}
  (the statistics), \code{df} (degrees of freedom), and \code{X2_p} and
  \code{G2_p} (p-values).
}
\description{
Compares the observed two-way table of each item pair with the table expected
under a unidimensional IRT model, using the Pearson (LD-X2) and likelihood
ratio (LD-G2) statistics of Chen and Thissen (1997).
}
\details{
Expected cell probabilities are marginal: the product of the two items'
response probabilities is integrated over a normal ability distribution by
numerical quadrature. Person estimates are not used. The ability distribution
must be the one under which the items were calibrated, which is standard
normal in most software.

The p-values use a chi-square distribution with
\eqn{(K_i - 1)(K_j - 1)}{(Ki - 1)(Kj - 1)} degrees of freedom, where
\eqn{K}{K} is the number of categories (1 degree of freedom for a pair of
dichotomous items). They are meaningful only if the item parameters were
estimated from the same responses, in which case they are conservative. With
parameters from another source, such as an item bank or the true values in a
simulation, the test rejects far too often. No adjustment is made for the
number of pairs tested; see \code{\link[stats]{p.adjust}}.

See \code{\link{yens_q3}} for the item parameterization, including polytomous
items.
}
\examples{
set.seed(1)
a <- rep(1.5, 6)
b <- seq(-1.5, 1.5, length.out = 6)
theta <- rnorm(500)
p <- plogis(sweep(outer(theta, b, "-"), 2, a, "*"))
x <- 1 * (matrix(runif(length(p)), nrow(p)) < p)
ld <- chen_thissen_ld(x, a, b)
round(ld$X2, 2)
round(ld$X2_p, 3)
}
\references{
Chen, W.-H., & Thissen, D. (1997). Local dependence indexes for item pairs
using item response theory. \emph{Journal of Educational and Behavioral
Statistics, 22}(3), 265-289. \doi{10.3102/10769986022003265}
}
