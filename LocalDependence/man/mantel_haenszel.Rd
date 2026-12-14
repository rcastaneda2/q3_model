% Documentation for this function is maintained in R/mantel_haenszel.R
\name{mantel_haenszel}
\alias{mantel_haenszel}
\title{Mantel-Haenszel Test for Local Dependence}
\usage{
mantel_haenszel(data, strata = NULL,
                alternative = c("greater", "two.sided", "less"))
}
\arguments{
\item{data}{A matrix or data frame of dichotomous (0/1) item responses, with
  persons in rows and items in columns.}

\item{strata}{An optional vector giving the stratum of each person. By default
  the total score; persons with any missing response then have no total score
  and are excluded.}

\item{alternative}{The direction of association to test: \code{"greater"} for
  positive local dependence (the default), \code{"less"} or
  \code{"two.sided"}.}
}
\value{
A list of symmetric item-by-item matrices: \code{X2}, the
  Mantel-Haenszel chi-square statistics (1 degree of freedom); \code{z}, their
  signed square roots, positive for positive association; and \code{p}, the
  p-values for the chosen alternative. Pairs with no informative strata are
  \code{NA}.
}
\description{
Tests each pair of dichotomous items for association within groups of persons
of similar ability, by default persons with the same total score. No IRT model
is needed.
}
\details{
A common ability makes all items on a test correlate, so association must be
examined among persons of similar ability. Observed scores only approximate
ability, however, and this affects the interpretation of the test. With a
fixed total score, answering one item correctly leaves fewer points for the
others, so locally independent items tend to be \emph{negatively} associated
within strata. This effect is easier to detect in large samples and is weaker
in long tests.

The default \code{alternative = "greater"} therefore looks only for positive
association, for which the test is conservative.
With total scores, \code{"two.sided"} and \code{"less"} flag many locally
independent pairs and should not be used to judge local dependence.

No continuity correction is applied, and p-values are not adjusted for the
number of pairs tested; see \code{\link[stats]{p.adjust}}.
}
\examples{
set.seed(1)
theta <- rnorm(500)
p <- plogis(1.5 * outer(theta, seq(-1.5, 1.5, length.out = 8), "-"))
x <- 1 * (matrix(runif(length(p)), nrow(p)) < p)
x[, 2] <- ifelse(runif(500) < 0.5, x[, 1], x[, 2]) # item 2 often copies item 1
round(mantel_haenszel(x)$p, 3)
}
\references{
Mantel, N., & Haenszel, W. (1959). Statistical aspects of the analysis of data
from retrospective studies of disease. \emph{Journal of the National Cancer
Institute, 22}(4), 719-748.
}
\seealso{
\code{\link{fishers_exact}} for small samples.
}
