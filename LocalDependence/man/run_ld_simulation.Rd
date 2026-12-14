% Documentation for this function is maintained in R/simulate.R
\name{run_ld_simulation}
\alias{run_ld_simulation}
\title{Simulate Error Rates and Power of Local Dependence Methods}
\usage{
run_ld_simulation(reps = 100, n = 1000, items = 15, ld_items = 1:2,
                  rho = 1, loading = 0, alpha = 0.05,
                  progress = NULL)
}
\arguments{
\item{reps}{Number of replications.}

\item{n}{Number of persons.}

\item{items}{Number of items.}

\item{ld_items}{Positions of the items that share a source of dependence.}

\item{rho}{Correlation between the main trait and the trait measured by the
  suspect items.}

\item{loading}{Loading of the suspect items on a separate shared trait.}

\item{alpha}{Significance level.}

\item{progress}{An optional function called after each replication with the
  number completed and the total.}
}
\value{
A list containing \code{rates}, a data frame with the rejection rate of
  each method and its 95\% Wilson confidence limits; \code{p_values}, a data
  frame with one row per successful replication; \code{estimate}, the mean
  increase in transformed Q3 for the suspect items; and \code{failed}, the
  number of failed replications.
}
\description{
Repeatedly simulates a test, estimates a 2PL model, and applies each method
in the package, to show how often each one reports local dependence.
}
\details{
The model-building approach tests the whole set of suspect items. The other
methods test one pair at a time, so they are evaluated on the first two suspect
items with no adjustment for multiple testing.

When the items are locally independent (\code{rho = 1} and
\code{loading = 0}), the rejection rate is the Type I error rate and should be
close to \code{alpha}. Otherwise it is the power.

Each replication estimates the item parameters, which requires the \pkg{mirt}
package and takes about a second. Replications in which estimation fails are
dropped and counted in \code{failed}.
}
\examples{
if (requireNamespace("mirt", quietly = TRUE)) {
  set.seed(1)
  run_ld_simulation(reps = 2, n = 300, items = 8, rho = 0.2)$rates
}
}
\seealso{
\code{\link{run_ld_app}} for an interactive version.
}
