% Documentation for this function is maintained in R/simulate.R
\name{simulate_ld_data}
\alias{simulate_ld_data}
\title{Simulate Item Responses with Local Dependence}
\usage{
simulate_ld_data(n = 1000, items = 15, ld_items = 1:2, rho = 1,
                 loading = 0)
}
\arguments{
\item{n}{Number of persons.}

\item{items}{Number of items.}

\item{ld_items}{Positions of the items that share a source of dependence.}

\item{rho}{Correlation between the main trait and the trait measured by the
  suspect items.}

\item{loading}{Loading of the suspect items on a separate shared trait.}
}
\value{
A list with \code{data} (the response matrix), \code{theta} (the main
  trait), and the item parameters \code{a} and \code{b}.
}
\description{
Generates dichotomous responses from a two-parameter logistic model in which a
chosen set of items can depend on more than the main ability.
}
\details{
There are two ways to add local dependence, and both can be used at once:
\itemize{
  \item \code{rho}: the suspect items measure a second trait that correlates
    \code{rho} with the main one. This is the design of Castaneda (2017), who
    used 1 for no dependence, .50 for mild and .20 for strong dependence.
  \item \code{loading}: the suspect items also load on a separate trait shared
    only by them, as in a bifactor model. 0 means no dependence.
}
With the defaults, the items are locally independent. Discriminations are drawn
from a normal distribution with mean 1.7 and standard deviation 0.3, and
difficulties from a normal distribution with mean 0 and standard deviation 1.5.
}
\examples{
set.seed(1)
sim <- simulate_ld_data(n = 500, items = 10, ld_items = 1:3, rho = 0.2)
round(yens_q3(sim$data, sim$theta, sim$a, sim$b)[1:5, 1:5], 2)
}
\references{
Castaneda, R. (2017). \emph{A model-building approach to assessing Q3 values
for local item dependence} (Doctoral dissertation, University of California,
Merced). \url{https://escholarship.org/uc/item/8ng907hx}
}
\seealso{
\code{\link{run_ld_simulation}}
}
