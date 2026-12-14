% Documentation for this function is maintained in R/ld_example.R
\name{ld_example}
\alias{ld_example}
\title{Simulated Test with a Locally Dependent Item Cluster}
\usage{
ld_example
}
\docType{data}
\format{
A data frame with 1,000 rows and 15 columns, \code{I1} to \code{I15},
  each coded 1 (correct) or 0 (incorrect).
}
\source{
Generated with \code{\link{simulate_ld_data}}; the script is in the
  \code{data-raw} folder of the source repository.
}
\description{
Responses of 1,000 simulated persons to a 15-item test. Items \code{I4},
\code{I12} and \code{I13} are locally dependent: they measure a second trait
that correlates .50 with the trait measured by the other items. The setup is
modeled on the progressive matrices example of Castaneda (2017), in which three
items share a rule that the others do not. No real test takers are included.
}
\examples{
colMeans(ld_example)
round(mantel_haenszel(ld_example)$p[c(4, 12, 13), c(4, 12, 13)], 4)
}
\references{
Castaneda, R. (2017). \emph{A model-building approach to assessing Q3 values
for local item dependence} (Doctoral dissertation, University of California,
Merced). \url{https://escholarship.org/uc/item/8ng907hx}
}
