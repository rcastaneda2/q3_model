% Documentation for this function is maintained in R/ld_moderators.R
\name{ld_moderators}
\alias{ld_moderators}
\title{Build Moderators for Suspected Local Dependence}
\usage{
ld_moderators(groups, items, structure = c("simple", "complex"))
}
\arguments{
\item{groups}{A list of item groups, or a single vector for one group. Items
  can be given by position or by name. The names of the list become the names
  of the moderators.}

\item{items}{The number of items, or a character vector of all item names in
  the order in which they appear in the Q3 matrix.}

\item{structure}{Either \code{"simple"} (the group moderators only) or
  \code{"complex"} (also add the item indicators).}
}
\value{
A numeric matrix with one row per item pair and one column per
  moderator.
}
\description{
Turns groups of items suspected of local dependence into the dummy-coded
moderators used by \code{\link{castaneda_q3_model}}, with one row per item
pair in the order the model expects.
}
\details{
A pair is coded 1 on a group's moderator when both of its items belong to that
group, and 0 otherwise.

The rows follow the upper triangle of the Q3 matrix read column by column, as
in \code{q3[upper.tri(q3)]}: (1,2), (1,3), (2,3), (1,4), and so on.

With \code{structure = "complex"}, indicators for the involvement of each item
except the last are added. These absorb the dependence among Q3 values that
share an item. They are needed for a fixed-effect model; Castaneda (2017)
recommends the simple structure with a random-effects model.
}
\examples{
# Items 1, 2 and 3 of a five-item test are suspect
ld_moderators(c(1, 2, 3), items = 5)

# Two groups, also modeling the involvement of each item
ld_moderators(list(passage1 = 1:2, passage2 = 3:5), items = 6,
              structure = "complex")
}
\references{
Castaneda, R. (2017). \emph{A model-building approach to assessing Q3 values
for local item dependence} (Doctoral dissertation, University of California,
Merced). \url{https://escholarship.org/uc/item/8ng907hx}
}
