% Documentation for this function is maintained in R/run_ld_app.R
\name{run_ld_app}
\alias{run_ld_app}
\title{Interactive App for Local Dependence}
\usage{
run_ld_app()
}
\value{
A Shiny app object, which starts the app when printed.
}
\description{
Opens a Shiny app with two pages. \emph{Analyze a test} applies the
model-building approach and the pairwise statistics to the example data
(\code{\link{ld_example}}) or to your own CSV file. \emph{Simulation} runs
\code{\link{run_ld_simulation}} for the conditions you choose.
}
\details{
The app needs the \pkg{shiny}, \pkg{bslib} and \pkg{mirt} packages. It runs on
your computer, and uploaded files stay there.

A CSV file needs one row per person, one column per item, a header row with item
names, and no other columns. Responses are coded from 0.
}
\examples{
if (interactive()) {
  run_ld_app()
}
}
