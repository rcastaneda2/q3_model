# LocalDependence

Assess violations of local item independence in unidimensional item response
theory (IRT) models.

The main function, `castaneda_q3_model()`, implements the model-building approach
to Yen's Q3 from [Castaneda (2017)](https://escholarship.org/uc/item/8ng907hx).
Instead of testing every pair of items, you state which items you suspect are
locally dependent (they share a passage, say, or a response format) and test
that hypothesis with one meta-regression on the Q3 values.

## Installation

```r
# install.packages("remotes")
remotes::install_github("rcastaneda2/q3_model", subdir = "LocalDependence")
```

The statistical functions need only base R. The examples below use
[mirt](https://cran.r-project.org/package=mirt) to estimate the IRT model.

## Example

```r
library(LocalDependence)
library(mirt)

# Simulate 1,000 people answering 15 items. Items 4, 12 and 13 measure a second,
# correlated trait.
set.seed(2017)
a <- matrix(0, 15, 2)
a[, 1] <- 1.7
a[c(4, 12, 13), ] <- cbind(0, rep(1.7, 3))
responses <- simdata(a, d = rnorm(15), N = 1000, itemtype = "2PL",
                     sigma = matrix(c(1, .5, .5, 1), 2))

# Fit a unidimensional model and extract Q3
fit <- mirt(responses, 1, "2PL", verbose = FALSE)
q3 <- residuals(fit, type = "Q3", verbose = FALSE)

# Are items 4, 12 and 13 locally dependent?
castaneda_q3_model(q3, N = 1000, moderator = list(key = c(4, 12, 13)))
```

The `key` estimate is how much larger Q3 is, on the Fisher z scale, for pairs of
suspect items than for the other pairs. QM tests whether the difference is zero.

Not using mirt? `yens_q3()` computes Q3 from item and person estimates produced by
any software.

## Interactive app

```r
install.packages(c("shiny", "bslib", "mirt"))
LocalDependence::run_ld_app()
```

The app analyzes the built-in example test (`ld_example`) or your own CSV file, and
runs simulations that show each method's false positives and power. It runs on your
computer, and uploaded files stay there.

## Functions

| Function | Purpose | Items |
|---|---|---|
| `castaneda_q3_model()` | Test hypotheses about groups of items | any, from a Q3 matrix |
| `ld_moderators()` | Build the moderators for those hypotheses | any |
| `yens_q3()` | Yen's Q3 | dichotomous, graded, mixed |
| `chen_thissen_ld()` | LD-X2 and LD-G2 | dichotomous, graded, mixed |
| `mantel_haenszel()` | Mantel-Haenszel test within total scores | dichotomous |
| `fishers_exact()` | Exact version for small samples | dichotomous |
| `simulate_ld_data()` | Simulate a test with local dependence | dichotomous |
| `run_ld_simulation()` | Simulate error rates and power | dichotomous |
| `run_ld_app()` | Open the interactive app | any, coded from 0 |

`vignette("LocalDependence")` gives a full walk-through, including how to choose
moderators and the method's limitations. To build it during installation, add
`build_vignettes = TRUE` to the `install_github()` call.

## Citation

Castaneda, R. (2017). *A model-building approach to assessing Q3 values for local
item dependence* (Doctoral dissertation, University of California, Merced).
<https://escholarship.org/uc/item/8ng907hx>

## License

MIT
