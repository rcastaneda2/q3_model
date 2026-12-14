# LocalDependence 0.2.0

## Breaking changes

* `chen_thissen_ld()` no longer takes `theta`. Expected counts are now integrated
  over the ability distribution, as Chen and Thissen (1997) define them. The
  previous version summed over estimated abilities, which inflated the
  statistics. It now also returns degrees of freedom and p-values.
* `fishers_exact()` now tests association within strata (total scores by default).
  The previous unstratified test rejected nearly every pair of items that measure
  the same trait, whether or not they were locally dependent.
* `mantel_haenszel()` now returns a list with the chi-square statistics, their
  signed square roots, and p-values. The p-values test for positive association by
  default.
* `castaneda_q3_model()` estimates the between-pair variance by REML, as in the
  dissertation. Results change only if `N` differs between item pairs.

## New features

* `ld_moderators()` builds simple and complex moderator structures from groups of
  items, so pair positions no longer have to be worked out by hand.
* `castaneda_q3_model()` accepts item groups directly, offers REML,
  DerSimonian-Laird and fixed-effect estimation, accepts pairwise sample sizes,
  and has `print()`, `coef()` and `vcov()` methods.
* `yens_q3()` and `chen_thissen_ld()` support polytomous items under the graded
  response model, including tests with mixed formats.
* `run_ld_app()` opens a Shiny app for analyzing a test and for running
  simulations.
* `simulate_ld_data()` and `run_ld_simulation()` simulate locally dependent tests
  and the error rates and power of each method.
* `ld_example` is a simulated 15-item test with three locally dependent items.
* Results carry item names, and invalid input gives informative errors.

## Bug fixes

* `chen_thissen_ld()` compared observed counts from complete pairs with expected
  counts from all persons when responses were missing.
* Very small p-values are no longer rounded to zero.

# LocalDependence 0.1.0

* First version.
