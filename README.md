# LocalDependence

An R package for finding local item dependence in item response theory (IRT)
models: items that are related beyond the ability the test measures.

It implements the model-building approach to Yen's Q3 from
[Castaneda (2017)](https://escholarship.org/uc/item/8ng907hx). You name the items
you suspect, and one model tests whether they are locally dependent, instead of a
separate test for every pair of items. Yen's Q3, Chen and Thissen's LD-X2 and
LD-G2, and Mantel-Haenszel and exact tests are also included.

## Install

```r
# install.packages("remotes")
remotes::install_github("rcastaneda2/q3_model", subdir = "LocalDependence")
```

## Try the app

```r
install.packages(c("shiny", "bslib", "mirt"))
LocalDependence::run_ld_app()
```

Analyze the built-in example test or your own CSV file, and simulate how often each
method detects local dependence. The app runs on your computer, and uploaded files
stay there.

## Learn more

* [Package README](LocalDependence/README.md): example and list of functions
* [Guide](LocalDependence/vignettes/LocalDependence.Rmd): full walk-through,
  recommendations and limitations
* [Changelog](LocalDependence/NEWS.md)
* [Report a problem](https://github.com/rcastaneda2/q3_model/issues)

## Citation

Castaneda, R. (2017). *A model-building approach to assessing Q3 values for local
item dependence* (Doctoral dissertation, University of California, Merced).
<https://escholarship.org/uc/item/8ng907hx>

## License

[MIT](LocalDependence/LICENSE)
