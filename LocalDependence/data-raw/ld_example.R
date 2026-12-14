# Creates data/ld_example.rda. Run from the package folder with the package
# installed.
set.seed(2017)
ld_example <- as.data.frame(LocalDependence::simulate_ld_data(
  n = 1000, items = 15, ld_items = c(4, 12, 13), rho = 0.5
)$data)
ld_example[] <- lapply(ld_example, as.integer)
save(ld_example, file = "data/ld_example.rda", compress = "xz", version = 2)
