library(mirt)
library(metafor)

# Source the functions
source("LocalDependence/R/yens_q3.R")
source("LocalDependence/R/chen_thissen_ld.R")
source("LocalDependence/R/castaneda_q3.R")

# 1. Create dummy data and fit a mirt model
set.seed(1234)
dat <- expand.table(LSAT7)
J <- ncol(dat)

# Fit 2PL model
mod <- mirt(dat, 1, '2PL', verbose = FALSE)

# 2. Test yens_q3
cat("Testing Yen's Q3...\n")
q3_res <- yens_q3(mod)
stopifnot(is.matrix(q3_res), nrow(q3_res) == J, ncol(q3_res) == J)
cat("Yen's Q3 passed!\n")

# 3. Test chen_thissen_ld
cat("Testing Chen & Thissen's LD...\n")
ld_res <- chen_thissen_ld(mod)
stopifnot(is.matrix(ld_res) || is.data.frame(ld_res))
cat("Chen & Thissen's LD passed!\n")

# 4. Test castaneda_q3_model
cat("Testing Castaneda's Model-Building Approach...\n")
k <- (J * (J - 1)) / 2
mod_dummy <- rep(0, k)
# Add some fake "suspect" item dependence
mod_dummy[1:3] <- 1

castaneda_res <- castaneda_q3_model(mod, mod_dummy)
stopifnot(inherits(castaneda_res, "rma"))
cat("Castaneda's Approach passed!\n")

cat("All tests completed successfully.\n")
