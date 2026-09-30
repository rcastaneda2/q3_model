library(mirt)
library(metafor)

source("LocalDependence/R/yens_q3.R")
source("LocalDependence/R/chen_thissen_ld.R")
source("LocalDependence/R/castaneda_q3.R")

cat("Running a small simulation to demonstrate methods...\n")
set.seed(42)

N <- 1000
J <- 5
a <- matrix(0, J, 2)
a[,1] <- rlnorm(J, 0, 0.5)
a[1:2,2] <- rlnorm(2, 0, 0.5)
d <- matrix(rnorm(J))
mu <- rep(0, 2)
sigma <- diag(2)

dat <- simdata(a, d, N, itemtype = '2PL', mu = mu, sigma = sigma)

cat("Fitting unidimensional model to locally dependent data...\n")
mod <- mirt(dat, 1, '2PL', verbose = FALSE)

cat("\n--- Yen's Q3 ---\n")
q3_res <- yens_q3(mod)
print(round(q3_res, 3))
cat("Expected: Higher Q3 value between Item.1 and Item.2\n")

cat("\n--- Chen & Thissen's LD (LD-X2) ---\n")
ld_res <- chen_thissen_ld(mod)
print(round(ld_res, 3))
cat("Expected: Higher LD-X2 (lower triangle) between Item.1 and Item.2\n")

cat("\n--- Castaneda's Model-Building Approach ---\n")
k <- (J * (J - 1)) / 2
mod_dummy <- rep(0, k)
mod_dummy[1] <- 1

castaneda_res <- castaneda_q3_model(mod, mod_dummy)
print(summary(castaneda_res))
cat("Expected: The moderator should be statistically significant, indicating LD between item 1 and 2\n")

cat("Simulation complete.\n")
