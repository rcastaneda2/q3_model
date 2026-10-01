# Load functions directly since we aren't building the package right now
source("LocalDependence/R/utils.R")
source("LocalDependence/R/yens_q3.R")
source("LocalDependence/R/chen_thissen_ld.R")
source("LocalDependence/R/castaneda_q3.R")
source("LocalDependence/R/fishers_exact.R")
source("LocalDependence/R/mantel_haenszel.R")

cat("Running tests without external dependencies (mirt, metafor)...\n")

set.seed(42)
N <- 500
J <- 5

# Generate dummy item parameters (2PL)
a <- rlnorm(J, 0, 0.5)
b <- rnorm(J, 0, 1)
c <- rep(0, J)

# Generate dummy theta (ability)
theta <- rnorm(N, 0, 1)

# Generate dichotomous response data based on 2PL probabilities
P <- expected_probs(theta, a, b, c)
dat <- matrix(NA, N, J)
for (i in 1:N) {
  for (j in 1:J) {
    dat[i, j] <- ifelse(runif(1) < P[i, j], 1, 0)
  }
}

# 1. Test yens_q3
cat("\nTesting Yen's Q3...\n")
q3_res <- yens_q3(dat, theta, a, b, c)
stopifnot(is.matrix(q3_res), nrow(q3_res) == J, ncol(q3_res) == J)
print(round(q3_res, 3))
cat("Yen's Q3 passed!\n")

# 2. Test chen_thissen_ld
cat("\nTesting Chen & Thissen's LD...\n")
ld_res <- chen_thissen_ld(dat, theta, a, b, c)
stopifnot(is.list(ld_res), !is.null(ld_res$X2), !is.null(ld_res$G2))
cat("LD X2:\n")
print(round(ld_res$X2, 3))
cat("LD G2:\n")
print(round(ld_res$G2, 3))
cat("Chen & Thissen's LD passed!\n")

# 3. Test castaneda_q3_model
cat("\nTesting Castaneda's Model-Building Approach...\n")
k <- (J * (J - 1)) / 2
mod_dummy <- rep(0, k)
mod_dummy[1:2] <- 1  # Arbitrary dummy moderator

castaneda_res <- castaneda_q3_model(q3_res, N, mod_dummy)
stopifnot(is.list(castaneda_res), !is.null(castaneda_res$tau2))
cat(sprintf("Tau2: %f, QM: %f, p-val: %f\n", castaneda_res$tau2, castaneda_res$QM, castaneda_res$QM_p))
cat("Castaneda's Approach passed!\n")

# 4. Test fishers_exact
cat("\nTesting Fisher's Exact Test...\n")
fisher_res <- fishers_exact(dat)
stopifnot(is.matrix(fisher_res))
print(round(fisher_res, 3))
cat("Fisher's Exact Test passed!\n")

# 5. Test mantel_haenszel
cat("\nTesting Mantel-Haenszel Statistic...\n")
mh_res <- mantel_haenszel(dat)
stopifnot(is.matrix(mh_res))
print(round(mh_res, 3))
cat("Mantel-Haenszel Statistic passed!\n")

cat("\nAll tests completed successfully.\n")
