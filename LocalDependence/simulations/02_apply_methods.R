#' Apply LID Methods to a Dataset
#'
#' Evaluates Yen's Q3, Chen & Thissen's X2/G2, Fisher's Exact, MH,
#' and Castaneda's approach on a single dataset.

source("../R/yens_q3.R")
source("../R/chen_thissen_ld.R")
source("../R/castaneda_q3.R")
source("../R/fishers_exact.R")
source("../R/mantel_haenszel.R")

#' Run all LD approaches
#'
#' @param dat Matrix of responses
#' @param theta Vector of ability estimates
#' @param a Vector of item discriminations
#' @param b Vector of item difficulties
#' @param lid_items Vector of item indices suspected of LID
#' @return A data frame containing the p-values and test statistics for the target items.
apply_methods <- function(dat, theta, a, b, lid_items) {
  N <- nrow(dat)
  J <- ncol(dat)

  # 1. Compute Base Q3
  q3_mat <- yens_q3(dat, theta, a, b)

  # Extract the Q3 value for the first pair of lid_items as a proxy
  # (If it's a cluster, we just look at the first two for pairwise comparisons)
  target_i <- lid_items[1]
  target_j <- lid_items[2]
  q3_val <- q3_mat[target_i, target_j]

  # 2. Chen & Thissen
  ct_res <- chen_thissen_ld(dat, theta, a, b)
  x2_val <- ct_res$X2[target_i, target_j]
  g2_val <- ct_res$G2[target_i, target_j]

  # Compute p-values for X2 and G2 (df = 1)
  x2_p <- 1 - pchisq(x2_val, df = 1)
  g2_p <- 1 - pchisq(g2_val, df = 1)

  # 3. Fisher's Exact
  fisher_mat <- fishers_exact(dat)
  fisher_p <- fisher_mat[target_i, target_j]

  # 4. Mantel-Haenszel
  mh_mat <- mantel_haenszel(dat)
  mh_val <- mh_mat[target_i, target_j]
  mh_p <- 1 - pchisq(mh_val, df = 1)

  # 5. Castaneda's Model-Building Approach
  # We need a moderator matrix. 1 if both items are in lid_items, 0 otherwise.
  k <- (J * (J - 1)) / 2
  mod_dummy <- rep(0, k)

  # To map (i,j) pairs to the linear index used in upper.tri
  # upper.tri goes column by column
  idx <- 1
  for (col in 2:J) {
    for (row in 1:(col - 1)) {
      if (row %in% lid_items && col %in% lid_items) {
        mod_dummy[idx] <- 1
      }
      idx <- idx + 1
    }
  }

  castaneda_res <- castaneda_q3_model(q3_mat, N, mod_dummy)
  cast_qm_p <- castaneda_res$QM_p
  cast_tau2 <- castaneda_res$tau2

  # Return consolidated results
  res <- data.frame(
    Q3_val = q3_val,
    X2_p = x2_p,
    G2_p = g2_p,
    Fisher_p = fisher_p,
    MH_p = mh_p,
    Castaneda_QM_p = cast_qm_p,
    Castaneda_Tau2 = cast_tau2
  )

  return(res)
}
