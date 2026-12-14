#' Apply LID Methods to a Dataset
#'
#' Evaluates Yen's Q3, Chen & Thissen's X2/G2, Fisher's Exact, MH,
#' and Castaneda's approach on a single dataset.

# Run these scripts from the simulations folder with the package installed.
library(LocalDependence)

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
  ct_res <- chen_thissen_ld(dat, a, b)
  x2_p <- ct_res$X2_p[target_i, target_j]
  g2_p <- ct_res$G2_p[target_i, target_j]

  # 3. Exact test within total scores
  fisher_p <- fishers_exact(dat)[target_i, target_j]

  # 4. Mantel-Haenszel within total scores
  mh_p <- mantel_haenszel(dat)$p[target_i, target_j]

  # 5. Castaneda's Model-Building Approach
  castaneda_res <- castaneda_q3_model(q3_mat, N, list(LD = lid_items))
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
