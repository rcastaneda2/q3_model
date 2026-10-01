#' Mantel-Haenszel (MH) Statistic for Local Dependence
#'
#' Computes the Mantel-Haenszel statistic for item pairs, stratifying examinees
#' by their sum scores (or a provided ability proxy) to assess local dependence.
#'
#' @param data A matrix or data frame of dichotomous item responses (persons x items).
#' @param strata An optional vector indicating the stratum for each examinee.
#'        If NULL, sum scores are calculated and used as the strata.
#' @return A matrix of Mantel-Haenszel chi-square statistics for each item pair.
#' @export
mantel_haenszel <- function(data, strata = NULL) {
  data <- as.matrix(data)
  N <- nrow(data)
  J <- ncol(data)

  if (is.null(strata)) {
    strata <- rowSums(data, na.rm = TRUE)
  }

  unique_strata <- unique(strata)
  unique_strata <- unique_strata[!is.na(unique_strata)]

  mh_mat <- matrix(NA, J, J)

  for (i in 1:(J - 1)) {
    for (j in (i + 1):J) {

      # Prepare Mantel-Haenszel components
      num_sum <- 0
      den_sum <- 0
      var_sum <- 0

      for (s in unique_strata) {
        idx <- which(strata == s)
        n_s <- length(idx)

        if (n_s < 2) next

        dat_s <- data[idx, c(i, j), drop = FALSE]

        a <- sum(dat_s[, 1] == 1 & dat_s[, 2] == 1, na.rm = TRUE)
        b <- sum(dat_s[, 1] == 1 & dat_s[, 2] == 0, na.rm = TRUE)
        c <- sum(dat_s[, 1] == 0 & dat_s[, 2] == 1, na.rm = TRUE)
        d <- sum(dat_s[, 1] == 0 & dat_s[, 2] == 0, na.rm = TRUE)

        n_1t <- a + b
        n_2t <- c + d
        n_t1 <- a + c
        n_t2 <- b + d

        if ((a + b + c + d) == 0) next

        T_s <- a + b + c + d

        # MH Variance component (simplification)
        if (T_s > 1) {
            expected_a <- (n_1t * n_t1) / T_s
            var_a <- (n_1t * n_2t * n_t1 * n_t2) / (T_s^2 * (T_s - 1))

            num_sum <- num_sum + (a - expected_a)
            var_sum <- var_sum + var_a
        }
      }

      # MH chi-square (without continuity correction for simplicity)
      if (var_sum > 0) {
        mh_stat <- (abs(num_sum))^2 / var_sum
      } else {
        mh_stat <- NA
      }

      mh_mat[i, j] <- mh_stat
      mh_mat[j, i] <- mh_stat
    }
  }

  diag(mh_mat) <- NA
  return(mh_mat)
}
