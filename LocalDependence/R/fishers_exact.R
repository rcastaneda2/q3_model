#' Fisher's Exact Test on Item Pairs
#'
#' Computes Fisher's Exact Test on the cross-tabulations of correct/incorrect
#' responses for item pairs to assess local dependence, useful for smaller samples.
#'
#' @param data A matrix or data frame of dichotomous item responses (persons x items).
#' @return A matrix of p-values from Fisher's exact test for each item pair.
#' @export
fishers_exact <- function(data) {
  data <- as.matrix(data)
  J <- ncol(data)

  p_mat <- matrix(NA, J, J)

  for (i in 1:(J - 1)) {
    for (j in (i + 1):J) {

      # Cross-tabulation
      O_11 <- sum(data[, i] == 1 & data[, j] == 1, na.rm = TRUE)
      O_10 <- sum(data[, i] == 1 & data[, j] == 0, na.rm = TRUE)
      O_01 <- sum(data[, i] == 0 & data[, j] == 1, na.rm = TRUE)
      O_00 <- sum(data[, i] == 0 & data[, j] == 0, na.rm = TRUE)

      # Create 2x2 table
      cont_table <- matrix(c(O_11, O_10, O_01, O_00), nrow = 2)

      # Run Fisher's Exact Test
      # Wrap in tryCatch in case marginals are 0
      ft <- tryCatch({
        fisher.test(cont_table)
      }, error = function(e) {
        list(p.value = NA)
      })

      p_mat[i, j] <- ft$p.value
      p_mat[j, i] <- ft$p.value
    }
  }

  diag(p_mat) <- NA
  return(p_mat)
}
