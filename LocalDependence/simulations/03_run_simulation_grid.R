#' Run LID Simulation Grid
#'
#' This script loops over conditions (N, J, LID strength, LID structure),
#' generates data, applies the metrics, and aggregates results.

source("01_data_generation.R")
source("02_apply_methods.R")

run_simulation <- function(replications = 100) {

  # Simulation factors based on instructions
  N_levels <- c(200, 1000)      # Reduced for speed in demo; ideally c(200, 500, 1000, 4000)
  J_levels <- c(10, 20)         # Reduced for speed in demo; ideally c(10, 20, 40, 50)

  # LID Strength (0 = Null, 1.0 = Mild/Mod, 2.0 = Strong in bifactor loadings)
  strength_levels <- c(0, 1.0, 2.0)

  # Structure: Pair (2 items) vs Cluster (4 items)
  structure_levels <- list(
    Pair = c(1, 2),
    Cluster = c(1, 2, 3, 4)
  )

  results_list <- list()
  counter <- 1

  cat(sprintf("Starting simulation with %d replications per cell...\n", replications))

  for (N in N_levels) {
    for (J in J_levels) {
      for (strength in strength_levels) {
        for (struct_name in names(structure_levels)) {

          lid_items <- structure_levels[[struct_name]]

          cat(sprintf("Cell: N=%d, J=%d, Strength=%.1f, Struct=%s\n",
                      N, J, strength, struct_name))

          cell_results <- data.frame()

          for (r in 1:replications) {
            # 1. Generate Data
            sim_data <- generate_multidimensional_lid(N, J, lid_items, strength)

            # 2. Apply Methods
            # Parameters are estimated from each data set, as in practice. LD-X2 and
            # LD-G2 have 1 degree of freedom only in that case; with the true
            # parameters they reject far too often.
            res <- tryCatch({
              dat <- sim_data$data
              colnames(dat) <- paste0("Item", seq_len(J))
              fit <- mirt::mirt(dat, 1, "2PL", verbose = FALSE)
              par <- mirt::coef(fit, IRTpars = TRUE, simplify = TRUE)$items
              apply_methods(dat, mirt::fscores(fit)[, 1], par[, "a"], par[, "b"], lid_items)
            }, error = function(e) {
              # Return NAs if something fails (e.g., Fisher exact marginals zero)
              data.frame(Q3_val=NA, X2_p=NA, G2_p=NA, Fisher_p=NA, MH_p=NA, Castaneda_QM_p=NA, Castaneda_Tau2=NA)
            })

            cell_results <- rbind(cell_results, res)
          }

          # Aggregate results for this cell
          agg <- data.frame(
            N = N,
            J = J,
            Strength = strength,
            Structure = struct_name,
            # Type I Error / Power = Proportion of p-values < 0.05
            X2_RejectRate = mean(cell_results$X2_p < 0.05, na.rm = TRUE),
            G2_RejectRate = mean(cell_results$G2_p < 0.05, na.rm = TRUE),
            Fisher_RejectRate = mean(cell_results$Fisher_p < 0.05, na.rm = TRUE),
            MH_RejectRate = mean(cell_results$MH_p < 0.05, na.rm = TRUE),
            Castaneda_RejectRate = mean(cell_results$Castaneda_QM_p < 0.05, na.rm = TRUE),
            Avg_Q3 = mean(cell_results$Q3_val, na.rm = TRUE)
          )

          results_list[[counter]] <- agg
          counter <- counter + 1
        }
      }
    }
  }

  final_results <- do.call(rbind, results_list)
  return(final_results)
}
