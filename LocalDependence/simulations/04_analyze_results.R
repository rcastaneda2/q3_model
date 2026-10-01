#' Analyze Simulation Results
#'
#' Runs the simulation and formats the output into Type I Error and Power tables.

source("03_run_simulation_grid.R")

# Run a very small simulation to demonstrate (e.g., 50 reps).
# In a real study, this would be 1000+ reps and run in parallel.
cat("========================================================\n")
cat("Starting Monte Carlo Simulation for LID Methods\n")
cat("========================================================\n")

set.seed(12345)
results <- run_simulation(replications = 10)

cat("\n========================================================\n")
cat("Simulation Results Summary\n")
cat("========================================================\n")

# Type I Error (Strength == 0)
cat("\n--- TYPE I ERROR RATES (Target = 0.05) ---\n")
type_i <- results[results$Strength == 0, ]
print(type_i)

# Statistical Power (Strength > 0)
cat("\n--- STATISTICAL POWER (Strength > 0) ---\n")
power <- results[results$Strength > 0, ]
print(power)

cat("\nSimulation complete.\n")
