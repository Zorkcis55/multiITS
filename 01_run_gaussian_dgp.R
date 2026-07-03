# Run Gaussian DGP multiple interrupted time series analysis
#
# Expected objects:
#   dat0a  : simulated Gaussian DGP output data frame
#   slope1 : vector of slope values used in the simulation
#
# Example:
#   source("R/mits_helpers.R")
#   results <- run_gaussian_dgp_analysis(dat0a, slope1)

source("R/mits_helpers.R")

run_gaussian_dgp_analysis <- function(dat0a,
                                      slope1,
                                      intervention_times = c(100, 200, 300),
                                      n_segments = 4) {
  all_results <- lapply(seq_along(slope1), function(i) {
    analysis_data <- prepare_gaussian_dgp_data(
      dat = dat0a,
      slope_value = slope1[i],
      n_segments = n_segments,
      intervention_times = intervention_times
    )

    model <- fit_mits_gaussian(
      data = analysis_data,
      intervention_times = intervention_times
    )

    estimates <- extract_mits_estimates(
      model = model,
      n_interruptions = length(intervention_times)
    )

    estimates$slope_value <- slope1[i]
    estimates$scenario_id <- i
    estimates
  })

  do.call(rbind, all_results)
}

# -----------------------------
# Minimal example for one slope
# -----------------------------
# i <- 1
# analysis_data <- prepare_gaussian_dgp_data(
#   dat = dat0a,
#   slope_value = slope1[i],
#   intervention_times = c(100, 200, 300)
# )
#
# model <- fit_mits_gaussian(analysis_data)
# estimates <- extract_mits_estimates(model)
# print(estimates)

# -----------------------------
# Run all slopes and save output
# -----------------------------
# results <- run_gaussian_dgp_analysis(dat0a, slope1)
# dir.create("outputs", showWarnings = FALSE)
# write.csv(results, "outputs/gaussian_dgp_mits_estimates.csv", row.names = FALSE)
