# Multiple Interrupted Time Series Simulation Code

This repository contains reproducible R code for fitting a Gaussian multiple interrupted time series model with three interruptions.

The model estimates:

- Baseline intercept
- Pre-intervention slope
- Segment-specific post-intervention slopes
- Differences between segment slopes
- Immediate level changes after each interruption

## Model

For three interruptions at time points 100, 200, and 300, the fitted model is:

```r
y ~ time + int1 + int1lapse + int2 + int2lapse + int3 + int3lapse
```

where:

- `int1`, `int2`, and `int3` are immediate level-change indicators.
- `int1lapse`, `int2lapse`, and `int3lapse` are time elapsed after each interruption.

## Repository structure

```text
.
├── R/
│   └── mits_helpers.R
├── scripts/
│   └── 01_run_gaussian_dgp.R
├── data-raw/
│   └── place raw simulation inputs here, if shareable
├── outputs/
│   └── generated results are saved here
└── README.md
```

## Requirements

The helper functions use base R only. No additional packages are required for the core model and linear contrasts.

## Usage

```r
source("R/mits_helpers.R")

# Select one scenario
analysis_data <- prepare_gaussian_dgp_data(
  dat = dat0a,
  slope_value = slope1[1],
  intervention_times = c(100, 200, 300)
)

# Fit Gaussian multiple interrupted time series model
model <- fit_mits_gaussian(
  data = analysis_data,
  intervention_times = c(100, 200, 300)
)

# Extract interpretable estimates
estimates <- extract_mits_estimates(
  model = model,
  n_interruptions = 3
)

print(estimates)
```

To run all slope scenarios:

```r
source("scripts/01_run_gaussian_dgp.R")

results <- run_gaussian_dgp_analysis(
  dat0a = dat0a,
  slope1 = slope1,
  intervention_times = c(100, 200, 300)
)

write.csv(results, "outputs/gaussian_dgp_mits_estimates.csv", row.names = FALSE)
```

## Notes

The original one-off code used `Epi::ci.lin()` and `biostat3::lincom()`. This version calculates linear contrasts directly from the model coefficients and variance-covariance matrix, reducing package dependencies and improving reproducibility.

If serial autocorrelation is expected, researchers may extend this code by using autoregressive errors, generalized least squares, Newey-West standard errors, or sensitivity analyses using lagged outcomes.
