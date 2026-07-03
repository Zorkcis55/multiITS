# Multiple interrupted time series helper functions
#
# These functions prepare data, create interruption terms, fit a Gaussian
# multiple interrupted time series model, and extract interpretable estimates.
#
# Main model:
#   y ~ time + int1 + int1lapse + int2 + int2lapse + int3 + int3lapse
#
# where int_k is the level-change indicator after interruption k, and
# int_k_lapse is the time elapsed after interruption k.

#' Add interruption terms to a time-series data frame
#'
#' @param data A data.frame containing at least the time variable.
#' @param intervention_times Numeric vector giving the interruption time points.
#' @param time_var Name of the time variable. Default is "time".
#'
#' @return A data.frame with int1, int1lapse, int2, int2lapse, ... added.
add_intervention_terms <- function(data,
                                   intervention_times = c(100, 200, 300),
                                   time_var = "time") {
  stopifnot(is.data.frame(data))

  if (!time_var %in% names(data)) {
    stop("`time_var` was not found in `data`.", call. = FALSE)
  }

  for (k in seq_along(intervention_times)) {
    t_k <- intervention_times[k]
    level_name <- paste0("int", k)
    lapse_name <- paste0("int", k, "lapse")

    data[[level_name]] <- as.integer(data[[time_var]] > t_k)
    data[[lapse_name]] <- pmax(data[[time_var]] - t_k, 0)
  }

  data
}


#' Create analysis data for one Gaussian DGP scenario
#'
#' This function reproduces the original logic:
#' 1. Filter rows by one slope value.
#' 2. Drop metadata columns such as `int` and `slope`.
#' 3. Stack the first `n_segments` rows into one outcome vector.
#' 4. Create time and intervention variables.
#'
#' @param dat Source data frame, e.g. `dat0a`.
#' @param slope_value The selected slope value, e.g. `slope1[i]`.
#' @param slope_var Name of the slope column. Default is "slope".
#' @param drop_vars Columns to remove before stacking.
#' @param n_segments Number of rows/segments to stack. Default is 4.
#' @param intervention_times Numeric vector of interruption time points.
#'
#' @return A tidy data.frame ready for ITS modeling.
prepare_gaussian_dgp_data <- function(dat,
                                      slope_value,
                                      slope_var = "slope",
                                      drop_vars = c("int", "slope"),
                                      n_segments = 4,
                                      intervention_times = c(100, 200, 300)) {
  stopifnot(is.data.frame(dat))

  if (!slope_var %in% names(dat)) {
    stop("`slope_var` was not found in `dat`.", call. = FALSE)
  }

  dat_slope <- dat[dat[[slope_var]] == slope_value, , drop = FALSE]

  if (nrow(dat_slope) < n_segments) {
    stop("Fewer rows than `n_segments` after filtering by `slope_value`.", call. = FALSE)
  }

  dat_slope <- dat_slope[, setdiff(names(dat_slope), drop_vars), drop = FALSE]

  y <- as.numeric(unlist(dat_slope[seq_len(n_segments), ], use.names = FALSE))

  out <- data.frame(
    y = y,
    time = seq_along(y)
  )

  if (length(y) <= max(intervention_times)) {
    stop("The outcome vector is shorter than the largest intervention time.", call. = FALSE)
  }

  out$segment <- cut(
    out$time,
    breaks = c(0, intervention_times, Inf),
    labels = seq_len(length(intervention_times) + 1) - 1,
    right = TRUE
  )

  add_intervention_terms(out, intervention_times = intervention_times)
}


#' Fit a Gaussian multiple interrupted time series model
#'
#' @param data Data frame produced by `prepare_gaussian_dgp_data()` or a data
#'   frame containing y, time, and intervention terms.
#' @param intervention_times Numeric vector of interruption time points.
#'
#' @return A fitted glm object.
fit_mits_gaussian <- function(data,
                              intervention_times = c(100, 200, 300)) {
  n_int <- length(intervention_times)

  level_terms <- paste0("int", seq_len(n_int))
  lapse_terms <- paste0("int", seq_len(n_int), "lapse")
  int_terms <- as.vector(rbind(level_terms, lapse_terms))

  rhs <- paste(c("time", int_terms), collapse = " + ")
  model_formula <- stats::as.formula(paste("y ~", rhs))

  stats::glm(
    formula = model_formula,
    data = data,
    family = stats::gaussian(link = "identity")
  )
}


#' Estimate a linear contrast from a fitted model
#'
#' @param model A fitted model object with `coef()` and `vcov()` methods.
#' @param weights Named numeric vector defining the linear contrast.
#' @param label Label for the output row.
#' @param alpha Significance level. Default is 0.05.
#'
#' @return One-row data.frame with estimate, SE, CI, and p-value.
linear_contrast <- function(model,
                            weights,
                            label,
                            alpha = 0.05) {
  beta <- stats::coef(model)
  vc <- stats::vcov(model)

  missing_terms <- setdiff(names(weights), names(beta))
  if (length(missing_terms) > 0) {
    stop(
      "The following contrast terms are not in the fitted model: ",
      paste(missing_terms, collapse = ", "),
      call. = FALSE
    )
  }

  L <- rep(0, length(beta))
  names(L) <- names(beta)
  L[names(weights)] <- weights

  estimate <- sum(L * beta)
  std_error <- sqrt(as.numeric(t(L) %*% vc %*% L))
  z_value <- estimate / std_error
  z_crit <- stats::qnorm(1 - alpha / 2)

  data.frame(
    var = label,
    estimate = estimate,
    std.error = std_error,
    conf.low = estimate - z_crit * std_error,
    conf.high = estimate + z_crit * std_error,
    p.value = 2 * stats::pnorm(abs(z_value), lower.tail = FALSE),
    row.names = NULL
  )
}


#' Extract interpretable estimates from a multiple ITS model
#'
#' @param model Fitted model from `fit_mits_gaussian()`.
#' @param n_interruptions Number of interruptions. Default is 3.
#' @param alpha Significance level. Default is 0.05.
#'
#' @return A tidy data.frame of intercept, segment slopes, slope differences,
#'   and immediate level changes.
extract_mits_estimates <- function(model,
                                   n_interruptions = 3,
                                   alpha = 0.05) {
  ordinal <- c(
    "first", "second", "third", "fourth", "fifth",
    "sixth", "seventh", "eighth", "ninth", "tenth"
  )

  if (n_interruptions > length(ordinal)) {
    stop("Please extend `ordinal` labels for more interruptions.", call. = FALSE)
  }

  contrast_list <- list()

  contrast_list[["intercept"]] <- c("(Intercept)" = 1)
  contrast_list[["pre-int slope"]] <- c(time = 1)

  # Segment-specific slopes:
  # pre: time
  # first: time + int1lapse
  # second: time + int1lapse + int2lapse
  # etc.
  for (k in seq_len(n_interruptions)) {
    weights <- c(time = 1, stats::setNames(rep(1, k), paste0("int", seq_len(k), "lapse")))
    contrast_list[[paste(ordinal[k], "int slope")]] <- weights
  }

  # Difference between each post-intervention slope and the pre-intervention slope.
  for (k in seq_len(n_interruptions)) {
    weights <- stats::setNames(rep(1, k), paste0("int", seq_len(k), "lapse"))
    contrast_list[[paste0(ordinal[k], "--pre slope")]] <- weights
  }

  # Pairwise differences between post-intervention slopes.
  # Slope_k - Slope_j = int_(j+1)lapse + ... + int_k_lapse
  if (n_interruptions >= 2) {
    # Adjacent differences first: second--first, third--second, etc.
    for (k in 2:n_interruptions) {
      weights <- stats::setNames(1, paste0("int", k, "lapse"))
      contrast_list[[paste0(ordinal[k], "--", ordinal[k - 1], " slope")]] <- weights
    }

    # Non-adjacent differences: third--first, fourth--first, fourth--second, etc.
    if (n_interruptions >= 3) {
      for (k in 3:n_interruptions) {
        for (j in seq_len(k - 2)) {
          weights <- stats::setNames(
            rep(1, k - j),
            paste0("int", (j + 1):k, "lapse")
          )
          contrast_list[[paste0(ordinal[k], "--", ordinal[j], " slope")]] <- weights
        }
      }
    }
  }

  # Immediate level changes after each interruption.
  for (k in seq_len(n_interruptions)) {
    weights <- stats::setNames(1, paste0("int", k))
    contrast_list[[paste("level change", ordinal[k])]] <- weights
  }

  estimates <- do.call(
    rbind,
    Map(
      f = function(weights, label) {
        linear_contrast(
          model = model,
          weights = weights,
          label = label,
          alpha = alpha
        )
      },
      weights = contrast_list,
      label = names(contrast_list)
    )
  )

  rownames(estimates) <- NULL
  estimates
}
