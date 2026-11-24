# sim_mmrm_linearity.R
# Simulation: robustness of random-slopes MMRM to nonlinear
# treatment effects in AD trials (CDR-SB, 18-month, 3-month
# intervals)
#
# Data-generating model:
#   Y_ij = beta0 + b0_i
#          + (beta1 + b1_i) * t_j
#          + delta * g(t_j, kappa) * trt_i
#          + epsilon_ij
#
# where g(t, kappa) parameterizes the treatment effect shape:
#   kappa = 1  => linear:   g(t) = t / t_max
#   kappa < 1  => early:    g(t) = (t / t_max)^kappa
#   kappa > 1  => delayed:  g(t) = (t / t_max)^kappa
#
# The total treatment effect at t_max is always delta,
# regardless of kappa. Only the *path* changes.

library(MASS)
library(nlme)
library(mmrm)

simulate_one_trial <- function(
    n_per_arm    = 200,
    visits       = c(0, 3, 6, 9, 12, 15, 18),
    beta0        = 3.2,
    beta1_yr     = 1.5,
    delta        = -0.45,
    kappa        = 1.0,
    sd_b0        = 1.0,
    sd_b1        = 0.6,
    rho_b        = 0.3,
    sigma        = 1.2,
    ar1_phi      = 0.4
) {
  t_max <- max(visits)
  t_months <- visits
  n_visits <- length(t_months)
  n_total <- 2 * n_per_arm

  trt <- rep(c(0, 1), each = n_per_arm)

  D <- matrix(
    c(sd_b0^2, rho_b * sd_b0 * sd_b1,
      rho_b * sd_b0 * sd_b1, sd_b1^2),
    nrow = 2
  )
  b <- mvrnorm(n_total, mu = c(0, 0), Sigma = D)
  b0_i <- b[, 1]
  b1_i <- b[, 2]

  ar1_cor <- ar1_phi^abs(
    outer(seq_len(n_visits), seq_len(n_visits), "-")
  )
  R <- sigma^2 * ar1_cor

  dat_list <- vector("list", n_total)
  for (i in seq_len(n_total)) {
    eps_i <- mvrnorm(1, mu = rep(0, n_visits), Sigma = R)
    t_yr <- t_months / 12
    g_t <- (t_months / t_max)^kappa
    y <- beta0 + b0_i[i] +
      (beta1_yr + b1_i[i]) * t_yr +
      delta * g_t * trt[i] +
      eps_i
    dat_list[[i]] <- data.frame(
      id      = i,
      trt     = trt[i],
      visit   = t_months,
      time_yr = t_yr,
      y       = y
    )
  }
  dat <- do.call(rbind, dat_list)
  dat$trt_f <- factor(dat$trt, labels = c("placebo", "active"))
  dat$visit_f <- factor(dat$visit)
  dat$id <- factor(dat$id)
  dat$visit_num <- as.integer(dat$visit_f)

  dat
}

fit_models <- function(dat, fit_constrained = TRUE, fit_ar1 = FALSE) {
  t_max <- max(dat$visit)
  post <- dat[dat$visit > 0, ]
  post$visit_f <- droplevels(post$visit_f)
  post$visit_num <- as.integer(post$visit_f)

  # Model 1: random-slopes (linear in time), unconstrained. Includes
  # a treatment main effect even though trt is randomized and the
  # model is fit to post-baseline data only (t = 0 excluded). The
  # main effect is the extrapolated intercept difference at t = 0. It
  # is estimable but redundant under randomization, and it is highly
  # collinear with the interaction. The 18-month contrast below
  # discards the fitted main effect and uses only the interaction *
  # 1.5, which is an incomplete model-implied contrast.
  fit_slope <- tryCatch({
    lme(
      y ~ trt_f * time_yr,
      random = ~ time_yr | id,
      data = post,
      control = lmeControl(
        opt = "optim",
        maxIter = 200,
        msMaxIter = 200
      )
    )
  }, error = function(e) NULL)

  # Model 1b: common-intercept random-slopes model that omits the
  # treatment main effect, so the two arms' fitted lines meet at the
  # unobserved t = 0. This is not cLDA (Liang and Zeger 2000; Lu
  # 2010), which also puts the baseline measurement in the response
  # vector; here baseline is excluded. Dropping the main effect
  # removes a parameter that is redundant under randomization.
  fit_slope_c <- if (fit_constrained) {
    tryCatch({
      lme(
        y ~ time_yr + trt_f:time_yr,
        random = ~ time_yr | id,
        data = post,
        control = lmeControl(
          opt = "optim",
          maxIter = 200,
          msMaxIter = 200
        )
      )
    }, error = function(e) NULL)
  } else {
    NULL
  }

  # Model 1c (opt-in, off by default so the cached sim_08 results
  # still regenerate): the common-intercept model with an AR(1)
  # within-subject residual, matching the generating model's error
  # structure. Used to test whether the default model's liberal
  # type I error comes from ignoring the AR(1) residual.
  fit_slope_c_ar1 <- if (fit_ar1) {
    tryCatch({
      lme(
        y ~ time_yr + trt_f:time_yr,
        random = ~ time_yr | id,
        correlation = corAR1(form = ~ visit_num | id),
        data = post,
        control = lmeControl(
          opt = "optim",
          maxIter = 200,
          msMaxIter = 200
        )
      )
    }, error = function(e) NULL)
  } else {
    NULL
  }

  # Model 2: standard MMRM -- marginal model,
  # unstructured covariance via mmrm package
  fit_cat <- tryCatch({
    mmrm(
      y ~ trt_f * visit_f + us(visit_f | id),
      data = post
    )
  }, error = function(e) NULL)

  results <- list()

  # --- Extract slope model results ---
  if (!is.null(fit_slope)) {
    cf <- summary(fit_slope)$tTable
    row_nm <- "trt_factive:time_yr"
    if (row_nm %in% rownames(cf)) {
      t_max_yr <- t_max / 12
      est <- cf[row_nm, "Value"] * t_max_yr
      se  <- cf[row_nm, "Std.Error"] * t_max_yr
      pv  <- cf[row_nm, "p-value"]
      results$slope <- c(
        est = est, se = se, pval = pv, converged = 1
      )
    } else {
      results$slope <- c(
        est = NA, se = NA, pval = NA, converged = 0
      )
    }
  } else {
    results$slope <- c(
      est = NA, se = NA, pval = NA, converged = 0
    )
  }

  # --- Extract constrained slope model results ---
  if (!is.null(fit_slope_c)) {
    cf_c <- summary(fit_slope_c)$tTable
    row_nm_c <- "time_yr:trt_factive"
    if (!(row_nm_c %in% rownames(cf_c))) {
      row_nm_c <- "trt_factive:time_yr"
    }
    if (row_nm_c %in% rownames(cf_c)) {
      t_max_yr <- t_max / 12
      est_c <- cf_c[row_nm_c, "Value"] * t_max_yr
      se_c  <- cf_c[row_nm_c, "Std.Error"] * t_max_yr
      pv_c  <- cf_c[row_nm_c, "p-value"]
      results$slope_c <- c(
        est = est_c, se = se_c, pval = pv_c, converged = 1
      )
    } else {
      results$slope_c <- c(
        est = NA, se = NA, pval = NA, converged = 0
      )
    }
  } else {
    results$slope_c <- c(
      est = NA, se = NA, pval = NA, converged = 0
    )
  }

  if (fit_ar1) {
    results$slope_c_ar1 <- c(
      est = NA, se = NA, pval = NA, converged = 0
    )
    if (!is.null(fit_slope_c_ar1)) {
      cf_a <- summary(fit_slope_c_ar1)$tTable
      row_a <- intersect(
        c("time_yr:trt_factive", "trt_factive:time_yr"),
        rownames(cf_a)
      )
      if (length(row_a) == 1) {
        t_max_yr <- t_max / 12
        results$slope_c_ar1 <- c(
          est = cf_a[row_a, "Value"] * t_max_yr,
          se = cf_a[row_a, "Std.Error"] * t_max_yr,
          pval = cf_a[row_a, "p-value"],
          converged = 1
        )
      }
    }
  }

  # --- Extract categorical MMRM results ---
  # trt_factive = treatment effect at reference visit (month 3)
  # trt_factive:visit_f18 = additional effect at month 18
  # Treatment effect at 18 = sum of both coefficients
  if (!is.null(fit_cat)) {
    coefs <- coef(fit_cat)
    last_visit_nm <- paste0("trt_factive:visit_f", t_max)
    trt_main <- "trt_factive"
    if (all(c(trt_main, last_visit_nm) %in% names(coefs))) {
      L <- numeric(length(coefs))
      names(L) <- names(coefs)
      L[trt_main] <- 1
      L[last_visit_nm] <- 1
      contrast <- df_1d(fit_cat, L)
      results$cat <- c(
        est = contrast$est,
        se = contrast$se,
        pval = contrast$p_val,
        converged = 1
      )
    } else {
      results$cat <- c(
        est = NA, se = NA, pval = NA, converged = 0
      )
    }
  } else {
    results$cat <- c(
      est = NA, se = NA, pval = NA, converged = 0
    )
  }

  results
}

run_simulation <- function(
    n_rep     = 1000,
    kappa_vec = c(0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0),
    ...
) {
  # Morris, White, and Crowther (2019) §4.1: the RNG seed is set ONCE
  # by the caller; this function does NOT call `set.seed()`. Per-rep
  # RNG states are captured and attached as an attribute of the return
  # value for diagnostic reproducibility of any failing replication.
  all_results <- vector("list",
    length(kappa_vec) * n_rep
  )
  rng_states <- vector("list", length(kappa_vec) * n_rep)
  idx <- 0

  for (kappa in kappa_vec) {
    message("kappa = ", kappa)
    for (rep in seq_len(n_rep)) {
      idx <- idx + 1
      rng_states[[idx]] <- .Random.seed
      dat <- simulate_one_trial(kappa = kappa, ...)
      fits <- fit_models(dat)

      all_results[[idx]] <- data.frame(
        kappa        = kappa,
        rep          = rep,
        slope_est    = fits$slope["est"],
        slope_se     = fits$slope["se"],
        slope_pval   = fits$slope["pval"],
        slope_conv   = fits$slope["converged"],
        slope_c_est  = fits$slope_c["est"],
        slope_c_se   = fits$slope_c["se"],
        slope_c_pval = fits$slope_c["pval"],
        slope_c_conv = fits$slope_c["converged"],
        cat_est      = fits$cat["est"],
        cat_se       = fits$cat["se"],
        cat_pval     = fits$cat["pval"],
        cat_conv     = fits$cat["converged"],
        row.names    = NULL
      )
    }
  }

  out <- do.call(rbind, all_results)
  attr(out, "rng_states") <- rng_states
  out
}

run_simulation_parallel <- function(
    n_rep     = 1000,
    kappa_vec = c(0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0),
    mc.cores  = max(1, parallel::detectCores() - 1),
    n_chunks_per_kappa = NULL,
    fit_ar1   = FALSE,
    ...
) {
  # The job partition decides which RNG substream each replicate
  # uses. By default it depends on mc.cores; pass n_chunks_per_kappa
  # to fix it so results do not depend on the host's core count.
  # Parallel driver for the same data-generating/fitting logic as
  # run_simulation(), used only because a full n_rep = 1000 x 7-kappa
  # x 3-model design (~1.7 s/replicate on this hardware) is
  # single-core-infeasible within a working session (~3+ hours
  # serial). Reproducibility follows the parallel extension of
  # Morris, White, and Crowther (2019) sec. 4.1 recommended by
  # L'Ecuyer et al. (2002): the caller sets RNGkind("L'Ecuyer-CMRG")
  # and a single seed once before calling this function; each
  # parallel job below is assigned its own reproducible substream via
  # parallel::nextRNGStream(), so re-running this function against
  # the same seed and mc.cores reproduces the same result, but the
  # per-job partition (and hence exact RNG consumption order) differs
  # from the serial run_simulation(), so results are not bit-identical
  # to a serial run at the same seed -- only equal in distribution.
  if (identical(RNGkind()[1], "L'Ecuyer-CMRG") == FALSE) {
    warning(
      "run_simulation_parallel() expects RNGkind() == ",
      "\"L'Ecuyer-CMRG\" for reproducible parallel substreams; ",
      "got \"", RNGkind()[1], "\"."
    )
  }

  if (is.null(n_chunks_per_kappa)) {
    n_chunks_per_kappa <- max(1, ceiling(mc.cores / length(kappa_vec)))
  }
  chunk_size <- ceiling(n_rep / n_chunks_per_kappa)

  jobs <- list()
  for (kappa in kappa_vec) {
    starts <- seq(1, n_rep, by = chunk_size)
    for (st in starts) {
      en <- min(st + chunk_size - 1, n_rep)
      jobs[[length(jobs) + 1]] <- list(
        kappa = kappa, rep_start = st, rep_end = en
      )
    }
  }

  s <- .Random.seed
  streams <- vector("list", length(jobs))
  for (i in seq_along(jobs)) {
    streams[[i]] <- s
    s <- parallel::nextRNGStream(s)
  }

  res_list <- parallel::mclapply(
    seq_along(jobs),
    function(i) {
      assign(".Random.seed", streams[[i]], envir = .GlobalEnv)
      job <- jobs[[i]]
      n_j <- job$rep_end - job$rep_start + 1
      out <- vector("list", n_j)
      for (r in seq_len(n_j)) {
        rep_id <- job$rep_start + r - 1
        dat <- simulate_one_trial(kappa = job$kappa, ...)
        fits <- fit_models(dat, fit_ar1 = fit_ar1)
        row_r <- data.frame(
          kappa        = job$kappa,
          rep          = rep_id,
          slope_est    = fits$slope["est"],
          slope_se     = fits$slope["se"],
          slope_pval   = fits$slope["pval"],
          slope_conv   = fits$slope["converged"],
          slope_c_est  = fits$slope_c["est"],
          slope_c_se   = fits$slope_c["se"],
          slope_c_pval = fits$slope_c["pval"],
          slope_c_conv = fits$slope_c["converged"],
          cat_est      = fits$cat["est"],
          cat_se       = fits$cat["se"],
          cat_pval     = fits$cat["pval"],
          cat_conv     = fits$cat["converged"],
          row.names    = NULL
        )
        if (fit_ar1) {
          row_r$slope_c_ar1_est  <- fits$slope_c_ar1[["est"]]
          row_r$slope_c_ar1_se   <- fits$slope_c_ar1[["se"]]
          row_r$slope_c_ar1_pval <- fits$slope_c_ar1[["pval"]]
          row_r$slope_c_ar1_conv <- fits$slope_c_ar1[["converged"]]
        }
        out[[r]] <- row_r
      }
      do.call(rbind, out)
    },
    mc.cores = mc.cores,
    mc.preschedule = FALSE
  )

  bad <- vapply(res_list, function(x) inherits(x, "try-error"), logical(1))
  if (any(bad)) {
    stop(
      "run_simulation_parallel(): ", sum(bad),
      " of ", length(res_list), " parallel jobs failed"
    )
  }

  out <- do.call(rbind, res_list)
  out <- out[order(out$kappa, out$rep), ]
  rownames(out) <- NULL
  out
}

summarize_results <- function(res, true_delta = -0.45) {
  # Morris et al. (2019) Table 6: report Monte Carlo SEs alongside
  # every performance estimate. `n_conv` (per method) is the number
  # of reps returning a valid estimate; convergence is reported as a
  # first-class outcome per Morris §5.1.
  res |>
    dplyr::group_by(kappa) |>
    dplyr::summarize(
      n_reps = dplyr::n(),

      slope_n_conv = sum(!is.na(slope_est)),
      slope_conv = slope_n_conv / n_reps,
      mcse_slope_conv = sqrt(
        slope_conv * (1 - slope_conv) / n_reps
      ),
      slope_bias = mean(slope_est, na.rm = TRUE) - true_delta,
      mcse_slope_bias = stats::sd(slope_est, na.rm = TRUE) /
        sqrt(slope_n_conv),
      slope_emp_se = stats::sd(slope_est, na.rm = TRUE),
      mcse_slope_emp_se = slope_emp_se /
        sqrt(2 * (slope_n_conv - 1)),
      slope_mean_se = mean(slope_se, na.rm = TRUE),
      slope_power = mean(slope_pval < 0.05, na.rm = TRUE),
      mcse_slope_power = sqrt(
        slope_power * (1 - slope_power) / slope_n_conv
      ),
      slope_coverage = mean(
        abs(slope_est - true_delta) < 1.96 * slope_se,
        na.rm = TRUE
      ),
      mcse_slope_coverage = sqrt(
        slope_coverage * (1 - slope_coverage) / slope_n_conv
      ),

      slope_c_n_conv = sum(!is.na(slope_c_est)),
      slope_c_conv = slope_c_n_conv / n_reps,
      mcse_slope_c_conv = sqrt(
        slope_c_conv * (1 - slope_c_conv) / n_reps
      ),
      slope_c_bias = mean(slope_c_est, na.rm = TRUE) - true_delta,
      mcse_slope_c_bias = stats::sd(slope_c_est, na.rm = TRUE) /
        sqrt(slope_c_n_conv),
      slope_c_emp_se = stats::sd(slope_c_est, na.rm = TRUE),
      mcse_slope_c_emp_se = slope_c_emp_se /
        sqrt(2 * (slope_c_n_conv - 1)),
      slope_c_mean_se = mean(slope_c_se, na.rm = TRUE),
      slope_c_power = mean(slope_c_pval < 0.05, na.rm = TRUE),
      mcse_slope_c_power = sqrt(
        slope_c_power * (1 - slope_c_power) / slope_c_n_conv
      ),
      slope_c_coverage = mean(
        abs(slope_c_est - true_delta) < 1.96 * slope_c_se,
        na.rm = TRUE
      ),
      mcse_slope_c_coverage = sqrt(
        slope_c_coverage * (1 - slope_c_coverage) / slope_c_n_conv
      ),

      cat_n_conv = sum(!is.na(cat_est)),
      cat_conv = cat_n_conv / n_reps,
      mcse_cat_conv = sqrt(
        cat_conv * (1 - cat_conv) / n_reps
      ),
      cat_bias = mean(cat_est, na.rm = TRUE) - true_delta,
      mcse_cat_bias = stats::sd(cat_est, na.rm = TRUE) /
        sqrt(cat_n_conv),
      cat_emp_se = stats::sd(cat_est, na.rm = TRUE),
      mcse_cat_emp_se = cat_emp_se /
        sqrt(2 * (cat_n_conv - 1)),
      cat_mean_se = mean(cat_se, na.rm = TRUE),
      cat_power = mean(cat_pval < 0.05, na.rm = TRUE),
      mcse_cat_power = sqrt(
        cat_power * (1 - cat_power) / cat_n_conv
      ),
      cat_coverage = mean(
        abs(cat_est - true_delta) < 1.96 * cat_se,
        na.rm = TRUE
      ),
      mcse_cat_coverage = sqrt(
        cat_coverage * (1 - cat_coverage) / cat_n_conv
      ),
      .groups = "drop"
    )
}

#' True value of the slope estimand
#'
#' The slope estimand is the between-arm difference in the
#' least-squares rate of change of the true mean trajectory over the
#' post-baseline visits, scaled to the 18-month horizon. For
#' balanced, complete data the unconstrained random-slopes model's
#' interaction estimate targets exactly this quantity, because its
#' mean model contains each subject's random-effects design.
#'
#' @param kappa Shape parameter(s) of the treatment effect.
#' @param delta Treatment effect at the final visit.
#' @param visits Post-baseline visit months used in the fit.
#' @return Numeric vector, one value per `kappa`.
slope_estimand <- function(
    kappa,
    delta  = -0.45,
    visits = c(3, 6, 9, 12, 15, 18)
) {
  t_max <- max(visits)
  t_yr <- visits / 12
  vapply(kappa, function(k) {
    g <- delta * (visits / t_max)^k
    stats::cov(t_yr, g) / stats::var(t_yr) * (t_max / 12)
  }, numeric(1))
}

#' Degrees of freedom implied by a two-sided t-test p-value
#'
#' The saved results store each contrast's estimate, SE, and
#' two-sided p-value but not its degrees of freedom. This recovers
#' the df by solving `2 * pt(-|est / se|, df) = pval` for `df`.
#' Rows where the p-value is too close to 0 or 1 to pin the df down
#' return `NA`.
#'
#' @param est,se,pval Numeric vectors of equal length.
#' @return Numeric vector of implied degrees of freedom.
implied_df <- function(est, se, pval) {
  t_abs <- abs(est / se)
  vapply(seq_along(t_abs), function(i) {
    p <- pval[i]
    t_i <- t_abs[i]
    if (!is.finite(p) || !is.finite(t_i) || p < 1e-10 || p > 0.5) {
      return(NA_real_)
    }
    f <- function(log_df) 2 * stats::pt(-t_i, exp(log_df)) - p
    bounds <- log(c(1, 1e7))
    if (sign(f(bounds[1])) == sign(f(bounds[2]))) return(NA_real_)
    exp(stats::uniroot(f, bounds, tol = 1e-10)$root)
  }, numeric(1))
}

#' Coverage using each model's own reference distribution
#'
#' `summarize_results()` uses the normal critical value 1.96 for all
#' models. This recomputes coverage with a t critical value whose df
#' is the median df implied by each model's own p-values (residual
#' df for the `lme` fits, Satterthwaite df for `mmrm`).
#'
#' @param res Raw replicate results (`sim_08.rds$res`).
#' @param true_delta True treatment effect at the final visit.
#' @param models Model prefixes in `res`.
#' @return Tibble with `kappa`, then `<model>_df`, `<model>_crit`,
#'   and `<model>_coverage_t` for each model.
coverage_model_df <- function(
    res,
    true_delta = -0.45,
    models = c('slope', 'slope_c', 'cat')
) {
  out <- tibble::tibble(kappa = sort(unique(res$kappa)))
  for (m in models) {
    est <- res[[paste0(m, '_est')]]
    se <- res[[paste0(m, '_se')]]
    df_m <- stats::median(
      implied_df(est, se, res[[paste0(m, '_pval')]]),
      na.rm = TRUE
    )
    crit <- stats::qt(0.975, df_m)
    covered <- abs(est - true_delta) < crit * se
    out[[paste0(m, '_df')]] <- df_m
    out[[paste0(m, '_crit')]] <- crit
    out[[paste0(m, '_coverage_t')]] <- as.numeric(
      tapply(covered, res$kappa, mean, na.rm = TRUE)[
        as.character(out$kappa)
      ]
    )
  }
  out
}
