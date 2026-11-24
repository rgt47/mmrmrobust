# run_sim_08_null_ar1.R
# Null-scenario (delta = 0) check of the common-intercept
# random-slopes model with an AR(1) within-subject residual
# (fit_models(fit_ar1 = TRUE)). The default common-intercept model
# rejects too often under the null in sim_08_null.rds. This run tests
# whether matching the generating model's AR(1) residual removes the
# excess. It refits the three default models as well, so the default
# and AR(1) variants are compared on the same replicates.
#
# Usage (from the mmrmrobust package root):
#   Rscript analysis/scripts/run_sim_08_null_ar1.R
#
# Saves analysis/data/derived_data/sim_08_null_ar1.rds.

here_root <- function() {
  d <- getwd()
  for (i in seq_len(8)) {
    if (file.exists(file.path(d, "DESCRIPTION")) &&
        file.exists(file.path(d, "analysis", "scripts",
          "sim_mmrm_linearity.R"))) {
      return(d)
    }
    parent <- dirname(d)
    if (identical(parent, d)) break
    d <- parent
  }
  stop("Could not locate the mmrmrobust package root from ", getwd())
}

root <- here_root()
source(file.path(root, "analysis", "scripts", "sim_mmrm_linearity.R"))

# Distinct seed from run_sim_08.R (20260310) and run_sim_08_null.R
# (20260320).
RNGkind("L'Ecuyer-CMRG")
set.seed(20260330)

n_sim_reps <- as.integer(Sys.getenv("SIM08_AR1_NREP", "1000"))
mc_cores <- as.integer(Sys.getenv(
  "SIM08_CORES", max(1, parallel::detectCores() - 1)
))
message("Running AR(1) null check, n_rep = ", n_sim_reps,
  ", on ", mc_cores, " cores...")
sim_raw <- run_simulation_parallel(
  n_rep     = n_sim_reps,
  kappa_vec = 1.0,
  mc.cores  = mc_cores,
  n_chunks_per_kappa = 8,
  fit_ar1   = TRUE,
  n_per_arm = 200,
  delta     = 0
)

rej <- function(p) mean(p < 0.05, na.rm = TRUE)
n_ok <- function(x) sum(!is.na(x))
models <- c("slope", "slope_c", "slope_c_ar1", "cat")
summary_tab <- data.frame(
  model = models,
  n_conv = vapply(models, function(m) {
    n_ok(sim_raw[[paste0(m, "_est")]])
  }, numeric(1)),
  type1 = vapply(models, function(m) {
    rej(sim_raw[[paste0(m, "_pval")]])
  }, numeric(1)),
  emp_se = vapply(models, function(m) {
    stats::sd(sim_raw[[paste0(m, "_est")]], na.rm = TRUE)
  }, numeric(1)),
  mean_se = vapply(models, function(m) {
    mean(sim_raw[[paste0(m, "_se")]], na.rm = TRUE)
  }, numeric(1)),
  row.names = NULL
)
summary_tab$mcse_type1 <- sqrt(
  summary_tab$type1 * (1 - summary_tab$type1) / summary_tab$n_conv
)
print(summary_tab)

out_path <- file.path(root, "analysis", "data", "derived_data",
  "sim_08_null_ar1.rds")
saveRDS(
  list(
    res = sim_raw, summary = summary_tab,
    run_info = list(
      n_rep = n_sim_reps, mc_cores = mc_cores,
      n_chunks_per_kappa = 8, seed = 20260330,
      r_version = R.version.string
    )
  ),
  out_path
)
message("Saved ", out_path)
