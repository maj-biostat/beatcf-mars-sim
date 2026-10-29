## ============================================================================
## fit_trial_model.R
##
## Fits biv_loglogistic_copula.stan to data produced by
## simulate_trial_data.R, using cmdstanr. Reports posterior summaries for
## the acceleration factors AF_T1, AF_T2 and the copula correlation rho,
## plus the standard sampler diagnostics that matter for this model
## specifically (divergences, especially -- the rho boundary and the
## both-censored branch are the two places most likely to generate them).
##
## Design note on the "T1 censored implies T2 structurally unobserved" rows
## (see simulate_trial_data.R): these are passed through to Stan exactly as
## d1=0, d2=0 with a placeholder t2. This is the recommended default
## because it is exactly equivalent to a pure T1-censoring contribution
## (see the analytic argument in simulate_trial_data.R), and is simpler
## than adding a fifth censoring-pattern branch to the Stan model. If you
## prefer an explicit "T2 not at risk" code path instead of relying on this
## limiting-case equivalence, that would require extending the Stan model
## with a 5th data-driven indicator (e.g. `at_risk_for_t2`) and a
## corresponding model branch that contributes only the T1 log-survival
## term -- mathematically identical to what happens here in the limit, so
## we have not added that extra complexity, but flag it as a natural
## extension point.
## ============================================================================

suppressMessages({
  library(data.table)
  library(cmdstanr)
  library(posterior)
})

source("./R/simulate_trial_data.R")

## ---- 1. Simulate ------------------------------------------------------
true_pars <- list(
  beta0_1 = log(7),
  beta1_1 = log(1.15),
  sigma1  = 0.45,
  beta0_2 = log(60),
  beta1_2 = log(1.25),
  sigma2  = 0.55,
  rho     = 0.35
)

dt <- simulate_biv_loglogistic_trial(
  n_per_arm         = 250,
  beta0_1           = true_pars$beta0_1,
  beta1_1           = true_pars$beta1_1,
  sigma1            = true_pars$sigma1,
  beta0_2           = true_pars$beta0_2,
  beta1_2           = true_pars$beta1_2,
  sigma2            = true_pars$sigma2,
  rho               = true_pars$rho,
  admin_censor_time = 180,
  seed              = 2026
)

dt[]

cat("Censoring pattern counts (d1, d2):\n")
print(dt[, .N, by = .(d1, d2)])

## ---- 2. Assemble Stan data list ----------------------------------------
stan_data <- list(
  N   = nrow(dt),
  t1  = dt$t1_obs,
  t2  = dt$t2_obs,
  d1  = dt$d1,
  d2  = dt$d2,
  trt = dt$trt,

  ## Weakly informative priors, set with reference to the natural scale of
  ## the problem: log acceleration factors beyond +-3 (i.e. AF outside
  ## roughly [0.05, 20]) are clinically implausible for an antibiotic
  ## duration intervention, so prior_beta1_sd = 1 keeps substantial prior
  ## mass within +-2 on the log scale (AF in [0.14, 7.4]) while still being
  ## clearly dominated by the likelihood for a few hundred subjects.
  prior_beta0_sd      = 5,
  prior_beta1_sd       = 1,
  prior_log_sigma_mean = 0,
  prior_log_sigma_sd    = 1,
  prior_rho_raw_sd      = 1
)

## ---- 3. Compile and fit -------------------------------------------------
mod <- cmdstan_model("stan/biv_loglogistic_copula_2.stan")

## Stabilisation choices at the SAMPLING level (in addition to the
## likelihood-level stabilisation already built into the .stan file):
##   - adapt_delta raised to 0.95 (above the cmdstanr default of 0.8): the
##     both-censored branch's inclusion-exclusion subtraction and the
##     tanh(rho_raw) transform both create regions of the posterior with
##     locally high curvature; a higher target acceptance rate gives the
##     sampler smaller step sizes in those regions, trading some speed for
##     materially fewer divergences.
##   - max_treedepth raised to 12: bivariate AFT + copula posteriors can be
##     mildly multimodal/ridge-like between (beta0_1, sigma1) and similarly
##     for margin 2 if event counts are sparse in either tail; allowing
##     deeper trees avoids artificially truncated exploration before NUTS
##     naturally U-turns.
##   - 4 chains with reasonably long warmup (1000) for the same reasons.
fit <- mod$sample(
  data            = stan_data,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 1000,
  iter_sampling   = 1500,
  adapt_delta     = 0.95,
  max_treedepth   = 12,
  seed            = 2026,
  refresh         = 250
)

## ---- 4. Diagnostics ------------------------------------------------------
cat("\n--- Sampler diagnostics ---\n")
diag_summary <- fit$diagnostic_summary()
print(diag_summary)

## Divergent transitions and rho specifically: if any divergences occur,
## the FIRST place to look is whether they cluster at |rho_raw| large
## (i.e. rho near the +-1 boundary) or in the both-censored subjects'
## contribution -- both are diagnosable directly from posterior draws.
draws <- as_draws_df(fit$draws())

n_divergent <- sum(draws$divergent__)
cat(sprintf("\nTotal divergent transitions across all chains: %d (of %d total draws)\n",
            n_divergent, nrow(draws)))

if (n_divergent > 0) {
  cat("Divergences present -- checking whether they concentrate near the rho boundary...\n")
  div_dt <- as.data.table(draws)[, .(rho, divergent__)]
  print(div_dt[, .(mean_abs_rho = mean(abs(rho))), by = divergent__])
}

## ---- 5. Posterior summaries for the quantities of interest --------------
cat("\n--- Posterior summaries: AF_T1, AF_T2, rho, and AFT regression parameters ---\n")
summary_pars <- c("beta0_1", "beta1_1", "sigma1",
                   "beta0_2", "beta1_2", "sigma2",
                   "rho", "AF_T1", "AF_T2")

post_summary <- summarise_draws(
  fit$draws(variables = summary_pars),
  mean, median, sd,
  ~quantile(.x, probs = c(0.025, 0.975)),
  rhat, ess_bulk, ess_tail
)
print(post_summary, digits = 3)

## ---- 6. Compare to simulation truth --------------------------------------
truth_dt <- data.table(
  variable = c("beta0_1", "beta1_1", "sigma1",
               "beta0_2", "beta1_2", "sigma2", "rho", "AF_T1", "AF_T2"),
  truth = c(true_pars$beta0_1, true_pars$beta1_1, true_pars$sigma1,
            true_pars$beta0_2, true_pars$beta1_2, true_pars$sigma2,
            true_pars$rho, exp(true_pars$beta1_1), exp(true_pars$beta1_2))
)

comparison <- merge(
  as.data.table(post_summary)[, .(variable, mean, q2.5 = `2.5%`, q97.5 = `97.5%`, rhat, ess_bulk)],
  truth_dt,
  by = "variable"
)
comparison[, covered := truth >= q2.5 & truth <= q97.5]

cat("\n--- Recovery check: posterior mean / 95% CrI vs simulation truth ---\n")
print(comparison, digits = 3)

## ---- 7. Save fit object for downstream RMST / composite-estimand work ---
fit$save_object(file = "fit_biv_loglogistic_copula.RDS")
fwrite(as.data.table(draws), "posterior_draws.csv")

cat("\nSaved fit object to fit_biv_loglogistic_copula.RDS and draws to posterior_draws.csv\n")
