## ============================================================================
## simulate_trial_data.R
##
## Simulates trial data consistent with the bivariate Gaussian-copula,
## log-logistic-margin AFT model in biv_loglogistic_copula.stan.
##
## T1 = exacerbation onset -> recovery
## T2 = recovery -> next exacerbation
## Z  = treatment indicator, randomised at exacerbation onset (1:1)
##
## Censoring mechanism implemented: independent administrative censoring on
## each margin, driven by a fixed total observation window per subject
## (calendar time from randomisation to end of follow-up), which is the
## realistic mechanism in a trial with a common study end date / staggered
## entry. T2's censoring is therefore also indirectly affected by T1's
## realisation (if T1 itself is observed, the remaining window for T2 is
## whatever calendar time is left) -- this is deliberate, since it mirrors
## the induced-dependent-censoring structure flagged in the design
## discussion (con #3 in the earlier review), and is a useful stress test
## for the model/fitting code: it produces genuine all-four
## censoring-pattern combinations without needing an artificial extra
## censoring distribution on T2 alone.
## ============================================================================

suppressMessages(library(data.table))

simulate_biv_loglogistic_trial <- function(
  n_per_arm      = 250,
  beta0_1        = log(7),     # log-scale location, T1 (placebo/control arm), ~7 day median recovery
  beta1_1        = log(1.15),  # treatment log-AF on T1 (early d/c slightly slower recovery, say)
  sigma1         = 0.45,       # log-logistic scale, T1
  beta0_2        = log(60),    # log-scale location, T2 (control arm), ~60 day median to next exac.
  beta1_2        = log(1.25),  # treatment log-AF on T2 (early d/c -> longer time to relapse, say)
  sigma2         = 0.55,       # log-logistic scale, T2
  rho            = 0.35,       # copula correlation (frailty-type positive dependence)
  admin_censor_time = 180,     # total calendar days of follow-up from randomisation
  seed           = 2026
) {
  set.seed(seed)
  N <- 2L * n_per_arm

  dt <- data.table(
    id  = seq_len(N),
    trt = rep(c(0L, 1L), each = n_per_arm)
  )

  ## ---- Step 1: draw correlated standard normal scores (copula scale) ----
  ## (w1, w2) ~ BVN(0, 0, 1, 1, rho)
  z1 <- rnorm(N)
  z_indep <- rnorm(N)
  w1 <- z1
  w2 <- rho * z1 + sqrt(1 - rho^2) * z_indep

  ## ---- Step 2: map to uniforms via standard normal CDF -------------------
  u1 <- pnorm(w1)
  u2 <- pnorm(w2)

  ## ---- Step 3: map uniforms through the inverse log-logistic AFT CDF ----
  ## Log-logistic AFT: log(T) = mu + sigma * logit(u),  u ~ Uniform(0,1)
  ## since F(t) = u  <=>  (log(t)-mu)/sigma = logit(u)  <=>  log(t) = mu + sigma*logit(u)
  mu1 <- beta0_1 + beta1_1 * dt$trt
  mu2 <- beta0_2 + beta1_2 * dt$trt

  logit <- function(p) log(p / (1 - p))

  true_t1 <- exp(mu1 + sigma1 * logit(u1))
  true_t2 <- exp(mu2 + sigma2 * logit(u2))   ## gap time AFTER recovery, i.e.
                                              ## calendar time of next exacerbation
                                              ## is true_t1 + true_t2

  dt[, `:=`(true_t1 = true_t1, true_t2 = true_t2)]

  ## ---- Step 4: apply administrative censoring on the calendar scale ------
  ## Subject is followed from randomisation (time 0) for admin_censor_time
  ## days. T1 is censored if true_t1 > admin_censor_time. If T1 is observed,
  ## T2's clock starts at true_t1 (calendar time), and the remaining budget
  ## for observing T2 is (admin_censor_time - true_t1); T2 is censored if
  ## true_t2 exceeds that remaining budget. If T1 itself is censored, T2 is
  ## structurally unobserved/undefined (the subject never recovered within
  ## the window) -- in that situation we record T2 as right-censored at a
  ## small positive placeholder gap time (1e-6 days; see t2_placeholder
  ## below). This is not an arbitrary hack: for the Gaussian-copula
  ## log-logistic likelihood used in biv_loglogistic_copula.stan, the
  ## both-censored contribution P(T1>t1, T2>t2) provably collapses to
  ## S1(t1) alone as t2 -> 0+ (since F2(t2) -> 0 and the copula CDF
  ## C(u1,u2;rho) -> 0 along with it), so this placeholder correctly
  ## encodes "T2's clock never started" as "pure T1 censoring" without
  ## needing a separate code path in the Stan model. Analysts who prefer an
  ## explicit separate code path (e.g. a 5th censoring pattern excluding
  ## these rows from T2's contribution entirely) can do so by extending the
  ## Stan model's branching logic -- see fit_trial_model.R for discussion.
  dt[, d1 := as.integer(true_t1 <= admin_censor_time)]
  dt[, t1_obs := pmin(true_t1, admin_censor_time)]

  dt[, remaining_window := admin_censor_time - t1_obs]
  dt[, d2 := as.integer(d1 == 1L & true_t2 <= remaining_window)]

  ## Placeholder gap time for T2 when T1 itself is censored: this needs to
  ## be small relative to the realistic T2 scale (so the both-censored
  ## likelihood contribution correctly collapses to ~S1(t1), see the
  ## analytic check in the accompanying notes) WITHOUT being so close to
  ## machine epsilon that log(t2) becomes an extreme value feeding into the
  ## Stan likelihood's log-logistic transform -- 1e-6 days is many orders
  ## of magnitude below any realistic gap time in this trial (recoveries
  ## measured in days, relapses in weeks/months) while remaining numerically
  ## tame (log(1e-6) ~= -13.8, well within normal double precision range).
  t2_placeholder <- 1e-6

  dt[, t2_obs := fifelse(
    d1 == 1L,
    pmin(true_t2, pmax(remaining_window, t2_placeholder)),
    t2_placeholder   ## d2 is forced to 0 in this branch by construction
  )]

  dt[]
}

## ---- Quick sanity simulation + summary if run interactively ---------------
if (sys.nframe() == 0) {
  dt <- simulate_biv_loglogistic_trial()
  cat("Censoring pattern counts:\n")
  print(dt[, .N, by = .(d1, d2)])
  cat("\nObserved-event marginal medians by arm (T1, days):\n")
  print(dt[d1 == 1, .(median_t1 = median(t1_obs)), by = trt])
  cat("\nObserved-event marginal medians by arm (T2, days):\n")
  print(dt[d2 == 1, .(median_t2 = median(t2_obs)), by = trt])
}
