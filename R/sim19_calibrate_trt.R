## ---------------------------------------------------------------
## Analytic calibration of b_trt_dis / b_trt_def for sim19's DGP.
##
## Key simplification exploited here: every treatment/antibiotic-timing
## term in sim19_cohort()'s linear predictor (abx_today, beta_time_post_trt,
## b_trt_dis * days_after_discon, b_trt_def * deferred_days) is a
## DETERMINISTIC function of (day_of_symptom, rand_day, trt) alone - none
## of it depends on the patient's simulated state path. Only b_prev[prev]
## and b_prev_x_time[prev]*tt depend on the stochastic state. So the daily
## transition matrix is: state-dependent part (b_prev, b_prev_x_time) +
## a state-independent shift (everything else), precomputable once per
## (rand_day, trt) as a simple day-counting schedule - no simulation
## needed to get it exactly.
##
## THIS IS A TRANSCRIPTION of sim19_cohort()'s per-day logic into a
## deterministic offset schedule + transition-matrix propagation. Treat
## it as a careful re-implementation, not a guaranteed-correct oracle -
## validate against actual simulated data before trusting it (see bottom
## of this file).
## ---------------------------------------------------------------

library(data.table)

## ---- 1. Deterministic offset schedule, per (rand_day, trt) --------------
## Reproduces sim19_cohort()'s abx_today / beta_time_post_trt / b_trt_dis /
## b_trt_def bookkeeping exactly, but without simulating any state path -
## none of these quantities depend on the state.

sim19_offset_schedule <- function(rand_day, trt, l_spec, day_seq,
                                   b_trt_dis, b_trt_def) {
  n <- length(day_seq)
  abx_today <- numeric(n)
  offset    <- numeric(n)

  total_abx_days <- 0
  abx_completed  <- 0
  deferred_days  <- 0

  for (j in seq_len(n)) {
    day_of_sympt      <- day_seq[j]
    tt                <- day_of_sympt - 1
    tt_day_from_rand  <- max(day_of_sympt - rand_day, 0)

    b_trt_dis_term <- 0
    b_trt_def_term <- 0
    beta_time_post_trt <- 0

    if (trt == "soc") {
      abx_today[j] <- as.integer(tt_day_from_rand > 0 & !abx_completed)
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * tt_day_from_rand +
        l_spec$b_time_post_trt[2] * tt_day_from_rand^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 14)
    }

    if (trt == "dis") {
      abx_today[j] <- as.integer(
        tt_day_from_rand > 0 &
        tt_day_from_rand <= l_spec$strat_dis_day &
        !abx_completed
      )
      days_after_discon <- max(tt_day_from_rand - l_spec$strat_dis_day, 0)
      b_trt_dis_term <- b_trt_dis * days_after_discon
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * tt_day_from_rand +
        l_spec$b_time_post_trt[2] * tt_day_from_rand^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 7)
    }

    if (trt == "def") {
      abx_today[j] <- as.integer(
        tt_day_from_rand > 0 &
        tt >= l_spec$strat_def_day &
        !abx_completed
      )
      deferred_days <- deferred_days +
        as.integer(tt_day_from_rand > 0 & tt < l_spec$strat_def_day)
      days_on_trt <- as.integer(tt >= l_spec$strat_def_day) *
        max(tt_day_from_rand - deferred_days, 0)
      b_trt_def_term <- b_trt_def * deferred_days
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * days_on_trt +
        l_spec$b_time_post_trt[2] * days_on_trt^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 14)
    }

    offset[j] <- l_spec$b_time_pre_trt * tt + beta_time_post_trt +
      b_trt_dis_term + b_trt_def_term
  }

  offset
}

## ---- 2. Day-by-day transition-matrix propagation of p_init --------------

sim19_propagate <- function(rand_day, trt, l_spec, b_trt_dis, b_trt_def,
                             max_day_of_sympt) {

  K <- length(l_spec$p_init)
  day_seq <- 2:max_day_of_sympt
  offsets <- sim19_offset_schedule(rand_day, trt, l_spec, day_seq,
                                    b_trt_dis, b_trt_def)

  p <- matrix(0, nrow = max_day_of_sympt, ncol = K)
  p[1, ] <- l_spec$p_init

  alpha         <- l_spec$alpha
  b_prev        <- l_spec$b_prev
  b_prev_x_time <- l_spec$b_prev_x_time

  for (j in seq_along(day_seq)) {
    day_of_sympt <- day_seq[j]
    tt <- day_of_sympt - 1

    lp <- b_prev + b_prev_x_time * tt + offsets[j]   # length-K, one lp per prev state

    cum_p <- sapply(seq_len(K - 1), function(k) plogis(alpha[k] - lp))  # K x (K-1)
    trans <- matrix(0, K, K)
    trans[, 1] <- cum_p[, 1]
    for (k in 2:(K - 1)) trans[, k] <- cum_p[, k] - cum_p[, k - 1]
    trans[, K] <- 1 - cum_p[, K - 1]

    p[day_of_sympt, ] <- as.vector(p[day_of_sympt - 1, ] %*% trans)
  }

  p   # max_day_of_sympt x K: row r = P(state) at day_of_sympt = r
}

## ---- 3. Expected days per category, mixing over the rand_day scenarios --
## Averages equally over rand_days (matches sample(l_spec$rand_days,...)
## being an unweighted draw). Sums over the FULL daily grid (day 0-27),
## not just the sparsely observed obs_days - "true" expected duration is a
## property of the underlying daily process, and this matches how the
## fitted-model comparison sums over every day 0-27, not the 10 observed
## days per patient.

sim19_expected_duration <- function(trt, l_spec, b_trt_dis, b_trt_def) {
  rand_days <- l_spec$rand_days
  max_day_of_sympt <- max(rand_days) + 27

  durs <- sapply(rand_days, function(rd) {
    p <- sim19_propagate(rd, trt, l_spec, b_trt_dis, b_trt_def, max_day_of_sympt)
    obs_window <- p[rd:(rd + 27), , drop = FALSE]   # 28 x K, day 0..27

    cat_p <- sapply(l_spec$state_lab, function(lab) {
      cols <- which(l_spec$score_state_map == lab)
      rowSums(obs_window[, cols, drop = FALSE])
    })
    colSums(cat_p)   # length-4: expected days in each category, this rand_day
  })

  rowMeans(durs)   # average across rand_day scenarios -> length-4 named vector
}

## ---- 4. Calibration via root-finding --------------------------------
## b_trt_dis only ever appears in the "dis" arm's offset, and b_trt_def
## only in "def"'s - the two calibrations are fully decoupled and can be
## solved as two independent 1-D root-finds.
##
## CHECK THIS: which category (or combination) dec_delta_ni actually
## refers to - "minimal" is used below as a placeholder. If the NI margin
## is about total time NOT in "minimal" (i.e. mild+mod+sev combined,
## "still in exacerbation"), sum those three categories' durations instead.

sim19_calibrate_trt <- function(l_spec, target_delta,
                                 target_state = "minimal",
                                 interval = c(0, 1)) {

  dur_soc <- sim19_expected_duration("soc", l_spec, 0, 0)   # b_trt_dis/def
                                                              # never apply to soc

  f_dis <- function(b) {
    dur <- sim19_expected_duration("dis", l_spec, b_trt_dis = b, b_trt_def = 0)
    dur[target_state] - dur_soc[target_state] - target_delta
  }
  f_def <- function(b) {
    dur <- sim19_expected_duration("def", l_spec, b_trt_dis = 0, b_trt_def = b)
    dur[target_state] - dur_soc[target_state] - target_delta
  }

  b_trt_dis_star <- uniroot(f_dis, interval = interval)$root
  b_trt_def_star <- uniroot(f_def, interval = interval)$root

  list(
    b_trt_dis = b_trt_dis_star,
    b_trt_def = b_trt_def_star,
    dur_soc   = dur_soc,
    dur_dis   = sim19_expected_duration("dis", l_spec, b_trt_dis_star, 0),
    dur_def   = sim19_expected_duration("def", l_spec, 0, b_trt_def_star)
  )
}

## ---- Example usage --------------------------------------------------
# source("R/libs.R"); source("R/init.R"); source("R/util.R")
# l_spec <- config::get(file = "etc/sim19/cfg-sim19-v01.yml")
# l_spec <- sim19_update_cfg(l_spec)
#
# cal <- sim19_calibrate_trt(l_spec, target_delta = -l_spec$dec_delta_ni,
#                             target_state = "minimal")
# cal$b_trt_dis; cal$b_trt_def
# cal$dur_soc; cal$dur_dis; cal$dur_def

## ---- 5. Validation: does this match the actual generative code? --------
## Run BEFORE trusting the calibration - a large-N simulation under the
## SAME parameters, using the real sim19_cohort(), compared against the
## analytic per-day state probabilities. Do this first at the current
## (zero-effect) config to validate the transcription in isolation from
## any calibration question, then again at the calibrated values.
#
# l_spec_val <- copy(l_spec)
# l_spec_val$b_trt_dis <- cal$b_trt_dis   # or 0, for the zero-effect check
# l_spec_val$b_trt_def <- cal$b_trt_def
# l_spec_val$N_pt <- c(20000)   # large N to keep Monte Carlo error small
# l_spec_val$t_0 <- seq_len(sum(l_spec_val$N_pt))
# l_spec_val$is <- 1; l_spec_val$ie <- sum(l_spec_val$N_pt)
#
# l_dat_val <- sim19_cohort(l_spec_val)
# l_tbl_val <- sim19_data_tbls(l_dat_val$d_obs, l_spec_val)
#
# # analytic curve, same grouping/grid, for comparison against l_tbl_val$d_tbl_2
# analytic_curve <- function(trt) {
#   rand_days <- l_spec_val$rand_days
#   max_day_of_sympt <- max(rand_days) + 27
#   rbindlist(lapply(rand_days, function(rd) {
#     p <- sim19_propagate(rd, trt, l_spec_val, l_spec_val$b_trt_dis, l_spec_val$b_trt_def, max_day_of_sympt)
#     obs_window <- p[rd:(rd+27), , drop = FALSE]
#     cat_p <- sapply(l_spec_val$state_lab, function(lab) {
#       cols <- which(l_spec_val$score_state_map == lab)
#       rowSums(obs_window[, cols, drop = FALSE])
#     })
#     data.table(day = 0:27, trt = trt, cat_p)
#   }))[, lapply(.SD, mean), by = .(day, trt), .SDcols = l_spec_val$state_lab]
# }
# analytic_all <- rbindlist(lapply(l_spec_val$trt_lab, analytic_curve))
# # melt and overlay against l_tbl_val$d_tbl_2$prop by day/trt/state -
# # should track closely if the transcription is correct.
