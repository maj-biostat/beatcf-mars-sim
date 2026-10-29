## ---------------------------------------------------------------
## Expected number of days in each category (minimal/mild/mod/sev) over
## the 28-day window, by arm, and contrasts between arms (e.g. dis - soc
## for "minimal" = expected difference in days with minimal symptoms).
##
## Valid by linearity of expectation on a sum of daily indicators:
##   E[days in state s | trt] = sum_t P(state_t = s | trt)
## which holds regardless of the within-person dependence structure
## (Markov, AR(1), independence, ...) - it only requires that the daily
## marginal probabilities themselves be correctly estimated, which is
## exactly what the population-averaged (random-effect-integrated)
## probabilities from predict_category_probs_repeated_measures.R give
## you. Conditional ("typical subject", u=0) probabilities are NOT valid
## inputs here.
##
## Requires `pred_long` from predict_category_probs_repeated_measures.R,
## modified to carry an explicit draw index (added below if not already
## present) so that days can be summed WITHIN a posterior draw before
## summarizing across draws - summing the day-level posterior means
## directly would understate uncertainty and (for nonlinear functions of
## the probabilities) can also bias the point estimate.
## ---------------------------------------------------------------

library(data.table)

## ---- 0. Tag pred_long with an explicit draw index, if not already present
## (safe to re-run even if draw_id already exists - it's recomputed
## identically since draw order is fixed by the posterior draw matrix
## used when pred_long was built).

n_draws_per_block <- pred_long[, .N, by = .(day, trt, category)]$N[1]
pred_long[, draw_id := rep(seq_len(n_draws_per_block), times = .N / n_draws_per_block)]

## ---- 1. Expected days per category, per arm, per posterior draw --------

duration_draws <- pred_long[, .(
  expected_days = sum(prob)
), by = .(trt, category, draw_id)]

## Sanity check: categories partition the state space, so for any given
## arm and draw, days should sum to exactly 28 (the number of days
## observed) across the four categories.
check <- duration_draws[, .(total = sum(expected_days)), by = .(trt, draw_id)]
stopifnot(all(abs(check$total - length(unique(pred_long$day))) < 1e-6))

## ---- 2. Posterior summary of expected days, by arm and category --------

duration_summary <- duration_draws[, .(
  mean  = mean(expected_days),
  lower = quantile(expected_days, 0.025),
  upper = quantile(expected_days, 0.975)
), by = .(trt, category)]

duration_summary[, category := factor(category, levels = c("minimal", "mild", "mod", "sev"))]
setorder(duration_summary, category, trt)

## e.g.:
##   trt  category   mean  lower  upper
##   soc   minimal   8.2    6.9    9.6
##   dis   minimal  11.4    9.8   13.1
##   def   minimal  12.0   10.3   13.8
## ... (expected days out of 28, by arm)

## ---- 3. Contrasts between arms (posterior draw-wise, so uncertainty is
## ---- carried through correctly) -----------------------------------

contrast_duration <- function(trt_a, trt_b, cat_lab) {
  a <- duration_draws[trt == trt_a & category == cat_lab, expected_days]
  b <- duration_draws[trt == trt_b & category == cat_lab, expected_days]
  diff <- a - b   # same draw_id order for both, since both come from the
                   # same underlying posterior draw sequence
  data.table(
    contrast = paste0(trt_a, " - ", trt_b),
    category = cat_lab,
    mean  = mean(diff),
    lower = quantile(diff, 0.025),
    upper = quantile(diff, 0.975),
    p_gt_0 = mean(diff > 0)   # posterior probability the contrast favors trt_a
  )
}

# Difference in expected days with minimal symptoms, dis/def vs soc:
contrasts <- rbindlist(list(
  contrast_duration("dis", "soc", "minimal"),
  contrast_duration("def", "soc", "minimal"),
  contrast_duration("dis", "soc", "sev"),
  contrast_duration("def", "soc", "sev")
))

print(contrasts)
