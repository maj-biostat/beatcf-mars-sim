## ---------------------------------------------------------------
## mgcv approximation to the cumulative-logit random-intercept model.
## Much faster than MCMC (seconds, not minutes/hours) - but read the
## caveats in the accompanying discussion before treating this as a
## drop-in replacement for the full Bayesian fit:
##   1. sigma_u (the s(id, bs="re") smoothing parameter) is estimated via
##      a LAPLACE-APPROXIMATE REML criterion - same broad category of
##      approximation as Stan's embedded Laplace, just a different,
##      more mature implementation.
##   2. The approximate posterior below (via vcov(..., unconditional=TRUE))
##      covers the spline/treatment coefficients but treats the
##      estimated cutpoints as fixed at their point estimate - cutpoint
##      uncertainty is not propagated.
## Validate against a full Stan run (at least on a subsample) before
## trusting this for a final analysis.
## ---------------------------------------------------------------

library(mgcv)
library(data.table)
library(MASS)   # mvrnorm

## ---- 1. Fit -------------------------------------------------------------
## Assumes dt has columns: day, trt (factor, "soc" reference), id, y
## (1-indexed ordinal outcome), as built in the earlier data-prep scripts.

dt[, id_f := factor(id)]

K <- max(dt$y)

fit_gam <- bam(
  y ~ trt + s(day, by = trt, bs = "cr", k = 8) + s(id_f, bs = "re"),
  family  = ocat(R = K),
  data    = dt,
  method  = "fREML",
  discrete = TRUE
)

summary(fit_gam)
cuts_hat <- fit_gam$family$getTheta(TRUE)   # length K-1, first fixed at -1
cat("Estimated cutpoints:", cuts_hat, "\n")

## ---- 2. Approximate posterior for the linear-predictor coefficients ----

n_draws <- 4000
Vb <- vcov(fit_gam, unconditional = TRUE)   # includes smoothing-parameter
                                              # uncertainty correction
coef_draws <- mvrnorm(n_draws, mu = coef(fit_gam), Sigma = Vb)

## ---- 3. Prediction grid + linear predictor draws ------------------------
## lpmatrix maps the coefficient vector to the linear predictor (holding
## the random-intercept term at its population mean, i.e. this gives the
## "typical subject" / marginal-at-random-effect-zero curve, same
## distinction as flagged earlier for the Stan version. For a fully
## population-averaged curve you'd additionally need to integrate over
## the s(id_f) random-effect distribution - see note at the bottom.)

day_grid <- seq(min(dt$day), max(dt$day), by = 1)
trt_grid <- levels(dt$trt)
grid <- CJ(day = day_grid, trt = factor(trt_grid, levels = trt_grid), sorted = FALSE)
grid[, id_f := factor(levels(dt$id_f)[1], levels = levels(dt$id_f))]  # placeholder level

Lp <- predict(fit_gam, newdata = grid, type = "lpmatrix",
              exclude = "s(id_f)")   # zero out the random-effect contribution

eta_draws <- Lp %*% t(coef_draws)   # n_grid x n_draws

## ---- 4. Category probabilities from eta + cutpoints ---------------------
## ocat: latent logistic with mean eta, so cumulative probs are the same
## plogis(cutpoint - eta) form used throughout this conversation.

cum_p_from_eta <- function(eta_vec, cuts) {
  K <- length(cuts) + 1
  cum <- sapply(cuts, function(cc) plogis(cc - eta_vec))
  cbind(0, cum, 1)
}

state_levels <- sort(unique(dt$y))
category_of_state <- cut(
  state_levels, breaks = c(-Inf, 3, 6, 9, Inf),
  labels = c("minimal", "mild", "mod", "sev")
)

results <- vector("list", nrow(grid))
for (i in seq_len(nrow(grid))) {
  cum_p <- cum_p_from_eta(eta_draws[i, ], cuts_hat)
  state_p <- cum_p[, -1, drop = FALSE] - cum_p[, -(K + 1), drop = FALSE]
  cat_p <- sapply(levels(category_of_state), function(cat_lab) {
    cols <- which(category_of_state == cat_lab)
    if (length(cols) == 1) state_p[, cols] else rowSums(state_p[, cols, drop = FALSE])
  })
  results[[i]] <- data.table(
    day = grid$day[i], trt = grid$trt[i], draw_id = seq_len(n_draws),
    category = rep(colnames(cat_p), each = n_draws), prob = as.vector(cat_p)
  )
}
pred_long_gam <- rbindlist(results)

## ---- 5. Expected days per category, per arm, and contrasts -------------
## Identical logic to compute_expected_duration.R - linearity of
## expectation makes this valid regardless of the fitting method.

duration_draws_gam <- pred_long_gam[, .(expected_days = sum(prob)),
                                     by = .(trt, category, draw_id)]

duration_summary_gam <- duration_draws_gam[, .(
  mean  = mean(expected_days),
  lower = quantile(expected_days, 0.025),
  upper = quantile(expected_days, 0.975)
), by = .(trt, category)]

contrast_duration_gam <- function(trt_a, trt_b, cat_lab) {
  a <- duration_draws_gam[trt == trt_a & category == cat_lab, expected_days]
  b <- duration_draws_gam[trt == trt_b & category == cat_lab, expected_days]
  diff <- a - b
  data.table(contrast = paste0(trt_a, " - ", trt_b), category = cat_lab,
             mean = mean(diff), lower = quantile(diff, 0.025),
             upper = quantile(diff, 0.975), p_gt_0 = mean(diff > 0))
}

contrasts_gam <- rbindlist(list(
  contrast_duration_gam("dis", "soc", "minimal"),
  contrast_duration_gam("def", "soc", "minimal")
))
print(contrasts_gam)

## ---- Note on marginal vs conditional curves -----------------------------
## The eta_draws above exclude the random-intercept term entirely (a
## "typical subject" curve), analogous to the u=0 conditional prediction
## flagged as biased for population-level summaries earlier in this
## conversation. To get the true population-averaged curve, Monte-Carlo
## integrate over the random-intercept distribution the same way as
## predict_category_probs_repeated_measures.R: extract the estimated
## between-subject SD via
##   sigma_u_hat <- sqrt(1 / fit_gam$sp["s(id_f)"])   # approx - inspect
##                                                      # fit_gam$sp names
## and add rnorm(n_draws, 0, sigma_u_hat) to eta_draws before the category-
## probability step, exactly as before. This treats sigma_u as fixed at
## its point estimate (no posterior draws for it, per caveat 1 above)
## rather than a fully Bayesian quantity.
