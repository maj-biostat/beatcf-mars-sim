## ---------------------------------------------------------------
## Predicted P(category) over time by arm, from either the AR(1) or the
## compound-symmetry (random-intercept) fit.
##
## KEY POINT: because the link is nonlinear (logit), the population-
## average probability is NOT what you get by plugging in
## random-effect = 0 (that gives the probability for a "typical" / median
## subject, which is a different, smaller-variance quantity). Getting the
## true population-averaged curve requires integrating the predicted
## probability over the estimated random-effect distribution
## (Monte Carlo below). Both the AR(1) latent process and the random
## intercept are, MARGINALLY, mean-zero normal at any given day - so the
## same integration approach works for either model, using:
##   AR(1): marginal SD = sigma_b / sqrt(1 - rho^2)   (stationary SD)
##   CS   : marginal SD = sigma_u
## ---------------------------------------------------------------

library(data.table)
library(splines)
library(posterior)

model_type <- "ar1"   # or "cs" - set to match whichever fit object you're using

## ---- 1. Posterior draws --------------------------------------------------

if (model_type == "ar1") {
  draws <- as_draws_matrix(fit_ar1$draws(c("beta", "cutpoints", "sigma_b", "rho")))
  sigma_b_draws <- draws[, "sigma_b"]
  rho_draws     <- draws[, "rho"]
  marginal_sd   <- sigma_b_draws / sqrt(1 - rho_draws^2)   # stationary SD of b_t
} else {
  draws <- as_draws_matrix(fit_cs$draws(c("beta", "cutpoints", "sigma_u")))
  marginal_sd <- draws[, "sigma_u"]
}

beta_draws <- draws[, grep("^beta\\[",      colnames(draws)), drop = FALSE]
cut_draws  <- draws[, grep("^cutpoints\\[", colnames(draws)), drop = FALSE]
n_draws    <- nrow(beta_draws)
K          <- ncol(cut_draws) + 1L

## ---- 2. Rebuild the time spline basis + grid (same as before) -----------

spline_attrs <- readRDS("time_spline_attrs.rds")
predict_time_basis <- function(day) {
  ns(day, knots = spline_attrs$knots, Boundary.knots = spline_attrs$boundary_knots)
}

day_grid <- seq(min(dt$day), max(dt$day), by = 1)
trt_grid <- c("soc", "dis", "def")
grid <- CJ(day = day_grid, trt = factor(trt_grid, levels = trt_grid), sorted = FALSE)

tb <- predict_time_basis(grid$day)
dis_ind <- as.numeric(grid$trt == "dis")
def_ind <- as.numeric(grid$trt == "def")
X_grid <- cbind(tb, tb * dis_ind, tb * def_ind)
colnames(X_grid) <- colnames(X)   # must match training design matrix column order

if (!exists("state_levels")) state_levels <- sort(unique(dt$state))
category_of_state <- cut(
  state_levels, breaks = c(-Inf, 3, 6, 9, Inf),
  labels = c("minimal", "mild", "mod", "sev")
)

## ---- 3. Marginal (population-averaged) category probabilities ----------
## Nested Monte Carlo: for each posterior draw, simulate M draws of the
## random effect from its (stationary) marginal distribution, compute the
## category probabilities, and average over M -> per-draw estimate of the
## population-averaged probability. Posterior mean/CI is then taken across
## draws, so the reported interval reflects genuine posterior uncertainty,
## not simulation noise (M just needs to be "large enough" - raise it if
## the resulting curves look jittery).

M <- 200

results <- vector("list", nrow(grid))

for (i in seq_len(nrow(grid))) {

  eta_fixed <- as.vector(X_grid[i, , drop = FALSE] %*% t(beta_draws))   # length n_draws

  # simulate random effects: row i uses marginal_sd[i], recycled across M reps
  re_mat  <- matrix(rnorm(n_draws * M, mean = 0, sd = rep(marginal_sd, M)),
                     nrow = n_draws, ncol = M)
  eta_full <- re_mat + eta_fixed   # recycles eta_fixed down each column

  eta_vec        <- as.vector(eta_full)                       # length n_draws*M
  cut_draws_tiled <- cut_draws[rep(seq_len(n_draws), times = M), , drop = FALSE]

  cum_p <- sapply(seq_len(K - 1L), function(k) plogis(cut_draws_tiled[, k] - eta_vec))
  cum_p <- cbind(0, cum_p, 1)

  state_p <- cum_p[, -1, drop = FALSE] - cum_p[, -(K + 1), drop = FALSE]  # (n_draws*M) x K

  cat_p <- sapply(levels(category_of_state), function(cat_lab) {
    cols <- which(category_of_state == cat_lab)
    if (length(cols) == 1) state_p[, cols] else rowSums(state_p[, cols, drop = FALSE])
  })
  colnames(cat_p) <- levels(category_of_state)

  # collapse the M simulations -> per-draw MC estimate of the marginal prob
  cat_p_per_draw <- sapply(colnames(cat_p), function(cat_lab) {
    rowMeans(array(cat_p[, cat_lab], dim = c(n_draws, M)))
  })

  results[[i]] <- data.table(
    day      = grid$day[i],
    trt      = grid$trt[i],
    category = rep(colnames(cat_p_per_draw), each = n_draws),
    prob     = as.vector(cat_p_per_draw)
  )
}

pred_long <- rbindlist(results)

pred_summary <- pred_long[, .(
  mean  = mean(prob),
  lower = quantile(prob, 0.025),
  upper = quantile(prob, 0.975)
), by = .(day, trt, category)]

pred_summary[, category := factor(category, levels = c("minimal", "mild", "mod", "sev"))]

## ---- 4. (Optional, cheap) conditional "typical subject" prediction -----
## Sets the random effect to exactly 0 rather than integrating over its
## distribution. This is NOT the population-average curve (it under-
## states spread toward the extremes because of the nonlinear link) but
## is sometimes of separate interest (e.g. "a subject at the random-
## effect mean"). Same code as the very first prediction script, no MC
## needed since there's no random effect to integrate over.

# eta <- X_grid %*% t(beta_draws)   # etc., as in predict_category_probs.R
