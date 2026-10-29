## ---------------------------------------------------------------
## Predicted P(category) over time, by treatment arm, from the fitted
## cumulative-logit spline model. Categories are formed by summing
## adjacent state probabilities:
##   minimal = state 1-3, mild = state 4-6, mod = state 7-9, sev = state 10-11
##
## Assumes `fit`, `dt`, `X`, `df_time`, and `state_levels` already exist
## from fit_cumulative_logit_spline.R (state_levels is added below in
## case you're starting a fresh session and only have the saved .rds).
## ---------------------------------------------------------------

library(data.table)
library(splines)
library(posterior)

## ---- 1. Pull posterior draws --------------------------------------------

draws <- as_draws_matrix(fit$draws(c("beta", "cutpoints")))
beta_draws <- draws[, grep("^beta\\[",       colnames(draws)), drop = FALSE]
cut_draws  <- draws[, grep("^cutpoints\\[",  colnames(draws)), drop = FALSE]
n_draws    <- nrow(beta_draws)
K          <- ncol(cut_draws) + 1L

## ---- 2. Rebuild the time spline basis exactly as used in fitting -------

spline_attrs <- readRDS("time_spline_attrs.rds")

predict_time_basis <- function(day) {
  ns(day, knots = spline_attrs$knots, Boundary.knots = spline_attrs$boundary_knots)
}

## ---- 3. Prediction grid: every day x every arm --------------------------

day_grid <- seq(min(dt$day), max(dt$day), by = 1)
trt_grid <- c("soc", "dis", "def")
grid <- CJ(day = day_grid, trt = factor(trt_grid, levels = trt_grid), sorted = FALSE)

tb <- predict_time_basis(grid$day)
dis_ind <- as.numeric(grid$trt == "dis")
def_ind <- as.numeric(grid$trt == "def")

X_grid <- cbind(tb, tb * dis_ind, tb * def_ind)
colnames(X_grid) <- colnames(X)   # must match training design matrix column order

## ---- 4. State-to-category mapping (raw state score, not the 1..K index) -

# state_levels = sorted unique raw `state` values used when fitting (from
# fit_cumulative_logit_spline.R). Recreate here if not already in session:
if (!exists("state_levels")) state_levels <- sort(unique(dt$state))

category_of_state <- cut(
  state_levels,
  breaks  = c(-Inf, 3, 6, 9, Inf),
  labels  = c("minimal", "mild", "mod", "sev")
)
# category_of_state[j] is the category for the j-th ordinal level (y = j)

## ---- 5. Compute state probabilities per draw, per grid point, then ------
## ---- collapse to the 4 categories ----------------------------------------

results <- vector("list", nrow(grid))

for (i in seq_len(nrow(grid))) {

  eta_i <- as.vector(X_grid[i, , drop = FALSE] %*% t(beta_draws))   # length n_draws

  # cumulative probs P(y <= k) for k = 1..K-1, one column per cutpoint
  cum_p <- sapply(seq_len(K - 1L), function(k) plogis(cut_draws[, k] - eta_i))
  cum_p <- cbind(cum_p, 1)                 # append P(y <= K) = 1
  cum_p <- cbind(0, cum_p)                 # prepend P(y <= 0) = 0

  # state probs: P(y = k) = P(y<=k) - P(y<=k-1); n_draws x K matrix
  state_p <- cum_p[, -1, drop = FALSE] - cum_p[, -(K + 1), drop = FALSE]

  # collapse states into the 4 categories
  cat_p <- sapply(levels(category_of_state), function(cat_lab) {
    cols <- which(category_of_state == cat_lab)
    if (length(cols) == 1) state_p[, cols] else rowSums(state_p[, cols, drop = FALSE])
  })
  colnames(cat_p) <- levels(category_of_state)

  results[[i]] <- data.table(
    day      = grid$day[i],
    trt      = grid$trt[i],
    category = rep(colnames(cat_p), each = n_draws),
    prob     = as.vector(cat_p)
  )
}

pred_long <- rbindlist(results)

## ---- 6. Summarize across posterior draws: mean + 95% credible interval --

pred_summary <- pred_long[, .(
  mean  = mean(prob),
  lower = quantile(prob, 0.025),
  upper = quantile(prob, 0.975)
), by = .(day, trt, category)]

pred_summary[, category := factor(category, levels = c("minimal", "mild", "mod", "sev"))]

## pred_summary now has one row per day x arm x category, e.g.:
##   day  trt  category   mean  lower  upper
##     0  soc   minimal  0.18   0.14   0.23
## ...

## ---- 7. Optional: plot -----------------------------------------------

# library(ggplot2)
# ggplot(pred_summary, aes(day, mean, colour = trt, fill = trt)) +
#   geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, colour = NA) +
#   geom_line() +
#   facet_wrap(~ category) +
#   labs(y = "P(category)", x = "Day") +
#   theme_minimal()
