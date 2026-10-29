## ---------------------------------------------------------------
## Driver for predict_from_cs_gq.stan: computes population-averaged
## state probabilities on the day x trt grid directly from fit_cs's
## saved posterior draws, with no refitting. Replaces the re_mat /
## cut_draws_tiled machinery in predict_category_probs_repeated_measures.R.
## ---------------------------------------------------------------

library(cmdstanr)
library(data.table)
library(splines)
library(posterior)

## ---- 1. Build the grid design matrix (same as before - this is the only
## piece still done in R, since it's just data construction, not part of
## the random-effect integration) --------------------------------------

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
colnames(X_grid) <- colnames(X)   # match training design matrix column order

## ---- 2. Run generate_quantities() against the already-fitted model -----

mod_gq <- cmdstan_model("predict_from_cs_gq.stan")

gq <- mod_gq$generate_quantities(
  fitted_params = fit_cs,       # the mod_cs$sample() result from before
  data = list(
    K = K, P = ncol(X_grid), N_grid = nrow(grid),
    X_grid = X_grid, M = 200
  )
)

## ---- 3. Extract state_prob draws and collapse to the 4 categories ------

state_prob_draws <- as_draws_matrix(gq$draws("state_prob"))   # n_draws x (N_grid*K)
n_draws <- nrow(state_prob_draws)

if (!exists("state_levels")) state_levels <- sort(unique(dt$y))
category_of_state <- cut(
  state_levels, breaks = c(-Inf, 3, 6, 9, Inf),
  labels = c("minimal", "mild", "mod", "sev")
)

results <- vector("list", nrow(grid))
for (i in seq_len(nrow(grid))) {
  # columns for grid point i, all K states: variable names are
  # "state_prob[i,1]" ... "state_prob[i,K]"
  cols <- sprintf("state_prob[%d,%d]", i, seq_len(K))
  state_p <- state_prob_draws[, cols, drop = FALSE]

  cat_p <- sapply(levels(category_of_state), function(cat_lab) {
    s_cols <- which(category_of_state == cat_lab)
    if (length(s_cols) == 1) state_p[, s_cols] else rowSums(state_p[, s_cols, drop = FALSE])
  })

  results[[i]] <- data.table(
    day = grid$day[i], trt = grid$trt[i], draw_id = seq_len(n_draws),
    category = rep(colnames(cat_p), each = n_draws), prob = as.vector(cat_p)
  )
}
pred_long <- rbindlist(results)

## From here, compute_expected_duration.R applies unchanged - pred_long
## has the same day / trt / category / prob / draw_id structure as before.
