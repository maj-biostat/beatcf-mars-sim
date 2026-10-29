## ---------------------------------------------------------------
## Data prep for the repeated-measures versions of the model
## (AR(1) latent process, or random-intercept / compound symmetry).
## Builds on the same fixed-effects design matrix X as before, and adds
## the subject (id_idx) and time (time_idx) indices both variants need.
## ---------------------------------------------------------------

library(data.table)
library(splines)

dt <- fread("data.csv")
setorder(dt, id, day)   # AR(1) requires rows in time order within id

dt[, trt := factor(trt, levels = c("soc", "dis", "def"))]
stopifnot(!anyNA(dt$trt))

state_levels <- sort(unique(dt$state))
K <- length(state_levels)
dt[, y := match(state, state_levels)]

## ---- Fixed-effects design matrix (unchanged from before) ---------------

df_time <- 4
time_basis <- ns(dt$day, df = df_time, Boundary.knots = range(dt$day))
saveRDS(
  list(knots = attr(time_basis, "knots"),
       boundary_knots = attr(time_basis, "Boundary.knots"),
       df = df_time),
  file = "time_spline_attrs.rds"
)

dis_ind <- as.numeric(dt$trt == "dis")
def_ind <- as.numeric(dt$trt == "def")

X_time <- time_basis
X_dis  <- time_basis * dis_ind
X_def  <- time_basis * def_ind
colnames(X_time) <- paste0("time_b", seq_len(df_time))
colnames(X_dis)  <- paste0("dis_x_time_b", seq_len(df_time))
colnames(X_def)  <- paste0("def_x_time_b", seq_len(df_time))

X <- cbind(X_time, X_dis, X_def)

## ---- Subject and time indices -------------------------------------------

# Stable id -> 1..N_id mapping; save it, since predict-time code and any
# future re-fit need the SAME mapping.
id_levels <- sort(unique(dt$id))
dt[, id_idx := match(id, id_levels)]
N_id <- length(id_levels)

# time_idx = 1..T. Requires day to be a consecutive integer sequence,
# common to every subject (checked below). day = 0..27 here -> time_idx
# = day + 1.
day_levels <- sort(unique(dt$day))
T <- length(day_levels)
stopifnot(all(day_levels == seq(min(day_levels), max(day_levels))))  # no gaps overall
dt[, time_idx := match(day, day_levels)]

# Confirm the panel really is balanced (every id has all T time points) -
# the discrete-time AR(1) model assumes this. If it's not balanced in
# your real data (dropout, irregular visit days), the AR(1) recursion
# above needs to move to a continuous-time (Ornstein-Uhlenbeck) form with
# rho^(delta_days) instead of a fixed rho per step - flag this rather
# than silently getting it wrong.
panel_check <- dt[, .N, by = id]
stopifnot(all(panel_check$N == T))

saveRDS(list(id_levels = id_levels, day_levels = day_levels),
        file = "id_time_index_maps.rds")

## ---- Assemble Stan data ---------------------------------------------

# AR(1) version:
stan_data_ar1 <- list(
  N = nrow(dt), K = K, P = ncol(X), N_id = N_id, T = T,
  X = X, y = dt$y, id_idx = dt$id_idx, time_idx = dt$time_idx
)

# Random-intercept / compound-symmetry version (no time_idx/T needed):
stan_data_cs <- list(
  N = nrow(dt), K = K, P = ncol(X), N_id = N_id,
  X = X, y = dt$y, id_idx = dt$id_idx
)

## ---- Fit both, e.g.: ---------------------------------------------------
# library(cmdstanr)
# mod_ar1 <- cmdstan_model("cumulative_logit_spline_ar1.stan")
# fit_ar1 <- mod_ar1$sample(data = stan_data_ar1, seed = 1,
#                            chains = 4, parallel_chains = 4,
#                            iter_warmup = 1000, iter_sampling = 1000,
#                            adapt_delta = 0.95, max_treedepth = 12)
# # AR(1) has ~112k extra latent parameters (N_id x T) - expect this to be
# # markedly slower than the CS or no-repeated-measures versions.
#
# mod_cs <- cmdstan_model("cumulative_logit_spline_cs.stan")
# fit_cs <- mod_cs$sample(data = stan_data_cs, seed = 1,
#                          chains = 4, parallel_chains = 4,
#                          iter_warmup = 1000, iter_sampling = 1000,
#                          adapt_delta = 0.9)
#
# # Compare via LOO using each model's log_lik:
# library(loo)
# loo_compare(fit_ar1$loo(), fit_cs$loo())
#
# # Check where rho lands - this is the key diagnostic for whether AR(1)
# # is buying you anything over CS:
# fit_ar1$summary("rho")
