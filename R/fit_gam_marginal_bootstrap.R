## ---------------------------------------------------------------
## Marginal (population-averaged) GAM fit directly - no s(id, bs="re").
## Since uncertainty comes entirely from the block bootstrap below, the
## random intercept was only ever adding a conditional/subject-specific
## re-interpretation of the fixed effects that then had to be corrected
## for at prediction time - and wasn't being correctly corrected
## (exclude="s(id)" zeroes the RE but doesn't integrate over it). Fitting
## the marginal model directly sidesteps that translation problem
## entirely: eta below IS the population-averaged linear predictor, no
## conditional-to-marginal correction needed.
##
## Also fixes a second gap: cuts_hat in the previous version was a single
## point estimate reused for all 1000 draws (no cutpoint uncertainty
## propagated). Genuine bootstrap refits give per-replicate cutpoints,
## closing that gap as a side effect.
## ---------------------------------------------------------------

library(mgcv)
library(data.table)

K <- l_mod$ld$K
dt_obs <- l_dat$d_obs
id_levels <- sort(unique(dt_obs$id))
N_id <- length(id_levels)

## ---- 1. Point estimate on the full data (for reference / sanity check) --

fit_main <- bam(
  y ~ trt + s(day, by = trt, bs = "cr", k = 4),
  family   = ocat(R = K),
  data     = dt_obs,
  method   = "fREML",
  discrete = TRUE
)
fit_main

## ---- 2. Prediction grid --------------------------------------------------

day_grid <- seq(min(dt_obs$day), max(dt_obs$day), by = 1)
trt_grid <- levels(dt_obs$trt)
d_grid <- CJ(day = day_grid, trt = factor(trt_grid, levels = trt_grid), sorted = FALSE)

## ---- 3. Subject-level block bootstrap ------------------------------------

B <- 1000
eta_list  <- vector("list", B)
cuts_list <- vector("list", B)
converged <- logical(B)

set.seed(1)
for (b in seq_len(B)) {

  boot_ids <- sample(id_levels, size = N_id, replace = TRUE)
  boot_dt  <- rbindlist(lapply(boot_ids, function(i) dt_obs[id == i]))

  fit_b <- tryCatch(
    bam(y ~ trt + s(day, by = trt, bs = "cr", k = 4),
        family = ocat(R = K), data = boot_dt, method = "fREML", discrete = TRUE),
    error   = function(e) NULL,
    warning = function(w) NULL
  )

  if (is.null(fit_b)) { converged[b] <- FALSE; next }

  converged[b] <- TRUE
  lp_b <- predict(fit_b, newdata = d_grid, type = "lpmatrix")
  eta_list[[b]]  <- as.vector(lp_b %*% coef(fit_b))   # length n_grid
  cuts_list[[b]] <- fit_b$family$getTheta(TRUE)        # length K-1
}

cat(sprintf("%d / %d bootstrap replicates converged\n", sum(converged), B))

eta_draws  <- do.call(cbind, eta_list[converged])    # n_grid x n_draws
cuts_draws <- do.call(rbind, cuts_list[converged])   # n_draws x (K-1)
n_draws    <- ncol(eta_draws)

## ---- 4. State / category probabilities, per bootstrap draw --------------
## Cutpoints now vary by draw (cuts_draws[,k]), not a single fixed cuts_hat.

cum_p_from_eta_draws <- function(eta_vec, cuts_mat) {
  # eta_vec: length n_draws (one eta per draw, for one grid row)
  # cuts_mat: n_draws x (K-1)  (one cutpoint set per draw)
  cum <- sapply(seq_len(ncol(cuts_mat)), function(k) plogis(cuts_mat[, k] - eta_vec))
  cbind(0, cum, 1)
}

state_lab_map <- cut(
  l_spec$state_opts, breaks = c(-Inf, 3, 6, 9, Inf),
  labels = c("minimal", "mild", "mod", "sev")
)

res <- vector("list", nrow(d_grid))
for (i in seq_len(nrow(d_grid))) {

  cum_p   <- cum_p_from_eta_draws(eta_draws[i, ], cuts_draws)
  state_p <- cum_p[, -1, drop = FALSE] - cum_p[, -(K + 1), drop = FALSE]

  cat_p <- sapply(levels(state_lab_map), function(cat_lab) {
    cols <- which(state_lab_map == cat_lab)
    if (length(cols) == 1) state_p[, cols] else rowSums(state_p[, cols, drop = FALSE])
  })

  res[[i]] <- data.table(
    day = d_grid$day[i], trt = d_grid$trt[i], ix_draw = seq_len(n_draws),
    state_lab = rep(colnames(cat_p), each = n_draws), prob = as.vector(cat_p)
  )
}
d_pred_l <- rbindlist(res)

## From here, compute_expected_duration.R applies unchanged (rename
## columns to match: day/trt/category/prob/draw_id).
