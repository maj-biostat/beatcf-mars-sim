## ---------------------------------------------------------------
## ordinal::clm() point estimation (fastest possible fit - treats rows as
## iid, which gives CONSISTENT point estimates for the marginal mean
## model regardless of the true within-subject correlation), with a
## subject-level BLOCK BOOTSTRAP supplying the "posterior-style" draws:
## each bootstrap replicate resamples whole subjects (with replacement),
## keeping every subject's full 28-day trajectory intact as one block, so
## the induced sampling variability correctly reflects the longitudinal
## dependence - unlike resampling individual rows, which would treat each
## day as an independent unit and understate uncertainty.
##
## Everything downstream (marginal category probabilities, expected days
## per category by arm, posterior-style contrasts between arms) is
## identical in structure to compute_expected_duration.R / the Bayesian
## pipeline - only the source of the draws changes, from MCMC/Laplace/
## GEE-sandwich to bootstrap replicates.
## ---------------------------------------------------------------

library(data.table)
library(ordinal)
library(splines)

## ---- 0. Setup: assumes dt has y, day, trt, id, and the spline-basis
## columns (time_b1..4, dis_x_time_b1..4, def_x_time_b1..4) built in
## prepare_data_repeated_measures.R.

stopifnot(all(c("time_b1", "dis_x_time_b1", "def_x_time_b1") %in% names(dt)))

form <- factor(y) ~ time_b1 + time_b2 + time_b3 + time_b4 +
  dis_x_time_b1 + dis_x_time_b2 + dis_x_time_b3 + dis_x_time_b4 +
  def_x_time_b1 + def_x_time_b2 + def_x_time_b3 + def_x_time_b4

K <- length(unique(dt$y))
id_levels <- unique(dt$id)
N_id <- length(id_levels)

## ---- 1. Point estimate on the full data (for reference / sanity check) --

fit_main <- clm(form, data = dt, link = "logit", Hess = FALSE)
summary(fit_main)

## ---- 2. Subject-level block bootstrap ------------------------------------

B <- 1000   # bootstrap replicates - clm() is fast, but 1000 refits on
            # ~14-28k rows will still take a while; drop to a few hundred
            # for a first pass, and consider the parallel option below

alpha_draws <- matrix(NA_real_, nrow = B, ncol = K - 1)
beta_draws  <- matrix(NA_real_, nrow = B, ncol = 12)   # 4 spline df x 3 arms
converged   <- logical(B)

set.seed(1)
for (b in seq_len(B)) {

  boot_ids <- sample(id_levels, size = N_id, replace = TRUE)

  # rbindlist keeps each sampled subject's full block of rows together -
  # this IS the block bootstrap; duplicate ids are fine since clm's
  # formula never references id, it only sees the stacked rows.
  boot_dt <- rbindlist(lapply(boot_ids, function(i) dt[id == i]))

  fit_b <- tryCatch(
    clm(form, data = boot_dt, link = "logit", Hess = FALSE),
    error   = function(e) NULL,
    warning = function(w) NULL   # non-convergence often surfaces as a warning
  )

  if (is.null(fit_b)) {
    converged[b] <- FALSE
    next
  }

  converged[b]     <- TRUE
  alpha_draws[b, ] <- fit_b$alpha    # K-1 cutpoints
  beta_draws[b, ]  <- fit_b$beta     # 12 slope coefficients, same order as `form`
}

cat(sprintf("%d / %d bootstrap replicates converged\n", sum(converged), B))
alpha_draws <- alpha_draws[converged, , drop = FALSE]
beta_draws  <- beta_draws[converged, , drop = FALSE]
n_draws     <- nrow(beta_draws)

# ---- Optional: parallel version of the loop above (uncomment to use) -----
# library(parallel)
# boot_once <- function(b) {
#   boot_ids <- sample(id_levels, size = N_id, replace = TRUE)
#   boot_dt  <- rbindlist(lapply(boot_ids, function(i) dt[id == i]))
#   fit_b <- tryCatch(clm(form, data = boot_dt, link = "logit", Hess = FALSE),
#                      error = function(e) NULL, warning = function(w) NULL)
#   if (is.null(fit_b)) return(NULL)
#   list(alpha = fit_b$alpha, beta = fit_b$beta)
# }
# res <- mclapply(seq_len(B), boot_once, mc.cores = detectCores() - 1)
# res <- Filter(Negate(is.null), res)
# alpha_draws <- do.call(rbind, lapply(res, `[[`, "alpha"))
# beta_draws  <- do.call(rbind, lapply(res, `[[`, "beta"))
# n_draws     <- nrow(beta_draws)

## ---- 3. Marginal category probabilities over the prediction grid --------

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
X_grid <- cbind(tb, tb * dis_ind, tb * def_ind)   # column order matches `form`

eta_draws <- X_grid %*% t(beta_draws)   # n_grid x n_draws

state_levels <- sort(unique(dt$y))
category_of_state <- cut(
  state_levels, breaks = c(-Inf, 3, 6, 9, Inf),
  labels = c("minimal", "mild", "mod", "sev")
)

results <- vector("list", nrow(grid))
for (i in seq_len(nrow(grid))) {
  cum_p <- sapply(seq_len(K - 1), function(k) plogis(alpha_draws[, k] - eta_draws[i, ]))
  cum_p <- cbind(0, cum_p, 1)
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
pred_long_clm <- rbindlist(results)

pred_summary_clm <- pred_long_clm[, .(
  mean  = mean(prob), lower = quantile(prob, 0.025), upper = quantile(prob, 0.975)
), by = .(day, trt, category)]

## ---- 4. Expected days per category, per arm, and bootstrap contrasts ----

duration_draws_clm <- pred_long_clm[, .(expected_days = sum(prob)),
                                     by = .(trt, category, draw_id)]

check <- duration_draws_clm[, .(total = sum(expected_days)), by = .(trt, draw_id)]
stopifnot(all(abs(check$total - length(day_grid)) < 1e-6))

duration_summary_clm <- duration_draws_clm[, .(
  mean  = mean(expected_days), lower = quantile(expected_days, 0.025),
  upper = quantile(expected_days, 0.975)
), by = .(trt, category)]
duration_summary_clm[, category := factor(category, levels = c("minimal", "mild", "mod", "sev"))]
setorder(duration_summary_clm, category, trt)
print(duration_summary_clm)

contrast_duration_clm <- function(trt_a, trt_b, cat_lab) {
  a <- duration_draws_clm[trt == trt_a & category == cat_lab, expected_days]
  b <- duration_draws_clm[trt == trt_b & category == cat_lab, expected_days]
  diff <- a - b   # paired by draw_id order, consistent across trt/category
  data.table(contrast = paste0(trt_a, " - ", trt_b), category = cat_lab,
             mean = mean(diff), lower = quantile(diff, 0.025),
             upper = quantile(diff, 0.975), p_gt_0 = mean(diff > 0))
}

contrasts_clm <- rbindlist(list(
  contrast_duration_clm("dis", "soc", "minimal"),
  contrast_duration_clm("def", "soc", "minimal"),
  contrast_duration_clm("dis", "soc", "sev"),
  contrast_duration_clm("def", "soc", "sev")
))
print(contrasts_clm)
