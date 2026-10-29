library(data.table)
library(cmdstanr)

source("./R/data-sim18-tmp.R")  # brings in sim_cf_trial() etc.

##------------------------------------------------------------
## 1. Simulate
##------------------------------------------------------------


sim <- sim_cf_trial(n = 100)

obs <- copy(sim$observed)

setorder(obs, id, day)

##------------------------------------------------------------
## 2. Build transition pairs (prev_state, next_state, gap_len,
##    day_start) per subject, dropping the first row (day 0,
##    no previous observation).
##------------------------------------------------------------

obs[, `:=`(
  prev_state = shift(state, 1L),
  prev_day   = shift(day, 1L)
), by = id]

# For the day zero of onset, we have no prev state. We can either assume that they
# were well the day before or just drop that observation and include it in day 1
# of follow up. I do the latter.
obs[, gap_len := day - prev_day]
obs <- obs[day != 0]
# gives 16 days of follow up per pt 14 whole days and then 1 obs in wk 3 and 4

# soc = reference (matches sim tx=1.00)
trt_levels <- c("soc", "def", "discon") 
obs[, trt_idx := match(trt, trt_levels)]


stan_data <- list(
  N            = nrow(pairs),
  n_subj       = uniqueN(pairs$id),
  n_trt        = 1, # length(trt_levels),
  max_day      = 28L,
  n_rw         = 28L,
  prev_state   = pairs$prev_state,
  next_state   = pairs$state1,
  day_start    = pairs$day_start,
  gap_len      = pairs$gap_len,
  trt          = pairs$trt_idx,
  subj         = pairs$subj_idx,
  n_report_days = 28L,
  report_days   = 1:28
)

##------------------------------------------------------------
## 3. Compile and fit
##------------------------------------------------------------

mod <- cmdstan_model("./stan/cf-markov-1.stan")

fit <- mod$sample(
  data = stan_data,
  chains = 1,
  parallel_chains = 1,
  iter_warmup = 100,
  iter_sampling = 100,
  refresh = 10,
  max_treedepth = 11
)

fit$profiles()

# fit <- mod$pathfinder(
#   data = stan_data, num_paths=20,
#   single_path_draws=200,
#   history_size=50, max_lbfgs_iters=100,
#   refresh = 100, draws = 2000
#   )

fit$cmdstan_diagnose()

##------------------------------------------------------------
## 4. Recovery checks against simulation truth
##------------------------------------------------------------

fit$summary(variables = c("alpha", "b_prev_raw", "b_trt_raw", "sigma_rw"))
d_post <- data.table(
  fit$draws(variables = c("occ"), format = "matrix")
)
colMeans(d_post)

## Expected symptom-free days by arm, posterior summary
esfd_draws <- fit$draws("esfd", format = "draws_matrix")
colnames(esfd_draws) <- trt_levels
print(round(apply(esfd_draws, 2, function(x) c(mean = mean(x), sd = sd(x))), 2))

## Compare to simulator's own "truth" (latent daily process)
print(sim$symptom_free[, .(mean_days = mean(symptom_free_days)), by = trt])

## Occupancy curves vs simulator's empirical occupancy
occ_draws <- fit$draws("occ", format = "draws_array")
# occ has dims [iteration, chain, trt*day*state] flattened by Stan's
# column-major array order; easiest to summarise via posterior::
library(posterior)
occ_summary <- as_draws_df(fit$draws("occ")) |> as.data.table()
# (left for M to reshape per preferred plotting workflow; flagging
#  that Stan's array[trt, day] vector[3] flattens as
#  occ[trt,day,state] -> name pattern occ[k,d,s])

## Recrudescence
print(fit$summary(c("p_recrudesced_by_28", "mean_day_recrudescence")))
print(sim$recrudescence[, .(recrudescence = mean(recrudescence)), by = trt])
