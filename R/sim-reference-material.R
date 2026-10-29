# 
# BEAT CF MARS - design simulation (sim-19)
#
# Bayesian adaptive design for antibiotic management of CF exacerbations. 
# Three regimens are compared on the expected number of days (over the 28 days 
# from randomisation) spent in the "minimal" symptom state:
#
#   soc  standard care, full course of abx from randomisation
#   dis  discontinue, shortened abx course (strat_dis_day)
#   def  defer, abx delayed until strat_def_day days from symptom onset
#
# Both dis and def are assessed against soc on the non-inferiority margin 
# dec_delta_ni (days). The comparisons are made on the posterior of 
#
#   delta_dis = dis - soc  
#   delta_def = def - soc  
#
# in the probability of being in the minimal state (see sim_19_post_smry).
#
#   ni:  P(delta > -dec_delta_ni) > dec_thresh_ni  -> non-inferior
#   fut: P(delta < -dec_delta_ni) > dec_thresh_fut -> futile
#
# Once either rule is met for an arm the question for that arm is resolved 
# and the arm receives no further enrolment. The trial stops when both arms 
# are resolved or the final cohort has been analysed.
#
# Data generation is a Markov ordinal logistic process over the 11 symptom 
# scores starting from onset of the exacerbation (sim_19_cohort). Patients 
# are randomised some days after onset and then observed on obs_days. The 
# analysis model (stan/sim-19-v01.stan) is a cumulative-logit mixed model 
# (spline in time by regimen with a random intercept) and is NOT the same 
# as the DGP, which is deliberate.
#
# Structure (as per sim-05 chilli and the roadmap sims):
# - this file is stand-alone. Functions are prefixed sim_19_. 
# - run method and config are command line arguments
#     Rscript sim-19.R sim_19_run cfg-sim-19-v01.yml
#     Rscript sim-19.R sim_19_calibrate_trt cfg-sim-19-v01.yml
#   the config is read from etc/ and the results are written to data/sim-19/
# - alternative stan models are registered in l_mod (see Models) and selected
#   with `mod` in the config. A model brings its own data and fit functions 
#   (fn_data, fn_stanfit in sim_19_run_trial) and its own parameter block 
#   in the config (m_1_par for m_1 etc.)
# - set SIM19_SOURCE_ONLY=true to source the functions (e.g. in a report) 
#   without compiling models or kicking off a run.
#
# Notes on behaviour carried over unchanged from sim19.R:
# - the decision rules (sim_19_dec_smry) and d_post_smry_2 are formed over 
#   posterior draws x days of the daily difference in Pr(state), not over 
#   expected days. See the NOTE in sim_19_dec_smry.
# - the spline basis for the prediction grid is built on the grid days, not
#   with the knots of the fitting basis (see the NOTE in sim_19_stan_data).
#

library(data.table)
library(ggplot2)
library(patchwork)
library(parallel)
library(pbapply)
library(splines)
library(here)
library(logger)
library(cmdstanr)
library(qs2)
library(tictoc)

dir.create(here::here("logs"), showWarnings = FALSE, recursive = TRUE)
f_log <-  here::here("logs", "log.txt")
logger::log_appender(appender_file(f_log))
logger::log_info("*** startup - sim-19 ***")

# Command line arguments list the run method and the scenario config (in etc/)
args = commandArgs(trailingOnly=TRUE)

# Load cfg based on cmd line args.
if (length(args)<1) {
  log_info("Setting default run method (does nothing)")
  args[1] = "sim_19_run_none"
  args[2] = "./sim-19/cfg-sim-19-v01.yml"
} else {
  log_info("Run method ", args[1])
  log_info("Scenario config ", args[2])
}

# Models --------

# Reference copy of stan/sim-19-v01.stan (m_1). The file in stan/ is what is 
# compiled.
mod_1 <- "
data {
  // number of ordinal categories (levels of `state`)
  int<lower=2> K;          
  // number of observations (person-days)
  int<lower=0> N;  
  // num unique ids
  int<lower=1> N_id;
  // number of predictor columns in X
  int<lower=1> P;    
  // design matrix: [time spline | dis:time spline | def:time spline]
  matrix[N, P] X;          
  // ordinal outcome, 1-indexed (1 = least severe)
  array[N] int<lower=1, upper=K> y;    
  // subject index for each row
  array[N] int<lower=1, upper=N_id> ix_id;   
  
  // grid for prediction - in order to compute the occupancy probs and from 
  // their the expected time in each state, we need to have the marginal prob 
  // on each day, not just the subset that we observe 
  int<lower=1> N_grid;
  // prediction design matrix (day x trt grid), which nees to be setup the
  // SAME way as X
  matrix[N_grid, P] X_grid;   
  // inner MC reps to integrate over the random-intercept distribution
  // you cannot just set the re to zero or take a single draw, we need to sample
  // from an adequately sized population
  int<lower=1> M;             
                              
}

parameters {
  // spline / interaction coefficients
  vector[P] b;                      
  // K-1 ordered cutpoints (proportional-odds thresholds)
  ordered[K - 1] cuts;            
  
  // non-centered subject-level random intercepts
  vector[N_id] u_raw;         
  // between-subject SD
  real<lower=0> sigma_u;      
}

transformed parameters {
  vector[N_id] u = u_raw * sigma_u;
}

model {
  vector[N] eta;
  
  target += normal_lpdf(b | 0, 2.5);
  // or induced dirichlet per betancourt if this is problemo.
  target += student_t_lpdf(cuts | 3, 0, 5);
  target += normal_lpdf(u_raw | 0, 1);
  target += student_t_lpdf(sigma_u | 3, 0, 5);
  
  eta = X * b + u[ix_id];
  target += ordered_logistic_lpmf(y | eta, cuts);
}

generated quantities {
  vector[N] log_lik;
  array[N] int y_rep;

  {
    vector[N] eta = X * b + u[ix_id];
    for (n in 1:N) {
      log_lik[n] = ordered_logistic_lpmf(y[n] | eta[n], cuts);
      y_rep[n]   = ordered_logistic_rng(eta[n], cuts);
    }
  }
  
  
  
  // p_score[g, k] = population-averaged P(state = k) at grid point g,
  // for this posterior draw.
  matrix[N_grid, K] p_score;

  {
    vector[N_grid] eta_fixed = X_grid * b;

    for (g in 1:N_grid) {
      vector[K] acc = rep_vector(0, K);

      for (m in 1:M) {
        real eta_sim = eta_fixed[g] + normal_rng(0, sigma_u);

        vector[K - 1] cum_p;
        for (k in 1:(K - 1)) {
          cum_p[k] = inv_logit(cuts[k] - eta_sim);
        }

        vector[K] p;
        p[1] = cum_p[1];
        for (k in 2:(K - 1)) {
          p[k] = cum_p[k] - cum_p[k - 1];
        }
        p[K] = 1 - cum_p[K - 1];

        acc += p;
      }

      p_score[g] = to_row_vector(acc / M);
    }
  }
  
}
"

# Sys.setenv(SIM19_SOURCE_ONLY = T)
# don't compile the models when just sourcing the functions (e.g. in a
# report) with SIM19_SOURCE_ONLY=true
if(Sys.getenv("SIM19_SOURCE_ONLY") != "true"){
  # m_1 <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(mod_1))
  m_1 <- cmdstanr::cmdstan_model(here::here("stan", "sim-19-v01.stan"))
  
  # models are selected with `mod` in the config. To add an alternative model
  # register it here, add a <mod>_par block to the config and (if the data or
  # fit differ) pass the matching fn_data / fn_stanfit to sim_19_run_trial.
  l_mod <- list()
  l_mod[["m_1"]] <- m_1
} else {
  l_mod <- list()
}

# Trial ---------
sim_19_run_trial <- function(
    l_spec,
    # initial allocation. named logical, which regimens can be allocated
    trt_active = l_spec$trt_active,
    # function that runs the analysis and evaluates the decision rules
    fn_decision = sim_19_decision,
    # data processing function - put the row level data into a list format 
    # suitable for the stan model
    fn_data = sim_19_stan_data,
    # fit the model and transform the posterior into state probabilities
    fn_stanfit = sim_19_stan_fit
){
  
  log_info("sim_19_run_trial: starting trial ", l_spec$ix_sim)
  
  # Enrolment times for an arbitrarily large set of patients, drawn afresh for
  # every trial. Simpler to produce them all in one hit rather than try to do 
  # them incrementally with a non-hom pp.
  l_spec$t_0 <- sim_19_enrol_time(
    sum(l_spec$n_batch), 
    lambda_max = l_spec$pt_per_day, 
    ramp_up_period = l_spec$ramp_up_days)
  
  n_anlys <- length(l_spec$n_batch)
  
  # minimally just need data, state probs, expected dur and decisions
  # summaries are preallocated for every analysis and filled in as we go
  # so that analyses we do not get to are left as NA
  l_smry <- sim_19_smry_init(l_spec)
  
  # store all simulated trial pt data
  d_all_dgp <- data.table()
  d_all_obs <- data.table()
  # full posterior (example trials only)
  d_post <- data.table()
  
  spline_spec <- NULL
  # patients enrolled to date
  n_enrol <- 0L
  # index of the last analysis run
  stop_at <- 0L
  
  i <- 1
  for (i in seq_len(n_anlys)) {
    
    log_info("Trial ", l_spec$ix_sim, " cohort ", i)
    
    # patient index range for this cohort
    l_spec$is <- n_enrol + 1L
    l_spec$ie <- n_enrol + l_spec$n_batch[i]
    n_enrol   <- l_spec$ie
    
    # We are assuming that the analysis takes place on pt having reached endpoint
    l_dat <- sim_19_cohort(l_spec, trt_active = trt_active)
    log_info("Trial ", l_spec$ix_sim, " cohort ", i, " generated")
    
    # combine the existing and new data
    d_all_dgp <- rbind(d_all_dgp, l_dat$d_cohort)
    d_all_obs <- rbind(d_all_obs, l_dat$d_obs)
    
    # analysis after cohort i. 
    l_dec <- fn_decision(
      d_all_obs, trt_active, i, l_spec, fn_data, fn_stanfit
    )
    
    if(is.null(spline_spec)){
      spline_spec <- l_dec$spline_spec
    }
    
    if(isTRUE(l_spec$return_posterior)){
      d_post <- rbind(d_post, cbind(ic = i, l_dec$d_pred_l))
    }
    
    sim_19_smry_update(l_smry, l_dec$l_new)
    
    # have we stopped, and if not which regimens receive allocation to the next
    # cohort
    l_st <- sim_19_alloc(l_smry$d_3, i, trt_active, l_spec)
    trt_active <- l_st$trt_active
    stop_at <- i
    
    log_info(
      "Trial ", l_spec$ix_sim, " allocation after cohort ", i, 
      " alloc: ", paste0(trt_active, collapse = ", "))
    
    if(l_st$stop_enrol){
      break
    }
  }
  
  log_info("sim_19_run_trial: finished trial ", l_spec$ix_sim)
  
  list(
    d_all_dgp = d_all_dgp,
    d_all_obs = d_all_obs,
    d_post_smry_1 = l_smry$d_1,
    d_post_smry_2 = l_smry$d_2,
    d_post_smry_3 = l_smry$d_3,
    # full posterior 
    d_post = d_post,
    # did we stop (for any reason) prior to the final interim?
    stop_at = stop_at,
    # final allocation
    trt_active = trt_active,
    spline_spec = spline_spec,
    t_0 = l_spec$t_0
  )
}


# Decisions --------

# Decisions are made on the posterior of the difference between each of the 
# dis and def regimens and soc in the probability of being in the minimal 
# symptom state (delta_dis = dis - soc, delta_def = def - soc)
# 
#   ni:  P(delta > -dec_delta_ni) > dec_thresh_ni  
#   fut: P(delta < -dec_delta_ni) > dec_thresh_fut
#
# Decisions are not locked as such. An arm is resolved once a rule has been 
# met at any analysis to date (sim_19_alloc) and then receives no further 
# enrolment. If both are resolved the trial stops.

# which patients inform the analysis. At the final analysis everyone does,
# at an interim we include participants that have had an exacerbation and for
# whom we have completed the subsequent followup_dec days
sim_19_analysis_pop <- function(d_all_obs, l_spec, final){
  
  if(final){
    log_info("Trial ", l_spec$ix_sim, " final analysis, using all pt")
    # being careful of artifacts as data.table passes by reference.
    return(copy(d_all_obs))
  }
  
  # t_0 is the entry time (note that this is repeated for each id)
  t_now <- d_all_obs[, max(t_0)]
  incl_ids <- d_all_obs[t_0 + l_spec$followup_dec < t_now, unique(id)]
  copy(d_all_obs[id %in% incl_ids])
}

## main decision func -----
sim_19_decision <- function(
    d_all_obs, 
    trt_active, 
    i_anlys,
    l_spec,
    fn_data = sim_19_stan_data,
    fn_stanfit = sim_19_stan_fit
){
  
  final <- i_anlys == length(l_spec$n_batch)
  dd <- sim_19_analysis_pop(d_all_obs, l_spec, final)
  
  # fit model and extract the posterior probability of each state by day 
  # and regimen
  l_fit <- fn_stanfit(dd, fn_data, l_spec, i_anlys)
  
  # posterior summaries and decision rules
  l_new <- sim_19_post_smry(l_fit$d_pred_l, i_anlys, l_spec)
  
  list(
    l_new = l_new,
    # only keep the full posterior for the example trials
    d_pred_l = if(isTRUE(l_spec$return_posterior)) l_fit$d_pred_l else NULL,
    spline_spec = l_fit$spline_spec
  )
}

# have we resolved the questions and which regimens are still being allocated 
# to. d_3 is the decision table, i_anlys the analysis just completed.
sim_19_alloc <- function(d_3, i_anlys, trt_active, l_spec){
  
  # evaluate status - have we stopped?
  d_stop <- d_3[
    ic <= i_anlys,
    .(resolved = as.integer(sum(dec) > 0)), keyby = .(par)]
  
  stop_enrol <- all(d_stop$resolved)
  
  if(stop_enrol){
    log_info("Stop trial as all questions addressed ", l_spec$ix_sim)
  } else if(any(d_stop$resolved)){
    
    if(d_stop[par == "delta_def", resolved]) {
      trt_active["def"] <- FALSE
      log_info(
        "Trial ", l_spec$ix_sim, 
        " def stopped no further enrolment into this arm, analy id ", i_anlys)
    }
    
    if(d_stop[par == "delta_dis", resolved]) {
      trt_active["dis"] <- FALSE
      log_info(
        "Trial ", l_spec$ix_sim, 
        " dis stopped no further enrolment into this arm, analy id ", i_anlys)
    }
  }
  
  list(stop_enrol = stop_enrol, trt_active = trt_active)
}


# Posterior summaries ------

# Summary tables are preallocated with one row per analysis so that analyses 
# not reached stay NA
#  d_1: estimated state occupancy by analysis, state, regimen and day
#  d_2: summary of state probabilities and differences to soc by state
#  d_3: decision probabilities and decisions by analysis, rule and arm
sim_19_smry_init <- function(l_spec){
  
  n_anlys <- length(l_spec$n_batch)
  
  # summary sop - grouped scores into meaningful categories
  d_1 <- CJ(
    ic = 1:n_anlys,
    # catergorisation of scores...
    state = l_spec$state_lab,
    trt = l_spec$trt_lab,
    day = 0:max(l_spec$obs_days)
  )
  d_1[, `:=`(mu = NA_real_, lo = NA_real_, hi = NA_real_)]
  
  # summary time in state, difference in time in state
  d_2 <- CJ(
    ic = 1:n_anlys,
    state = l_spec$state_lab,
    par = c(l_spec$trt_lab, l_spec$delta_lab)
  )
  d_2[, `:=`(mu = NA_real_, lo = NA_real_, hi = NA_real_)]
  
  # decisions 
  d_3 <- CJ(
    ic = 1:n_anlys,
    rule = c("ni", "fut"),
    par = l_spec$delta_lab
  )
  d_3[, `:=`(p = NA_real_, dec = NA_integer_)]
  
  list(d_1 = d_1, d_2 = d_2, d_3 = d_3)
}

# fill in the rows for one analysis. NB updates l_smry by reference.
sim_19_smry_update <- function(l_smry, l_new){
  
  l_smry$d_1[
    l_new$d_1, on = .(ic, state, trt, day), 
    `:=`(mu = i.mu, lo = i.lo, hi = i.hi)]
  
  l_smry$d_2[
    l_new$d_2, on = .(ic, par, state), 
    `:=`(mu = i.mu, lo = i.lo, hi = i.hi)]
  
  l_smry$d_3[
    l_new$d_3, on = .(ic, rule, par), 
    `:=`(p = i.p, dec = i.dec)]
  
  invisible(l_smry)
}

# posterior summaries for one analysis and the decision rules
sim_19_post_smry <- function(d_pred_l, i_anlys, l_spec){
  
  d_pred_w <- dcast(d_pred_l, ix_draw + day + state ~ trt, value.var = "prob")
  d_pred_w[, delta_def := def - soc]
  d_pred_w[, delta_dis := dis - soc]
  
  # posterior summary - what are the estimated sops
  d_1 <- d_pred_l[, .(
    ic = i_anlys,
    mu = mean(prob), 
    lo = quantile(prob, probs = 0.025, names = FALSE),
    hi = quantile(prob, probs = 0.975, names = FALSE)),
    keyby = .(state, trt, day)]
  
  # posterior summary - treatment effects. NB mean and quantiles are over 
  # draws x days (as sim19.R), not the expected days (sum over days per draw).
  d_2 <- melt(
    d_pred_w, id.vars = c("state", "ix_draw"), 
    measure.vars = c(l_spec$trt_lab, l_spec$delta_lab),
    variable.name = "par", variable.factor = FALSE)[, .(
      ic = i_anlys,
      mu = mean(value),
      lo = quantile(value, probs = 0.025, names = FALSE),
      hi = quantile(value, probs = 0.975, names = FALSE)
    ), keyby = .(state, par)]
  
  # posterior summary - evaluating decision rules on the differences
  d_3 <- sim_19_dec_smry(d_pred_w, i_anlys, l_spec)
  
  list(d_1 = d_1, d_2 = d_2, d_3 = d_3)
}

# decision rules on the differences in the minimal state
#
# NOTE: carried over exactly from sim19.R. The differences in d_pred_w are 
# per day and the probabilities below are taken over posterior draws x days 
# of the daily difference in Pr(minimal) i.e. a quantity in [-1, 1] that is 
# compared with dec_delta_ni, which is in days. The expected days in minimal 
# (as per sim_19_expected_duration, and the sum in sim_19_ex_2) would sum the
# daily difference over days within each draw first.
sim_19_dec_smry <- function(d_pred_w, i_anlys, l_spec){
  
  d_long <- melt(
    d_pred_w[state == "minimal", .(ix_draw, delta_def, delta_dis)], 
    id.vars = c("ix_draw"), variable.name = "par", variable.factor = FALSE)
  
  d_ni <- d_long[, .(
    ic = i_anlys,
    rule = "ni",
    # probability that difference in number of symptom free days is above 
    # some nominal reduction
    p = mean(value > -l_spec$dec_delta_ni)
  ), keyby = .(par)]
  d_ni[, dec := as.integer(p > l_spec$dec_thresh_ni)]
  
  d_fut <- d_long[, .(
    ic = i_anlys,
    rule = "fut",
    # probability that the difference is worse than the nominal reduction
    p = mean(value < -l_spec$dec_delta_ni)
  ), keyby = .(par)]
  d_fut[, dec := as.integer(p > l_spec$dec_thresh_fut)]
  
  rbind(d_ni, d_fut)
}


# Fit ---------

## main fit func ---------
sim_19_stan_fit <- function(
    dd,
    fn_data = sim_19_stan_data, 
    l_spec,
    i_anlys
){
  
  l_stan <- fn_data(dd, l_spec)
  
  foutname <- paste0(
    format(Sys.time(), format = "%Y%m%d%H%M%S"), 
    "-sim-", l_spec$ix_sim, 
    "-intrm-", i_anlys)
  
  m <- l_mod[[l_spec$mod]]
  
  # laplace just doesn't work for this setup so use hmc :(
  # slow...
  if(l_spec$mcmc_type == "hmc"){
    f_1 <- m$sample(
      l_stan$ld,
      iter_warmup = l_spec$mcmc_warmup, iter_sampling = l_spec$mcmc_iter,
      parallel_chains = l_spec$mcmc_chain, chains = l_spec$mcmc_chain,
      refresh = 100, show_exceptions = F,
      max_treedepth = 11,
      output_dir = l_spec$mc_out_dir,
      output_basename = foutname
    )
  } else if(l_spec$mcmc_type == "pathfinder"){
    f_1 <- m$pathfinder(
      l_stan$ld, num_paths=20,
      single_path_draws=200,
      history_size=50, max_lbfgs_iters=100,
      refresh = 0, draws = 2000,
      output_dir = l_spec$mc_out_dir,
      output_basename = foutname
    )
  } else {
    stop("mcmc_type not available: ", l_spec$mcmc_type, 
         " (sim_19_stan_fit_gam is not wired in)")
  }
  
  # condense pr score to pr state
  d_pred_l <- sim_19_post_state(f_1, l_stan, l_spec)
  
  # draws are in memory now so tidy up the csv files unless we are keeping 
  # this one
  if(!isTRUE(l_spec$return_posterior)){
    unlink(f_1$output_files())
  }
  
  list(
    d_pred_l = d_pred_l,
    # need to save these out for post processing...
    spline_spec = list(
      knots = l_stan$knots,
      bndry_knots = l_stan$bndry_knots
    )
  )
}

# Placeholder, not used. A gam alternative to mcmc, incomplete and doesn't 
# appear to be much quicker than mcmc once you have to do the bootstrapping...
# Kept from sim19.R to revisit, it does not return state probabilities.
sim_19_stan_fit_gam <- function(dd, l_stan, l_spec){
  
  dd[, trt := factor( trt, levels = l_spec$trt_lab )] 
  state_levels <- sort(unique(dd$state))
  dd[, y := match(state, state_levels)]
  
  id_levels <- sort(unique(dd$id))
  dd[, ix_id := match(id, id_levels)]
  N_id <- length(id_levels)
  
  # ignore the repeat measure for now
  f_1 <- mgcv::bam(
    y ~ trt + s(day, by = trt, bs = "cr", k = 4),
    family  = mgcv::ocat(R = l_stan$ld$K),
    data    = dd,
    method  = "fREML",
    discrete = TRUE
  )
  
  day_grid <- seq(min(dd$day), max(dd$day), by = 1)
  d_grid <- CJ(
    day = day_grid, 
    trt = factor(l_spec$trt_lab, levels = l_spec$trt_lab), sorted = FALSE)
  
  B <- 100
  eta_list  <- vector("list", B)
  cuts_list <- vector("list", B)
  converged <- logical(B)
  
  for (b in seq_len(B)) {
    id_boot <- sample(id_levels, size = N_id, replace = TRUE)
    d_boot  <- rbindlist(lapply(id_boot, function(i) dd[ix_id == i]))
    
    f_b <- tryCatch(
      mgcv::bam(y ~ trt + s(day, by = trt, bs = "cr", k = 4),
          family = mgcv::ocat(R = l_stan$ld$K), 
          data = d_boot, method = "fREML", discrete = TRUE),
      error   = function(e) NULL,
      warning = function(w) NULL
    )
    
    if (is.null(f_b)) { converged[b] <- FALSE; next }
    
    converged[b] <- TRUE
    lp_b <- predict(f_b, newdata = d_grid, type = "lpmatrix")
    # length n_grid
    eta_list[[b]]  <- as.vector(lp_b %*% coef(f_b))   
    # length K-1
    cuts_list[[b]] <- f_b$family$getTheta(TRUE)        
  }
  
  list(f_1 = f_1, eta = eta_list, cuts = cuts_list, converged = converged)
}


# State probabilities -------

# posterior draws of the probability of each score on each day/regimen in the
# prediction grid -> probability of each symptom state. Returns one row per
# draw, grid point and state.
sim_19_post_state <- function(f_1, l_stan, l_spec){
  
  p_post <- f_1$draws(variables = c("p_score"), format = "matrix")
  n_draws <- nrow(p_post)
  res <- vector("list", nrow(l_stan$d_grid))
  for (i in seq_len(nrow(l_stan$d_grid))) {
    # columns for grid point i, all K states: variable names are
    # "p_score[i,1]" ... "p_score[i,K]"
    cols <- sprintf("p_score[%d,%d]", i,  l_spec$score)
    p_score <- p_post[, cols, drop = FALSE]
    
    # collect up the probabilties for having scores relevant to each state lab
    cat_p <- sapply(levels(l_spec$score_state_map), function(cat_lab) {
      s_cols <- which(l_spec$score_state_map == cat_lab)
      if (length(s_cols) == 1) p_score[, s_cols] else rowSums(p_score[, s_cols, drop = FALSE])
    })
    
    res[[i]] <- data.table(
      day = l_stan$d_grid$day[i], trt = l_stan$d_grid$trt[i], ix_draw = seq_len(n_draws),
      state = rep(colnames(cat_p), each = n_draws), prob = as.vector(cat_p)
    )
  }
  rbindlist(res)
}


# Stan data -------

sim_19_stan_data <- function(dd, l_spec){
  
  l_mod_par <- l_spec[[paste0(l_spec$mod, "_par")]]
  
  dd[, trt := factor( trt, levels = l_spec$trt_lab )] 
  
  # is it reasonable to assume that all states are represented or is this 
  # going to cause me grief...? probably
  K <- length(l_spec$score)
  dd[, y := match(score, l_spec$score)]
  
  # basic - might be more refined with actual analysis
  tb_1 <- ns(dd$day, df = l_mod_par$df_time, Boundary.knots = range(dd$day))
  
  knots <- attr(tb_1, "knots")
  bndry_knots <- attr(tb_1, "Boundary.knots")
  
  dis_ind <- as.numeric(dd$trt == "dis")
  def_ind <- as.numeric(dd$trt == "def")
  
  X_time <- tb_1
  # zero rows for non-dis observations
  X_dis  <- tb_1 * dis_ind   
  # zero rows for non-def observations
  X_def  <- tb_1 * def_ind   
  
  colnames(X_time) <- paste0("time_b", seq_len(l_mod_par$df_time))
  colnames(X_dis)  <- paste0("dis_x_time_b", seq_len(l_mod_par$df_time))
  colnames(X_def)  <- paste0("def_x_time_b", seq_len(l_mod_par$df_time))
  
  X <- cbind(X_time, X_dis, X_def)
  
  # only want to predict for the unique trt and day (not for every person)
  # we deal with the random effect by mcmc approx
  d_grid <- CJ(
    day = seq(0, max(dd$day), by = 1),
    trt = l_spec$trt_lab
  )
  
  # NOTE: carried over from sim19.R. The basis is built on the grid days so its 
  # knots come from the grid, not from the fitting basis (tb_1, knots and 
  # bndry_knots above). They coincide while every patient has all of obs_days.
  tb_2 <- ns(d_grid$day, df = l_mod_par$df_time, Boundary.knots = range(d_grid$day))
  
  # same again but using tb_2 and grid
  dis_ind <- as.numeric(d_grid$trt == "dis")
  def_ind <- as.numeric(d_grid$trt == "def")
  X_time <- tb_2
  X_dis  <- tb_2 * dis_ind   
  X_def  <- tb_2 * def_ind   
  colnames(X_time) <- paste0("time_b", seq_len(l_mod_par$df_time))
  colnames(X_dis)  <- paste0("dis_x_time_b", seq_len(l_mod_par$df_time))
  colnames(X_def)  <- paste0("def_x_time_b", seq_len(l_mod_par$df_time))
  X_grid <- cbind(X_time, X_dis, X_def)
  
  # compound symmetry (random intercept)
  # same correlation between day 1 & day 2 as between day 1 & day 27
  # should be good enough to get a fixed-effect standard errors 
  # about right
  
  # note this deals with non-contiguous ids (e.g. due to enrolment lumpiness)
  id_levels <- sort(unique(dd$id))
  dd[, ix_id := match(id, id_levels)]
  N_id <- length(id_levels)
  
  ld <- list(
    N = nrow(dd),
    N_id = N_id,
    K = K,
    P = ncol(X),
    X = X,
    # for random int
    ix_id = dd$ix_id,
    y = dd$y,
    N_grid = nrow(X_grid),
    X_grid = X_grid,
    M = l_mod_par$mcmc_re_draws
  )
  
  list(
    ld = ld,
    knots = knots,
    bndry_knots = bndry_knots,
    d_grid = d_grid
  )
}


# Cohort (data generation) --------

# Markov ordinal logistic process over the symptom scores from onset of the 
# exacerbation, for a cohort of patients. Returns 
#  d_cohort: every symptom day (including those before randomisation, which 
#            we do not get to observe) with the components of the linear 
#            predictor 
#  d_obs:    what is observed - from randomisation on obs_days
sim_19_cohort <- function(l_spec, trt_active = l_spec$trt_active){
  
  id_cohort <- l_spec$is:l_spec$ie
  N_cohort  <- length(id_cohort)
  n_day     <- l_spec$max_day
  
  # trt assignment
  trt_subj <- sample(l_spec$trt_lab[trt_active], N_cohort, replace = T)
  
  if(length(l_spec$rand_days) == 1){
    pt_rand_day <- rep(l_spec$rand_days, N_cohort)
  } else {
    pt_rand_day <- sample(l_spec$rand_days, size = N_cohort, replace = T)  
  }
  
  # cohort data
  d_cohort <- data.table(
    id  = rep(id_cohort, each = n_day),
    day = rep(l_spec$symptom_days, times = N_cohort),
    trt = rep(trt_subj, each = n_day),
    rand_day = rep(pt_rand_day, each = n_day)
  )
  
  d_cohort[, t_0 := l_spec$t_0[id]]
  
  n_row <- nrow(d_cohort)
  day_vec <- d_cohort$day
  # row index of the first day (onset) for each patient
  ix_first <- seq(1L, by = n_day, length.out = N_cohort)
  
  # work directly on vectors
  score <- integer(n_row)
  # initial states
  score[ix_first] <-
    sample(l_spec$score, N_cohort, replace = T, prob = l_spec$p_init)
  
  # cache coefficients
  b_prev <- l_spec$b_prev
  b_prev_x_time <- l_spec$b_prev_x_time
  alpha <- l_spec$alpha
  
  # linear predictor and its components (not defined on the first day)
  abx_today <- numeric(n_row)
  na_first <- function(){
    v <- numeric(n_row)
    v[ix_first] <- NA_real_
    v
  }
  eta <- na_first()
  par_prev <- na_first()
  par_time_pre_trt <- na_first()
  par_time_post_trt <- na_first()
  par_trt_dis <- na_first()
  par_trt_def <- na_first()
  par_prev_x_time <- na_first()
  
  i <- 1
  for(i in seq_len(N_cohort)) {
    
    first <- (i - 1L) * n_day + 1L
    last  <- first + n_day - 1L
    rows  <- (first + 1L):last
    
    # abx use and the time/trt components of the lp do not depend on the 
    # state so are worked out for the patient up front
    sch <- sim_19_abx_schedule(
      pt_rand_day[i], trt_subj[i], l_spec, day_seq = day_vec[rows])
    abx_today[rows] <- sch$abx_today
    
    for(k in seq_along(rows)) {
      
      r <- rows[k]
      prev <- score[r - 1L]
      # we deduct 1 from tt so that on day 2 there is only one unit
      # increment of the linear effect 
      tt   <- day_vec[r] - 1
      
      lp <-
        # no immediate shift associated with trt but rather 
        # progressive effect over time
        b_prev[prev] +
        sch$pre[k] +
        # this is the change in trajectory resulting from being put onto soc abx
        sch$post[k] +
        
        # treatment effects are progressive but cannot apply before rand
        sch$dis[k] +
        sch$def[k] +
        
        # permit non-homogeneous progression of trans matrices
        b_prev_x_time[prev] * tt
      
      # cumulative probs P(score <= k) 
      p <- plogis(alpha - lp)
      
      # inverse cdf draw. score is 1 + number of cumulative probs <= u
      u <- runif(1)
      score[r] <- 1L + as.integer(sum(u >= p))
      
      eta[r] <- lp
      par_prev[r] <- b_prev[prev]
      par_time_pre_trt[r] <- sch$pre[k]
      par_time_post_trt[r] <- sch$post[k]
      par_trt_dis[r] <- sch$dis[k]
      par_trt_def[r] <- sch$def[k]
      par_prev_x_time[r] <- b_prev_x_time[prev] * tt
    }
  }
  
  d_cohort[, score := score]
  d_cohort[, abx_today := abx_today]
  d_cohort[, eta := eta]
  d_cohort[, par_prev := par_prev]
  d_cohort[, par_time_pre_trt := par_time_pre_trt]
  d_cohort[, par_time_post_trt := par_time_post_trt]
  d_cohort[, par_trt_dis := par_trt_dis]
  d_cohort[, par_trt_def := par_trt_def]
  d_cohort[, par_prev_x_time := par_prev_x_time]
  
  d_obs <- copy(d_cohort[, .(
    id, day_of_sympt = day, trt, rand_day, t_0, score, abx_today
  )])
  setorder(d_obs, id, day_of_sympt)
  
  # Need to compute previous score and previous day before we subset
  # otherwise we will end up referencing day 7 as the previous day from day 14
  d_obs[, `:=`(
    prev_state = data.table::shift(score, 1L),
    prev_day   = data.table::shift(day_of_sympt, 1L)
  ), by = id]
  
  # now we cut the obs down to be only from the day of rand
  d_obs <- d_obs[day_of_sympt >= rand_day, .SD, keyby = id]
  
  # recast the day_of_sympt in terms of observation days
  d_obs[, day := day_of_sympt - rand_day]
  d_obs <- d_obs[day %in% l_spec$obs_days]
  d_obs[day == 0, prev_state := NA_integer_]
  d_obs[ , prev_day := NULL]
  
  list(
    d_cohort = d_cohort,
    d_obs    = d_obs
  )
}

# Abx use and the time and treatment components of the linear predictor for a 
# patient on each day of symptoms in day_seq (days after onset, excluding the
# first). None of these depend on the state so no state path is needed. Used 
# by the cohort generator and the calibration (true expected durations).
#
# The linear predictor on a day is
#   b_prev[prev] + pre + post + dis + def + b_prev_x_time[prev] * tt
#   pre:  time trend before abx (b_time_pre_trt)
#   post: change in trajectory once on abx (quadratic in days on trt)
#   dis:  deterioration after abx is discontinued (dis arm)
#   def:  deterioration while abx is deferred (def arm)
# offset is pre + post + dis + def
sim_19_abx_schedule <- function(
    rand_day, trt, l_spec, day_seq,
    b_trt_dis = l_spec$b_trt_dis, b_trt_def = l_spec$b_trt_def
) {
  
  n <- length(day_seq)
  abx_today <- numeric(n)
  pre  <- numeric(n)
  post <- numeric(n)
  dis  <- numeric(n)
  def  <- numeric(n)
  
  total_abx_days <- 0
  abx_completed  <- 0
  deferred_days  <- 0
  
  for (j in seq_len(n)) {
    day_of_sympt <- day_seq[j]
    tt <- day_of_sympt - 1
    # how many days are we from rand?
    tt_day_from_rand <- max(day_of_sympt - rand_day, 0)
    
    b_trt_dis_term <- 0
    b_trt_def_term <- 0
    beta_time_post_trt <- 0
    
    if (trt == "soc") {
      abx_today[j] <- as.integer(
        # abx has been started
        tt_day_from_rand > 0 & 
          # abx is course is not yet finished
          !abx_completed)
      
      # post treatment time trend can quadratic
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * tt_day_from_rand +
          l_spec$b_time_post_trt[2] * tt_day_from_rand^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 14)
    }
    
    if (trt == "dis") {
      # only assume pt recvs abx if tt_day_from_rand < 7 
      # abx_completed is used to keep the post trt time trend in place even
      # after the pt finishes trt
      abx_today[j] <- as.integer(
        # we have started abx treatment
        tt_day_from_rand > 0 &
          # total days of rand less than reduced abx course of 7 days
          tt_day_from_rand <= l_spec$strat_dis_day &
          # the single abx course has not been completed yet (no stop/start)
          !abx_completed
      )
      # count of days after discontining 
      # e.g. 9 days after rand with discontinue at 7 days = 2 days since discontinued
      days_after_discon <- max(tt_day_from_rand - l_spec$strat_dis_day, 0)
      # once pt stops assume deterioration in their sym relative to soc
      b_trt_dis_term <- b_trt_dis * days_after_discon
      
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * tt_day_from_rand +
          l_spec$b_time_post_trt[2] * tt_day_from_rand^2
      )
      total_abx_days <- sum(abx_today[1:j])
      # for discontinue, we assume abx completed if it runs for 7 days
      abx_completed  <- as.integer(total_abx_days >= 7)
    }
    
    if (trt == "def") {
      # deferred until they have had at least 7 days of symptoms from onset
      # and have passed randomisation
      abx_today[j] <- as.integer(
        # abx trt has been assigned and could be active
        tt_day_from_rand > 0 &
          # symptoms days from onset has passed the threshold days
          tt >= l_spec$strat_def_day &
          # we have not already had a course of abx (no stop/start)
          !abx_completed
      )
      # accumulator - every day we could have received abx as have been rand
      # but held off because there hadn't yet been the required number of days 
      # from onset to trigger the use of abx
      deferred_days <- deferred_days +
        as.integer(tt_day_from_rand > 0 & tt < l_spec$strat_def_day)
      days_on_trt <- as.integer(tt >= l_spec$strat_def_day) *
        max(tt_day_from_rand - deferred_days, 0)
      # we assume some deleterious impact of not starting treatment soon enough
      # and the effect impacts the early stages of recovery
      b_trt_def_term <- b_trt_def * deferred_days
      
      # post treatment time trend can quadratic
      # for deferred it contributes only from when when abx was started
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * days_on_trt +
          l_spec$b_time_post_trt[2] * days_on_trt^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 14)
    }
    
    pre[j]  <- l_spec$b_time_pre_trt * tt
    post[j] <- beta_time_post_trt
    dis[j]  <- b_trt_dis_term
    def[j]  <- b_trt_def_term
  }
  
  list(
    abx_today = abx_today, 
    pre = pre, post = post, dis = dis, def = def,
    offset = pre + post + dis + def
  )
}


# Util --------

# Enrolment times from a non-homogeneous poisson process (thinning) with rate
# rising linearly from zero to lambda_max over ramp_up_period days.
sim_19_enrol_time <- function(
    N, 
    # events per day
    lambda_max = 1.2,
    # ramp up over x days
    ramp_up_period = 60
) {
  
  rho <- function(t) pmin(t / ramp_up_period, 1)
  
  t <- 0
  n <- 0L
  events <- numeric(N)
  while (n < N) {
    # Propose next event from homogeneous PP
    t <- t + rexp(1, rate = lambda_max)
    
    # Accept with probability rho(t) = lambda(t) / lambda_max
    if (runif(1) < rho(t)) {
      n <- n + 1L
      events[n] <- t
    }
  }
  # event times
  events
}


# Config --------

# load the config given as the second command line argument (in etc/) 
sim_19_load_cfg <- function(cfg_file = NULL){
  
  if(is.null(cfg_file)) cfg_file <- here::here("./etc", args[2])
  
  l_spec <- config::get(file = cfg_file)
  stopifnot("Config is null" = !is.null(l_spec))
  l_spec <- sim_19_update_cfg(l_spec)
  l_spec$cfg_file <- cfg_file
  l_spec
}

sim_19_update_cfg <- function(l_spec){
  
  if(unname(Sys.info()[1]) == "Darwin"){
    log_info("On mac, reset cores to 3")
    l_spec$mc_cores <- 3
  }
  
  if(is.null(l_spec$mod)) l_spec$mod <- "m_1"
  
  l_spec$n_batch <- unlist(l_spec$n_batch)
  
  l_spec$trt_lab <- unlist(l_spec$trt_lab)
  l_spec$state_lab <- unlist(l_spec$state_lab)
  
  # proportion in each state
  l_spec$p_init <- unlist(l_spec$p_init)
  # cutpoint intercepts breaking up the latent distribution
  # into areas of probability correspond to the initial distribution
  # of states
  l_spec$alpha <- qlogis(cumsum(l_spec$p_init))[-length(l_spec$p_init)]
  
  # *** Has to be converted to logical otherwise you are just going to be 
  # indexing trt 1
  l_spec$trt_active <- as.logical(unlist(l_spec$trt_active))
  names(l_spec$trt_active) <- l_spec$trt_lab
  
  # note this is the index along rather than the actual scores so we have
  # 1:11 whereas we observe 0:10 but makes no difference as they are just 
  # a category
  l_spec$score <- seq_along(l_spec$p_init)
  
  # mapping between symptom score and state
  l_spec$score_state_map <-   cut(
    l_spec$score,
    breaks  = c(-Inf, 3, 6, 9, Inf),
    labels  = l_spec$state_lab
  )
  
  # complete trajectory of pt days in an exacerbation state (we do not get
  # to observe the full series and randomisation occurs after a few days of the
  # exac has elapsed)
  tmp <- unlist(l_spec$symptom_days)
  l_spec$symptom_days <- tmp[1]:tmp[2]
  l_spec$max_day <- max(l_spec$symptom_days)
  
  # the day (or set of days) at which the randomisation occurs 
  # (some time after the start of the exac)
  tmp <- unlist(l_spec$rand_days)
  l_spec$rand_days <- tmp[1]:tmp[2]
  
  # the days we actually get information on the symptoms
  l_spec$obs_days <- unlist(l_spec$obs_days)
  
  # model parameters under the markov data generation process
  l_spec$b_prev <- unlist(l_spec$b_prev)
  
  # consider time effect of form ax^2 + bx + c
  l_spec$b_time_pre_trt <- unlist(l_spec$b_time_pre_trt)
  l_spec$b_time_post_trt <- unlist(l_spec$b_time_post_trt)
  
  # not applicable until on trt is randomised
  l_spec$b_trt_dis <- unlist(l_spec$b_trt_dis)
  l_spec$b_trt_def <- unlist(l_spec$b_trt_def)
  
  l_spec$b_prev_x_time <- unlist(l_spec$b_prev_x_time)
  
  # example trials that keep their posterior
  if(l_spec$n_ex > 0){
    l_spec$n_ex <- pmin(l_spec$n_ex, l_spec$n_sim)
    l_spec$ex_trial_ix <- sort(sample(1:l_spec$n_sim, size = l_spec$n_ex, replace = F))
    l_spec$ex_trial_ix[1] <- 1
  }
  
  # the differences to soc that the decisions are made on
  l_spec$delta_lab <- c("delta_dis", "delta_def")
  
  l_spec$mc_out_dir <- here::here("tmp") 
  
  l_spec
}

# Default config, a copy of etc/cfg-sim-19-v01.yml that can be used without the
# yml (e.g. in the examples). The yml is the source of truth.
sim_19_default_cfg <- function(n_sim = 10){
  
  l_spec <- list(
    
    desc = "Defer at NI Boundary (type-I wrt NI)",
    n_sim = n_sim,
    seed = 4231,
    mc_cores = 40,
    mcmc_warmup = 1000,
    mcmc_iter = 1000,
    mcmc_chain = 1,
    # redraws for effect calculation
    mcmc_B = 1000,
    # "hmc" or "pathfinder"
    mcmc_type = "hmc",
    
    mod = "m_1",
    
    # example trials
    n_ex = 4,
    # enrolment
    n_batch = c(400, 100, 100),
    pt_per_day = 1.2,
    ramp_up_days = 60,
    
    # administrative censor
    followup = 720,
    followup_dec = 28,
    symptom_days = c(1, 34),
    rand_days = c(4, 6),
    obs_days = c(0, 3, 6, 9, 12, 15, 18, 21, 24, 27),
    
    strat_dis_day = 7,
    strat_def_day = 7,
    
    state_lab = c("minimal", "mild", "mod", "sev"),
    trt_active = c(1, 1, 1),
    trt_lab = c("soc", "dis", "def"),
    
    p_init = c(
      0.001, 0.001, 0.001, 
      0.05, 0.05, 0.09, 
      0.15, 0.3, 0.35,
      0.004, 0.003
    ),
    
    b_prev = c(
      0.0, 0.0, 0.0, 
      0.1, 0.1, 0.1, 
      0.2, 0.2, 0.2, 
      0.3, 0.3
    ),
    b_time_pre_trt = 0.05,
    b_time_post_trt = c(-0.35, 0.001),
    b_trt_dis = 0.0,
    b_trt_def = 0.0,
    b_prev_x_time = rep(0.0, 11),
    
    dec_delta_ni = 1.0,
    dec_thresh_ni = 0.98,
    dec_thresh_fut = 0.65
  )
  
  # parameters of the m_1 stan model (data function)
  l_spec[["m_1_par"]] <- list(
    df_time = 4,
    # for averaging over random effect for our predictor grid
    # think of as a typical population
    mcmc_re_draws = 200
  )
  
  sim_19_update_cfg(l_spec)
}


# Plots --------

sim_19_data_tbls <- function(d, l_spec){
  
  d_tbl_1 <- copy(d)
  d_tbl_1[, score := factor(score, levels = l_spec$score)]
  d_tbl_1[, trt := factor(trt, levels = l_spec$trt_lab)]
  
  # note: in order to map states to usual indicies into matrices etc, I assume
  # that that the state is reported as 1:11 so that I take it to be that
  
  # 1-3 minimal
  # 4-6 mild
  # 7-9 mod
  # 10-11 sev
  d_tbl_1[, state := l_spec$score_state_map[score]]
  d_tbl_1[, state := factor(state, levels = l_spec$state_lab)]
  
  d_tbl_2 <- d_tbl_1[, .(.N), keyby = .(state, trt, day)]
  d_grid <- CJ(
    trt = factor(l_spec$trt_lab, levels = l_spec$trt_lab),
    state = unique(l_spec$state_lab),
    day = sort(unique(d_tbl_1$day))
  )
  d_tbl_2 <- base::merge(
    d_grid, d_tbl_2,
    by = c("state", "trt", "day"),
    all.x = T
  )
  d_tbl_2[is.na(N), N := 0]
  d_tbl_2 <- base::merge(
    d_tbl_2, 
    d_tbl_1[, .(N_unit = length(unique(id))), keyby = .(trt)],
    by = "trt", all.x = T
  )
  d_tbl_2[, prop := N/N_unit]
  d_tbl_2[, state := factor(state, levels = l_spec$state_lab)]
  
  list(
    d_tbl_1 = d_tbl_1,
    d_tbl_2 = d_tbl_2
  )
}

sim_19_plot_sample <- function(d, l_spec, include_rand_line = F){
  
  l_fig <- sim_19_data_tbls(d, l_spec)
  
  brks <- sort(unique(l_fig$d_tbl_1$day))
  brks <- brks[seq(1, length(brks), by = 2)]
  p_1 <- ggplot(
    l_fig$d_tbl_2, aes(x = day, y = prop, group = trt, lty = trt)) +
    geom_line(lwd = 0.4) +
    scale_linetype_discrete("") +
    scale_x_continuous("", breaks = brks) +
    scale_y_continuous("Proportion", limits = c(0, 1), breaks = seq(0, 1, by = 0.1)) +
    facet_wrap(~state, ncol = 1, labeller = label_both) +
    theme(
      legend.position = "bottom"
    )
  
  if(include_rand_line){
    p_1 <- p_1 + 
      geom_vline(xintercept = min(l_spec$rand_days), col = 2, lwd = 0.3) +
      geom_vline(xintercept = max(l_spec$rand_days), col = 2, lwd = 0.3) 
  }
  
  p_2 <- ggplot(
    l_fig$d_tbl_1, aes(fill = state, x = day)) +
    geom_bar(position = "fill") +
    scale_fill_discrete("") +
    scale_x_continuous("", breaks = brks) +
    scale_y_continuous("", breaks = seq(0, 1, by = 0.1)) +
    facet_wrap(~trt, ncol = 1) +
    theme(
      legend.position = "bottom"
    )
  
  print(p_1  + p_2)
}


# Example --------

# config for the examples that call the cohort function directly. Overrides
# the enrolment to be a single cohort of n_pt.
sim_19_ex_spec <- function(n_pt){
  
  l_spec <- sim_19_load_cfg()
  l_spec$n_batch <- n_pt
  l_spec$t_0 <- seq_along(1:sum(l_spec$n_batch)) 
  l_spec$is <- 1
  l_spec$ie <- sum(l_spec$n_batch)
  message("N: ", paste0(cumsum(l_spec$n_batch), collapse = ", "))
  l_spec
}

## sample of pt data ----
sim_19_ex_1 <- function(){
  
  l_spec <- sim_19_ex_spec(4000)
  
  # PLOT
  l_dat <- sim_19_cohort(l_spec)
  # here the day is the day of symptoms from onset (some of which we do not see)
  sim_19_plot_sample(l_dat$d_cohort, l_spec,  include_rand_line = T)
  sim_19_plot_sample(l_dat$d_obs, l_spec,   include_rand_line = F)
  
}

## fit the model to a sample ----
sim_19_ex_2 <- function(){
  
  l_spec <- sim_19_ex_spec(500)
  l_spec$ix_sim <- 1
  l_spec$return_posterior <- TRUE
  
  # MODEL 
  # standard model setup, nothing fancy
  # use the following to test out reduce sum (alternative stan file registered 
  # in l_mod with stan_threads = TRUE and l_stan$ld$grainsize <- 1)
  # m_1 <- cmdstanr::cmdstan_model("stan/sim-19-v04.stan", cpp_options = list(stan_threads = TRUE))
  m <- l_mod[[l_spec$mod]]
  
  l_dat <- sim_19_cohort(l_spec)
  dd <- copy(l_dat$d_obs)
  l_stan <- sim_19_stan_data(dd, l_spec)
  
  f_1 <- m$sample(
    l_stan$ld,
    iter_warmup = l_spec$mcmc_warmup, iter_sampling = l_spec$mcmc_iter,
    parallel_chains = l_spec$mcmc_chain, chains = l_spec$mcmc_chain,
    refresh = 100, show_exceptions = F,
    max_treedepth = 11
  )
  f_1$summary(variables = c("b", "cuts", "sigma_u"))
  
  # laplace - cannot recover sigma to the point where we can get an adequate 
  # representation of p_state :(
  # f_2_optim <- m$optimize(data = l_stan$ld, jacobian = T)
  # f_2 <- m$laplace(data = l_stan$ld, mode = f_2_optim, draws = 2000, refresh = 0)
  # f_2$summary(variables = c("b", "cuts", "sigma_u"))
  
  d_pred_l <- sim_19_post_state(f_1, l_stan, l_spec)
  
  # summary of modelled probability of being in each state
  d_pred_smry_1 <- d_pred_l[, .(
    mu  = mean(prob),
    q_025 = quantile(prob, 0.025),
    q_975 = quantile(prob, 0.975)
  ), by = .(day, trt, state)]
  d_pred_smry_1[, state := factor(state, levels = c(l_spec$state_lab))]
  
  l_dat_smry <- sim_19_data_tbls(l_dat$d_obs, l_spec)
  
  brks <- sort(unique(l_dat_smry$d_tbl_1$day))
  brks <- brks[seq(1, length(brks), by = 2)]
  p_1 <- ggplot(d_pred_smry_1, aes(day, mu, colour = trt, fill = trt)) +
    geom_ribbon(
      aes(ymin = q_025, ymax = q_975),
      alpha = 0.15, colour = NA) +
    geom_line(aes(lty =  trt)) +
    geom_point(
      data = l_dat_smry$d_tbl_2,
      aes(x = day, y = prop, group = trt, col = trt),
      inherit.aes = F
    ) +
    scale_x_continuous("Day", breaks = brks) +
    scale_y_continuous("Pr(state)", breaks = seq(0, 1, by = 0.1)) +
    facet_wrap(~ state) 
  print(p_1)
  
  # comparison across groups
  d_pred_w <- dcast(d_pred_l, ix_draw + day + state ~ trt, value.var = "prob")
  d_pred_w[, state := factor(state, levels = l_spec$state_lab)]
  d_pred_w[, delta_dis := dis - soc ]
  d_pred_w[, delta_def := def - soc]
  # expected days in each state: sum of the daily differences within each draw
  d_pred_smry_2 <- d_pred_w[, .(
    delta_dis = sum(delta_dis),
    delta_def = sum(delta_def)
  ), keyby = .(ix_draw, state)]
  d_pred_smry_2[, .(
    mu_delta_dis = mean(delta_dis),
    mu_delta_def = mean(delta_def)
  ), keyby = state]
  
}

## one trial from start to finish ----
sim_19_ex_3 <- function(){
  
  l_spec <- sim_19_load_cfg()
  l_spec$ix_sim <- 1
  l_spec$return_posterior <- TRUE
  
  l_res <- sim_19_run_trial(l_spec)
  
  # decisions at each analysis
  print(l_res$d_post_smry_3)
  # analysis at which the trial stopped and final allocation
  print(l_res$stop_at)
  print(l_res$trt_active)
  l_res
}


# True expected durations and calibration -------

# Day-by-day transition-matrix starting from p_init at the onset of symptoms
sim_19_propagate <- function(
    rand_day, trt, l_spec, 
    b_trt_dis, b_trt_def,
    max_day_of_sympt
) {
  
  K <- length(l_spec$p_init)
  day_seq <- 2:max_day_of_sympt
  offsets <- sim_19_abx_schedule(
    rand_day, trt, l_spec, day_seq,
    b_trt_dis, b_trt_def
  )$offset
  
  p <- matrix(0, nrow = max_day_of_sympt, ncol = K)
  p[1, ] <- l_spec$p_init
  
  alpha <- l_spec$alpha
  b_prev <- l_spec$b_prev
  b_prev_x_time <- l_spec$b_prev_x_time
  
  for (j in seq_along(day_seq)) {
    day_of_sympt <- day_seq[j]
    tt <- day_of_sympt - 1
    # length-K, one lp per prev state
    lp <- b_prev + b_prev_x_time * tt + offsets[j]   
    # probs: K x (K-1)
    cum_p <- sapply(seq_len(K - 1), function(k) plogis(alpha[k] - lp))  
    trans <- matrix(0, K, K)
    trans[, 1] <- cum_p[, 1]
    for (k in 2:(K - 1)) {
      trans[, k] <- cum_p[, k] - cum_p[, k - 1]
    }
    trans[, K] <- 1 - cum_p[, K - 1]
    p[day_of_sympt, ] <- as.vector(p[day_of_sympt - 1, ] %*% trans)
  }
  # max_day_of_sympt x K: row r = P(state) at day_of_sympt = r
  p   
}

# Expected days per category, avg over the rand_day scenarios 
# Averages equally over rand_days (matches sample(l_spec$rand_days,...)
# being an unweighted draw). Sums over the FULL daily grid (day 0-27),
# not just the sparsely observed obs_days - true expected duration is a
# property of the underlying daily process, matching the
# fitted-model comparison sums over every day 0-27, not the 10 observed
# days per patient.
sim_19_expected_duration <- function(
    trt, l_spec, 
    b_trt_dis, b_trt_def
) {
  # days post symptoms on which rand can occur
  rand_days <- l_spec$rand_days
  max_day_of_sympt <- max(l_spec$symptom_days)
  # rd <- 4
  durs <- sapply(rand_days, function(rd) {
    # compute transition matrix assume current randomisation day
    p <- sim_19_propagate(rd, trt, l_spec, b_trt_dis, b_trt_def, max_day_of_sympt)
    # 28 x K, day 0..27
    obs_window <- p[rd:(rd + 27), , drop = FALSE]   
    cat_p <- sapply(l_spec$state_lab, function(lab) {
      cols <- which(l_spec$score_state_map == lab)
      rowSums(obs_window[, cols, drop = FALSE])
    })
    # length-4: expected days in each category, this rand_day
    colSums(cat_p)
  })
  # average across rand_day scenarios -> length-4 named vector
  rowMeans(durs)   
}

# Calibrate the treatment effects for a scenario config. 
#
# For type one evaluation we want a treatment effect that would induce a 
# diff in expected sojourn times in the target state equal to the NI margin. 
# If any other simulation parameter changes, the treatment effect on the 
# log odds scale will need to be revised in order to continue to induce the 
# same NI margin in terms of diff in times.
#
# b_trt_dis only ever appears in the dis arm offset, and b_trt_def only in the
# def arm offset. That is, the two calibrations are decoupled and can be
# solved as two independent root-finds.
#
# l_spec:       the config (default is the file given as the second command 
#               line argument in the etc folder)
# target_delta: target difference in expected time in the target state 
#               (treatment minus soc). Default is the NI margin, 
#               -dec_delta_ni.
# target_state: state the difference is measured in
# interval:     root range for the coefficients. Needs to span zero, the 
#               solution for def at the NI margin is negative.
#
# e.g. Rscript sim-19.R sim_19_calibrate_trt cfg-sim-19-v01.yml
sim_19_calibrate_trt <- function(
    l_spec = NULL, 
    target_delta = NULL,
    # differences in expected time in minimal state
    target_state = "minimal",
    # root range
    interval = c(-1, 1)
) {
  
  if(is.null(l_spec)) l_spec <- sim_19_load_cfg()
  if(is.null(target_delta)) target_delta <- -l_spec$dec_delta_ni
  
  # never apply to soc
  dur_soc <- sim_19_expected_duration("soc", l_spec, 0, 0)   
  
  f_dis <- function(b_trt) {
    dur <- sim_19_expected_duration("dis", l_spec, b_trt_dis = b_trt, b_trt_def = 0)
    dur[target_state] - dur_soc[target_state] - target_delta
  }
  f_def <- function(b_trt) {
    dur <- sim_19_expected_duration("def", l_spec, b_trt_dis = 0, b_trt_def = b_trt)
    dur[target_state] - dur_soc[target_state] - target_delta
  }
  
  b_trt_dis_star <- uniroot(f_dis, interval = interval)$root
  b_trt_def_star <- uniroot(f_def, interval = interval)$root
  
  l_cal <- list(
    b_trt_dis = b_trt_dis_star,
    b_trt_def = b_trt_def_star,
    dur_soc   = dur_soc,
    dur_dis   = sim_19_expected_duration("dis", l_spec, b_trt_dis_star, 0),
    dur_def   = sim_19_expected_duration("def", l_spec, 0, b_trt_def_star)
  )
  
  # lines to paste into the yml
  cat("\nTarget difference in expected days in ", target_state, ": ", target_delta, "\n", sep = "")
  cat("\nFor the yml:\n")
  cat("  b_trt_dis: ", sprintf("%.4f", b_trt_dis_star), "\n", sep = "")
  cat("  b_trt_def: ", sprintf("%.4f", b_trt_def_star), "\n", sep = "")
  cat("\n")
  print(rbind(soc = l_cal$dur_soc, dis = l_cal$dur_dis, def = l_cal$dur_def))
  
  invisible(l_cal)
}


# Simulation results --------

# combine the trial results (r, one element per simulated trial) into one 
# table per type of output with the trial identified by sim
sim_19_collect <- function(r, l_spec){
  
  f <- function(nm){
    rbindlist(lapply(seq_along(r), function(i){ 
      r[[i]][[nm]]
    }), idcol = "sim")
  }
  
  list(
    l_spec = l_spec,
    # data from each simulated trial
    d_all_dgp = f("d_all_dgp"),
    d_all_obs = f("d_all_obs"),
    d_post_smry_1 = f("d_post_smry_1"),
    d_post_smry_2 = f("d_post_smry_2"),
    d_post_smry_3 = f("d_post_smry_3"),
    d_post = f("d_post"),
    # the stan program used
    model = readLines(l_mod[[l_spec$mod]]$stan_file())
  )
}


# Run loop -------
# Entry point for running trial simulation in parallel.
sim_19_run <- function(){
  
  log_info(paste0(match.call()[[1]]))
  
  tictoc::tic()
  
  l_spec <- sim_19_load_cfg()
  
  message("\n\n")
  message("====================")
  message("Config        ", l_spec$cfg_file)
  message("Desc          ", l_spec$desc)
  message("Sims          ", l_spec$n_sim)
  message("MCMC type     ", l_spec$mcmc_type)
  message("Model         ", l_spec$mod)
  message("Batches       ", paste0(l_spec$n_batch, collapse = ", "))
  message("b_trt_dis     ", paste0(l_spec$b_trt_dis, collapse = ", "))
  message("b_trt_def     ", paste0(l_spec$b_trt_def, collapse = ", "))
  message("dec_delta_ni  ", l_spec$dec_delta_ni)
  message("====================")
  message("\n\n")
  
  dir.create(l_spec$mc_out_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(here::here("data", "sim-19"), showWarnings = FALSE, recursive = TRUE)
  
  log_info("Starting simulation")
  
  if(!is.null(l_spec$seed)){
    RNGkind("L'Ecuyer-CMRG"); set.seed(l_spec$seed)
  }
  
  ## LOOP -------
  
  e = NULL; ix <- 1
  r <- pbapply::pblapply(
    X=1:l_spec$n_sim, cl = l_spec$mc_cores, FUN=function(ix) {
      
      log_info("Simulation ", ix);
      
      l_spec$ix_sim <- ix
      
      if(ix %in% l_spec$ex_trial_ix){ l_spec$return_posterior = T  
      } else { l_spec$return_posterior = F }
      
      ll <- tryCatch({
        sim_19_run_trial(
          l_spec
          # also takes
          # 1. function that runs analyses and evaluates the decision rules
          # 2. data generation and 
          # 3. model fitting
          # but just use defaults.
        )
      },
      error=function(e) {
        log_info("ERROR in MCLAPPLY LOOP (see terminal output):")
        message(" ERROR in MCLAPPLY LOOP " , e); message(traceback())
        stop(paste0("Stopping with error ", e))
      })
      
      ll
    })
  
  log_info("Length of result set ", length(r))
  log_info("Sleep for 2 secs before processing")
  Sys.sleep(2)
  
  l_spec$toc <- tictoc::toc()
  l <- sim_19_collect(r, l_spec)
  
  scen <- sub("^.*-v([0-9]+)\\.yml$", "\\1", basename(l_spec$cfg_file))
  fname <- paste0("sim-19-", scen, "-", format(Sys.time(), "%Y%m%d-%H%M%S"), ".qs2")
  log_info("sim-19_sim_loop: saving to file ", fname)
  
  qs2::qs_save(l, file = here::here("data", "sim-19", fname))
  
  message("saved ", fname)
  
}

sim_19_run_none <- function(){
  log_info("sim_19_run_none: Nothing doing here bud.")
}

sim_19_main <- function(){
  funcname <- paste0(args[1], "()")
  log_info("Main, invoking ", funcname)
  eval(parse(text=funcname))
}


# set SIM19_SOURCE_ONLY=true to source the functions (e.g. in a report) 
# without kicking off a run
if(!interactive() && Sys.getenv("SIM19_SOURCE_ONLY") != "true"){
  sim_19_main()
}
