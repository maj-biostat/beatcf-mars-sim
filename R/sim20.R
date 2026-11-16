# seem to have the trial functionality running. need to validate it is 
# working correctly especially the decision func
#
# sim20_ex_1 working laplace takes about 15 secs to fit.
# 



library(data.table)
library(ggplot2)
library(patchwork)
library(parallel)
library(pbapply)
library(kableExtra)
library(here)
library(logger)
library(cmdstanr)
library(qs2)
library(splines)
library(config)

f_log <-  here::here("logs", "log.txt")
logger::log_appender(appender_file(f_log))
logger::log_info("*** startup - sim20 ***")

# Command line arguments list scenario (true dose response),
# the number of simulations to run, the number of cores
# to use and the simulator to use.
args = commandArgs(trailingOnly=TRUE)

# Load cfg based on cmd line args.
if (length(args)<1) {
  log_info("Setting default run method (does nothing)")
  args[1] = "sim20_run_none"
  args[2] = "./sim20/cfg-sim20-v01.yml"
} else {
  log_info("Run method ", args[1])
  log_info("Scenario config ", args[2])
}

# Models --------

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

# To compile the models use
# Sys.setenv(SIM20_SOURCE_ONLY = F)
# but if you only want to source the script for the summaries then use
# Sys.setenv(SIM20_SOURCE_ONLY = T)
# don't compile the models when just sourcing the functions (e.g. in the 
# report) with SIM20_SOURCE_ONLY=true
if(Sys.getenv("SIM20_SOURCE_ONLY") != "true"){
  # m_1 <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(mod_1))
  # m_2 <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(mod_2))
  
  m_1 <- cmdstanr::cmdstan_model("stan/sim20-v01.stan")
  m_2 <- cmdstanr::cmdstan_model("stan/sim20-v02.stan")
  
  l_mod <- list()
  l_mod[["m_1"]] <- m_1
  l_mod[["m_2"]] <- m_2
} else {
  l_mod <- list()
}

# Trial ---------
sim20_run_trial <- function(
    l_spec,
    # initial domain state (allocation wgts)
    l_trt_status = sim20_trt_init(),
    # function that runs analyses and returns revised domain allocations
    # once decision threshold realised
    fn_decision = sim20_dec,
    # data processing function - put the row level data into a list format 
    # suitable for the stan model
    fn_data = sim20_stan_data,
    # fit the model and transform the posterior into the contrasts we need
    fn_stanfit = sim20_fit
){
  
  log_info("sim20_run_trial: starting trial ", l_spec$ix_sim)
  
  # enrolment time (day)
  # enrolment times, redrawn for each trial in sim20_run_trial. kept here 
  # for the examples that call the batch functions directly
  l_spec$t0 <- sim20_enrol_time(
    sum(l_spec$n_batch), 
    lambda_max = l_spec$pt_per_day, 
    ramp_up_period = l_spec$ramp_up_days)
  
  # accrued data
  d_all_dgp <- data.table()
  d_all_obs <- data.table()
  
  # one row per contrast per analysis
  d_cum_dec <- data.table()
  
  l_res <- vector("list", length(l_spec$n_batch))
  
  # initialise the decision state on contrasts of interest
  l_dec <- sim20_contr_status_init()
  
  # patients enrolled to date
  n_enrol <- 0L
  
  for (i in seq_along(l_spec$n_batch)) {
    
    # patient index range for this batch
    l_spec$batch <- i
    l_spec$is <- n_enrol + 1L
    l_spec$ie <- n_enrol + l_spec$n_batch[i]
    n_enrol   <- l_spec$ie
    
    l_dat <- sim20_batch(l_spec, l_trt_status)
    
    d_all_dgp <- rbind(d_all_dgp, l_dat$d_batch)
    # what we actually observe
    d_all_obs <- rbind(d_all_obs, l_dat$d_obs)
    
    # data.table passes by reference. If you do not copy you will end up with 
    # any column additions that were done to dd.
    l_res[[i]] <- fn_decision(
      dd = copy(d_all_obs), l_trt_status, l_spec, l_dec, fn_data, fn_stanfit
    )
    
    l_trt_status <- l_res[[i]]$l_trt_status_new
    l_dec       <- l_res[[i]]$l_dec_new
    
    d_cum_dec <- rbind(d_cum_dec, l_res[[i]]$d_dec)
    
    # d_dec is now held in d_cum_dec and l_dec_new is carried forward in l_dec,
    # so don't also keep them in the results for this analysis
    l_res[[i]]$d_dec <- NULL
    l_res[[i]]$l_dec_new <- NULL
    
    # if all domains have been resolved then we exit the loop and return 
    # results to this point under the assumption that all domains would be 
    # closed to future enrolment. a domain is resolved once a single arm 
    # remains, either because the winner becomes routine or because we 
    # revert to standard care.
    if (l_spec$stop_when_resolved && sim20_trt_all_closed(l_dec)) {
      log_info("sim20_run_trial: All trt arms closed bar soc ", i)
      break
    }
    
  }
  
  l_res <- l_res[seq_len(i)]
  
  log_info("sim20_run_trial: finished trial ", l_spec$ix_sim)
  
  list(
    # the data generating data is large (every day of every patient from the 
    # onset of symptoms) and is not used for reporting, so only keep it for 
    # the example trials
    d_all_dgp = if(isTRUE(l_spec$return_posterior)) d_all_dgp else NULL,
    # only the columns used for reporting
    d_all_obs = d_all_obs[, .(id, trt, day, score)],
    # one row per contrast per analysis (locked decisions and posterior summary)
    d_cum_dec = d_cum_dec,
    
    # allocation weights entering and after each analysis (and for example 
    # trials the summaries of the estimated state occupancy probabilities)
    l_res = l_res,
    
    n_enrol = n_enrol
  )
}

# Data -------


sim20_batch <- function(
    l_spec,
    l_trt_status = sim20_trt_init()
){
  
  l_mod_par <- l_spec[[paste0(l_spec$mod, "_par")]]
  
  id_batch <- l_spec$is:l_spec$ie
  N_batch  <- length(id_batch)
  
  # trt assignment
  trt_assig <- sample(
    names(l_trt_status$d1), N_batch, replace = TRUE, prob = l_trt_status$d1)
  
  # what day (or days) of symptoms do they get randomised?
  if(length(l_spec$rand_days) == 1){
    pt_rand_day <- rep(l_spec$rand_days, N_batch)
  } else {
    pt_rand_day <- sample(l_spec$rand_days, size = N_batch, replace = T)  
  }
  
  # cohort data
  d_btch <- data.table(
    # max symptom days is the entire illness duration
    id  = rep(id_batch, each = l_spec$max_symptom_days),
    day = rep(l_spec$symptom_days, times = N_batch),
    trt = rep(trt_assig, each = l_spec$max_symptom_days),
    rand_day = rep(pt_rand_day, each = l_spec$max_symptom_days)
  )
  
  
  d_btch[, t0 := if(is.null(l_spec$t0)) NA_real_ else l_spec$t0[id]]
  
  n_row <- nrow(d_btch)
  day_vec <- d_btch$day
  # row index of the first day (onset) for each patient
  ix_first <- seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)
  
  # symptom score over entire duration of exacerbation (we don't see all of these)
  score <- integer(n_row)
  # initial states
  score[ix_first] <-
    sample(l_spec$symptom_score, N_batch, replace = T, prob = l_mod_par$p_init)
  
  # cache coefficients
  b_prev <- l_mod_par$b_prev
  b_prev_x_time <- l_mod_par$b_prev_x_time
  alpha <- l_mod_par$alpha
  
  # linear predictor and its components (not defined on the first day)
  abx_today <- numeric(n_row)
  na_first <- function(){
    v <- numeric(n_row)
    v[ix_first] <- NA_real_
    v
  }
  eta <- na_first()
  
  i <- 1
  for(i in seq_len(N_batch)) {
    
    
    first <- (i - 1L) * l_spec$max_symptom_days + 1L
    last  <- first + l_spec$max_symptom_days - 1L
    # add 1 because we need the previous one available for b_prev 
    # markov condition
    rows  <- (first + 1L):last
    
    # abx use and the time/trt components of the lp do not depend on the 
    # state so are worked out for the patient up front
    # rand_day = pt_rand_day[i]
    # trt = trt_assig[i]
    # day_seq = day_vec[rows]
    sch <- sim20_batch_abx(
      rand_day = pt_rand_day[i], 
      trt = trt_assig[i], 
      l_spec, 
      # day of symptom (from 1 at onset) 
      day_seq = day_vec[rows])
    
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
        
        sch$g_time[k] +
        sch$g_abx[k] +
        
        sch$g_def[k] +
        sch$g_dis[k] 
      
      # cumulative probs P(score <= k) 
      p <- plogis(alpha - lp)
      
      # inverse cdf draw. score is 1 + number of cumulative probs <= u
      u <- runif(1)
      score[r] <- 1L + as.integer(sum(u >= p))
      
      eta[r] <- lp
      
    }
  }
  
  d_btch[, batch := l_spec$batch]
  d_btch[, score := score]
  d_btch[, abx_today := abx_today]
  
  d_btch[, eta := eta]
  
  # View(d_btch)
  
  d_obs <- copy(d_btch[, .(
    id, day_of_sympt = day, trt, rand_day, t0, score, abx_today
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
  
  if(l_spec$pr_mis > 0.0){
    ix_mis <- sample(
      1:nrow(d_obs), size = round(nrow(d_obs)*l_spec$pr_mis), replace = F)
    d_obs <- d_obs[!(seq_len(.N) %in% ix_mis)]
  }
  
  list(
    d_batch = d_btch,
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
sim20_batch_abx <- function(
    rand_day, trt, l_spec, day_seq,
    # these simply allow us to override l_spec mainly in order to provide
    # functionality to target desired treatment effects for simulation cfg
    b_trt_def = NULL, b_trt_dis = NULL
) {
  
  l_mod_par <- l_spec[[paste0(l_spec$mod, "_par")]]
  
  
  if(is.null(b_trt_def)){
    b_trt_def <- l_mod_par$b_trt_def
  }
  if(is.null(b_trt_dis)){
    b_trt_dis <- l_mod_par$b_trt_dis
  }
  
  n <- length(day_seq)
  abx_today <- numeric(n)
  g_time  <- numeric(n)
  g_abx <- numeric(n)
  # strategy effects (fixed at zero if trt not def)
  g_def  <- numeric(n)
  # strategy effects (fixed at zero if trt not dis)
  g_dis  <- numeric(n)
  
  total_abx_days <- 0
  abx_completed  <- 0
  deferred_days  <- 0
  
  
  j <- 1
  # for each day from start of exacerbation (actually day 2) because we need
  # day 1 for effect of previous state
  for (j in seq_len(n)) {
    
    # days of illness from onset (not from rand)
    day_of_sympt <- day_seq[j]
    # time progression of symptom days
    tt <- day_of_sympt - 1
    # how many days are we from actual rand (zero if not reached rand yet)
    tt_day_from_rand <- max(day_of_sympt - rand_day, 0)
    
    beta_abx <- 0
    beta_def <- 0
    beta_dis <- 0
    
    # global time trend progression (increasing symptoms then recovery)
    beta_time <-  (
      l_mod_par$b_time[1] * tt + l_mod_par$b_time[2] * tt^2
    )
    
    # soc get abx as usual from the day they are randomised
    if (trt == "soc") {
      # after a few days of symptoms pt will enter will get put on abx and stay
      # on abx until the course is completed.
      abx_today[j] <- as.integer(
        # abx has been started
        tt_day_from_rand > 0 & 
          # abx is course is not yet finished
          !abx_completed)
      
      # progressive effect of antibiotic
      beta_abx <- any(abx_today == 1) * l_mod_par$b_abx *  
        pmin(tt_day_from_rand, l_spec$abx_days_def)
      
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= l_spec$abx_days_soc)
    }
    
    if (trt == "def") {
      # deferred until they have had at least 7 days of symptoms from onset
      # and have passed randomisation
      abx_today[j] <- as.integer(
        # abx trt has been assigned and could be active
        tt_day_from_rand > 0 &
          # symptoms days from onset has passed the threshold days from rand
          tt_day_from_rand >= l_spec$strat_def_day &
          # we have not already had a course of abx (no stop/start)
          !abx_completed
      )
      
      # accumulator - every day we could have received abx as have been rand
      # but held off because there hadn't yet been the required number of days 
      # from onset to trigger the use of abx
      deferred_days <- deferred_days +
        as.integer(tt_day_from_rand > 0 & 
                     tt_day_from_rand < l_spec$strat_def_day &&
                     !abx_completed)
      
      days_on_abx <- as.integer(tt_day_from_rand >= l_spec$strat_def_day && 
                                  abx_today[j]) *
        max(tt_day_from_rand - deferred_days, 0)
      
      beta_abx <- any(abx_today == 1) * l_mod_par$b_abx * 
        pmin(days_on_abx, l_spec$abx_days_def)
      
      # effect of defer might be poorer response due to not starting treatment 
      # earlier. this will ramp up to some value and then stay fixed after
      # deferred_days stops incrementing
      beta_def <- (l_mod_par$b_abx != 0) * b_trt_def * deferred_days
      
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= l_spec$abx_days_def)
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
      
      # effect of antibiotic that builds up to a certain value then stays const
      beta_abx <- any(abx_today == 1) * l_mod_par$b_abx * 
        pmin(tt_day_from_rand, l_spec$abx_days_dis)
      
      # count of days after discontining 
      # e.g. 8 days after rand with discontinue at 7 days = 2 days since discontinued
      days_after_discon <- max(tt_day_from_rand - l_spec$strat_dis_day, 0)
      
      # once pt stops assume deterioration in their sym relative to soc
      beta_dis <- (l_mod_par$b_abx != 0) * b_trt_dis * days_after_discon
      
      total_abx_days <- sum(abx_today[1:j])
      # for discontinue, we assume abx completed if it runs for 7 days  
      abx_completed  <- as.integer(total_abx_days >= l_spec$strat_dis_day)
    }
    
    # before treatment with abx they will tend to get worse
    g_time[j] <- beta_time
    # once abx starts they will start to get better
    g_abx[j] <- beta_abx
    g_def[j] <- beta_def
    # although this progression may be modified by the reduced abx schedule
    g_dis[j] <- beta_dis
    
  }
  
  # data.table(
  #   day_seq, rand_day, abx_today, g_time, g_abx, g_def, g_dis
  # )
  
  list(
    abx_today = abx_today, 
    g_time = g_time, g_abx = g_abx, 
    g_def = g_def, g_dis = g_dis,
    offset = g_time + g_abx + g_def + g_dis
  )
}


sim20_stan_data <- function(
    dd, l_spec, l_trt_status
){
  
  l_mod_par <- l_spec[[paste0(l_spec$mod, "_par")]]
  
  dd[, trt := factor( trt, levels = names(l_trt_status$d1) )] 
  
  # is it reasonable to assume that all states are represented or is this 
  # going to cause me grief...? probably
  K <- length(l_spec$symptom_score)
  dd[, y := match(score, l_spec$symptom_score)]
  
  # basic - might be more refined with actual analysis
  tb_1 <- splines::ns(dd$day, df = l_mod_par$df_time, Boundary.knots = range(dd$day))
  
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
    trt = names(l_trt_status$d1)
  )
  
  # tb_2 <- splines::ns(d_grid$day, df = l_mod_par$df_time, Boundary.knots = range(d_grid$day))
  
  # grid must use exactly the same basis (same knots) as the data. A fresh ns()
  # puts the knots at quantiles of the grid days rather than the observed days.
  tb_2 <- predict(tb_1, newx = d_grid$day)
  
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
    M = l_spec$mcmc_re_draws
  )
  
  # used for gh quadrature to integrate out random effects
  ld <- sim20_stan_agg(ld, Q = l_spec$mcmc_re_nodes)
  
  l_mod <- list(
    ld = ld,
    # need to save these out for post processing...
    knots = knots,
    bndry_knots = bndry_knots,
    d_grid = d_grid
  )
  l_mod
}


# Gauss-Hermite nodes (z) and weights (w, sum to 1) for a standard normal
# (Golub-Welsch). Used to integrate the patient random intercept out of the 
# likelihood.
sim20_gh <- function(Q){
  J <- matrix(0, Q, Q)
  for(i in seq_len(Q - 1)) J[i, i + 1] <- J[i + 1, i] <- sqrt(i)
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(z = e$values[o], w = e$vectors[1, o]^2)
}

# Aggregate the long data in `ld` (from sim20_stan_data) for the marginalised 
# model in which the random effect is integrated out using GH quadrature
#  - rows with an identical design row (same arm and day) are one "cell"
#  - A[i, (k - 1) * C + c] = number of obs for patient i in cell c at level k
sim20_stan_agg <- function(ld, Q = 7L){
  
  X <- unclass(ld$X)
  # for each row in the design matrix, create a key to identify its components.
  key <- apply(round(X, 10), 1, paste, collapse = "_")
  # there are only a very small number of unique rows in the design matrix..
  u_key <- unique(key)
  C <- length(u_key)
  # key index 
  ix_cell <- match(key, u_key)
  # just pick out the unique rows for our new design matrix
  X_cell <- X[match(u_key, key), , drop = FALSE]
  
  d_a <- data.table::data.table(
    i = ld$ix_id, s = (ld$y - 1L) * C + ix_cell)[, .N, by = .(i, s)]
  # number of pts by number of unique X rows times 11 score categories
  # all zeros
  A <- matrix(0, ld$N_id, C * ld$K)
  # indexing into the pt x design row cells in A and enter how many 
  # times that row occurred (at the moment every pt has one
  # pbs per day)
  A[cbind(d_a$i, d_a$s)] <- d_a$N
  
  gh <- sim20_gh(Q)
  list(
    K = ld$K, N_id = ld$N_id, P = ld$P, 
    C = C, X_cell = X_cell, A = A,
    N_grid = ld$N_grid, X_grid = ld$X_grid,
    Q = as.integer(Q), z = gh$z, w = gh$w
  )
}


# Decisions ------

sim20_dec <- function(
    dd, 
    l_trt_status, 
    l_spec,
    l_dec, 
    fn_data = sim20_stan_data,
    fn_stanfit = sim20_fit
){
  
  # fit model and extract relevant posterior elements
  l_fit <- fn_stanfit(
    dd, fn_data, l_spec, l_trt_status
  )
  
  # update the decision state based on current state, 
  # the posterior prob of ni/fut and the decision thresholds
  l_dec_upd <- sim20_dec_upd(d_contr_smry = l_fit$d_contr_smry, l_dec, l_spec)
  
  # allocation weights for the next batch
  l_trt_status_new <- sim20_trt_status_upd(l_dec_upd$l_dec, l_trt_status)
  
  d_dec <- copy(l_fit$d_contr_smry)
  d_dec[, `:=`(
    i_anlys = l_spec$batch,
    n_pt = uniqueN(dd$id),
    evaluated = unname(l_dec_upd$evaluated[contrast]),
    dec = unname(l_dec_upd$l_dec$dec[contrast]),
    i_dec = unname(l_dec_upd$l_dec$i_anlys[contrast])
  )]
  # TRUE if the decision was made at this analysis (as opposed to carried over)
  d_dec[, dec_now := !is.na(i_dec) & i_dec == i_anlys]
  setcolorder(d_dec, c("i_anlys", "n_pt", "contrast"))
  
  list(
    l_trt_status_in = l_trt_status,
    l_trt_status_new = l_trt_status_new,
    l_dec_new = l_dec_upd$l_dec,
    d_dec = d_dec,
    # posterior summaries at this analysis for every trial (for reporting on 
    # recovered effects): direct parameters and durations in pain states
    # (d_con_smry is the same as the contrast rows in d_dec/d_cum_dec and 
    # d_sop_smry is large, neither are kept)
    l_smry = list(
      d_dur_smry = l_fit$d_dur_smry
    ),
    # example trials only: summaries of the estimated state occupancy 
    # probabilities (by symptom group), computed here from the draws so that 
    # the draws themselves (d_sop is ~1000 draws x days x arms x scores) do not
    # need to be stored
    l_sop = if(isTRUE(l_spec$return_posterior)) {
      sim20_sop_smry(l_fit$d_sop, l_spec) } else { NULL }
  )
  
}





sim20_dec_upd <- function(
    d_contr_smry, l_dec, l_spec
){
  
  # NI if Pr(dur_trt[4:11] - dur_soc[4:11] < 1) > decision_thresh
  # Fut if Pr(dur_trt[4:11] - dur_soc[4:11] > 1) > decision_thresh
  
  p_ni <- setNames(d_contr_smry$p_ni, d_contr_smry$contrast)
  p_fut <- setNames(d_contr_smry$p_fut, d_contr_smry$contrast)
  evaluated <- setNames(rep(FALSE, length(l_dec$dec)), names(l_dec$dec))
  
  eval_dec <- function(p_n, p_f, thr_n, thr_f){
    if(p_n > thr_n) return("ni")
    if(p_f > thr_f) return("fut")
    NA_character_
  }
  
  # need to refine this to prevent flip flopping...
  lock <- function(l_dec, ct, r){
    if(!is.na(r)){
      l_dec$dec[[ct]] <- r
      l_dec$i_anlys[[ct]] <- as.integer(l_spec$batch)
    }
    l_dec
  }
  
  # which trt arms are active?
  act <- sim20_trt_active(l_dec)
  
  for(trt in c("def", "dis")){
    ct <- paste0(trt, "_vs_soc")
    if(
      # is a decision yet to be made on this comparison
      is.na(l_dec$dec[[ct]]) && 
      # is the specific arm still active?
      act$d1[[trt]] 
    ){
      
      evaluated[[ct]] <- TRUE
      r <- eval_dec(
        p_ni[[ct]], p_fut[[ct]], l_spec$dec_thresh_ni, l_spec$dec_thresh_fut)
      
      l_dec <- lock(l_dec, ct, r)
    }
  }
  list(l_dec = l_dec, evaluated = evaluated)
}

# This trial only has a single domain with three treatment arms.
# Each domain is a simplex over its arms (allocation weights). 
# Names are fixed and never dropped, an arm that is no longer allocated to has 
# weight 0.
# - still open, default ratio: d1 c(soc = 1/3, def = 1/3, dis = 1/3)
# - still open, an arm dropped: d2 c(soc = 0.5, def = 0.5, dis = 0)
# - closed, winner becomes routine:   d1 c(soc = 0, def = 0, dis = 1)
sim20_trt_init <- function() {
  list(
    d1 = c(soc = 1/3, def = 1/3, dis = 1/3)
  )
}

sim20_trt_all_closed <- function(l_dec){
  act <- sim20_trt_active(l_dec)
  # closed when only one trt arm left active, i.e. both def and dis have
  # been determined to be ni/fut.
  sum(act$d1) == 1 
}

sim20_trt_active <- function(l_dec){
  
  dec <- l_dec$dec
  d1 <- c(soc = TRUE, def = TRUE, dis = TRUE)
  
  # here we are always dropping either def or dis. soc keeps on going until
  # we run out of resources
  
  r <- dec[["def_vs_soc"]]
  if(!is.na(r)){
    d1["def"] <- FALSE
  }
  
  r <- dec[["dis_vs_soc"]]
  if(!is.na(r)){
    d1["dis"] <- FALSE
  }
  
  list(d1 = d1)
}

sim20_trt_status_upd <- function(
    l_dec, 
    l_trt_status = sim20_trt_init()
){
  act <- sim20_trt_active(l_dec)
  w <- function(open, active){
    w <- open * active[names(open)]
    w / sum(w)
  }
  list(
    d1 = w(l_trt_status$d1, act$d1)
  )
}

sim20_contr_status_init <- function() {
  ct <- c("def_vs_soc", "dis_vs_soc")
  list(
    dec = setNames(rep(NA_character_, length(ct)), ct),
    # analysis at which the decision was made
    i_anlys = setNames(rep(NA_integer_, length(ct)), ct)
  )
}


# Fit and post proc ----

sim20_fit <- function(
    dd,
    fn_data = sim20_stan_data, 
    l_spec,
    l_trt_status
){
  
  l_stan <- fn_data(dd, l_spec, l_trt_status)
  
  foutname <- paste0(
    format(Sys.time(), format = "%Y%m%d%H%M%S"), 
    "-sim-", l_spec$ix_sim, 
    "-intrm-", l_spec$batch)
  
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
  } else if(l_spec$mcmc_type == "laplace"){
    f_1_optim <- m$optimize(data = l_stan$ld, jacobian = TRUE)
    f_1 <- m$laplace(
      data = l_stan$ld, mode = f_1_optim, draws = l_spec$mcmc_iter, refresh = 0,
      output_dir = l_spec$mc_out_dir,
      output_basename = foutname
    )
    
  } else {
    stop("mcmc_type not available: ", l_spec$mcmc_type, 
         " (sim20_fit_gam is not wired in)")
  }
  
  # model parameters
  b_post <- f_1$draws(variables = , format = "matrix")
  
  
  # probability of having each score by day
  d_sop <- sim20_post_sop(f_1, l_stan, l_spec)
  d_sop_smry <- d_sop[, .(
    mu = mean(prob),
    sd = sd(prob),
    q_025 = quantile(prob, 0.025, names = FALSE),
    q_975 = quantile(prob, 0.975, names = FALSE)
  ), keyby = .(day, trt, score)]
  
  
  # sop groups by symptoms
  
  grp <- sim20_score_grp()
  d_sop_symp <- rbindlist(lapply(names(grp), function(g){
    d_g <- d_sop[
      score %in% as.character(grp[[g]]), 
      .(prob = sum(prob)), by = .(day, trt, ix_draw)]
    d_g[, symptoms := g]
    d_g
  }))
  d_sop_symp_smry <- d_sop_symp[, .(
    mu = mean(prob),
    sd = sd(prob),
    q_025 = quantile(prob, 0.025, names = FALSE),
    q_975 = quantile(prob, 0.975, names = FALSE)
  ), keyby = .(day, trt, symptoms)]
  
  
  
  
  # duration in each state and contrast
  l_post_dur <- sim20_post_dur(d_sop, l_spec)
  
  
  # draws are in memory now so tidy up the csv files unless we are keeping 
  # this one
  if(!isTRUE(l_spec$return_posterior)){
    unlink(f_1$output_files())
  }
  
  list(
    d_sop = d_sop,
    d_sop_smry = d_sop_smry,
    
    d_sop_symp = d_sop_symp,
    d_sop_symp_smry = d_sop_symp_smry,
    
    # duration in each state during followup day 1...
    d_dur = l_post_dur$d_dur,
    d_dur_smry = l_post_dur$d_dur_smry,
    # contrasts
    d_contr = l_post_dur$d_contr,
    d_contr_smry = l_post_dur$d_contr_smry,
    
    # need to save these out for post processing...
    spline_spec = list(
      knots = l_stan$knots,
      bndry_knots = l_stan$bndry_knots
    ),
    
    f_1 = f_1
  )
}



# posterior draws of the probability of each score on each day/regimen in the
# prediction grid -> probability of each symptom state. Returns one row per
# draw, grid point and state.
sim20_post_sop <- function(f_1, l_stan, l_spec){
  
  p_post <- f_1$draws(variables = c("p_score"), format = "matrix")
  n_draws <- nrow(p_post)
  # stan grid has day x trt rows/structure
  res <- vector("list", nrow(l_stan$d_grid))
  i <- 1
  for (i in seq_len(nrow(l_stan$d_grid))) {
    # columns for grid point i, all K states: variable names are
    # "p_score[i,1]" ... "p_score[i,K]"
    cols <- sprintf("p_score[%d,%d]", i, l_spec$symptom_score)
    p_score <- p_post[, cols, drop = FALSE]
    
    # one row per draw x score. as.vector() runs down the columns, so all 
    # draws for score 1, then all draws for score 2 etc, which matches the 
    # rep(each = n_draws) for score
    res[[i]] <- data.table(
      day = l_stan$d_grid$day[i], trt = l_stan$d_grid$trt[i], ix_draw = seq_len(n_draws),
      score = rep(l_spec$symptom_score, each = n_draws), prob = as.vector(p_score)
    )
  }
  rbindlist(res)
}


# We are considering the difference in days with symptoms above a given 
# score. For NI we require that def/dis do not extend higher symptoms scores 
# for any more than (say) a day.
# Currntly, the protocol specifies:
# Total number of study days with symptom NRS >= 3 during Day 1 through 
# Day 28 after allocation is revealed. 
# NI if Pr(dur_trt[4:11] - dur_soc[4:11] < 1) > decision_thresh
# Fut if Pr(dur_trt[4:11] - dur_soc[4:11] > 1) > decision_thresh
sim20_post_dur <- function(
    d_sop, l_spec
){
  
  # duration in each state
  cats <- as.character(l_spec$symptom_score)
  d_dur <- d_sop[
    day %in% sim20_dur_days(l_spec), 
    .(dur = sum(prob)), keyby = .(trt, ix_draw, score)]
  
  d_dur_smry <- d_dur[, .(
    mu = mean(dur),
    sd = sd(dur),
    q_025 = quantile(dur, 0.025, names = FALSE),
    q_975 = quantile(dur, 0.975, names = FALSE)
  ), keyby = .(trt, score)
  ]
  
  # duration with the symptom scores nominated for decision making, i.e
  # moving towards our comparisons of interest.
  d_contrast <- d_dur[
    score %in% l_spec$symptom_dec_scores, .(dur = sum(dur)), keyby = .(trt, ix_draw)]
  
  # contrasts
  d_contr <- dcast(d_contrast, ix_draw ~ trt, value.var = "dur")
  d_contr[, def_vs_soc := def - soc]
  d_contr[, dis_vs_soc := dis - soc]
  
  cn <- c("def_vs_soc", "dis_vs_soc")
  d_contr_smry <- rbindlist(lapply(cn, function(ct){
    # extract draws
    x <- d_contr[[ct]]
    
    m_ni <- l_spec$dec_delta_ni
    
    # ns_vs_cs is superiority only so uses the superiority margin both ways
    # evaluating ns under the superiority rule leads to us possibly claiming 
    # that ns is superior. we revise the futility rule to an inferiority rule 
    # context where we have symmetry with the superiority rule. thus 
    # if we conclude that ns is inferior it is effectively the same as saying cs 
    # is superior.
    data.table(
      contrast = ct,
      mu = mean(x),
      sd = sd(x),
      q_025 = quantile(x, 0.025, names = FALSE),
      q_975 = quantile(x, 0.975, names = FALSE),
      # for ni we need high probability that we are not extending time at the 
      # higher symptom scores (currently 4:11)
      p_ni = mean(x < l_spec$dec_delta_ni),
      # if there is a high prob that we are extending time in higher symptom
      # scores then we call futility.
      p_fut = mean(x > l_spec$dec_delta_ni)
    )
  }))
  
  list(
    d_dur = d_dur,
    d_dur_smry = d_dur_smry,
    d_contr = d_contr,
    # summaries
    d_contr_smry = d_contr_smry
  )
}


# Util --------

# symptom score groupings (assume scale is 1:11) 
# 1-3 usual 
# 4-6: mild Increase in usual symptoms, no impact on daily activity 
# 7-9: mod Increase in usual symptoms, reducing ability for daily activity 
# 10-11: reqhosp Increase in usual symptoms and hospitalisation 
sim20_score_grp <- function(){
  
  list(usual = 1:3, mild = 4:6, mod = 7:9, reqhosp = 10:11)
}

# Days after allocation (day 0 = randomisation) over which time in the decision
# states is totalled. This is used by the fitted-model contrasts 
# (sim20_post_dur) AND by the true expected durations below, so the 
# estimand being recovered and the one being calibrated cannot drift apart.
# Default is every day from 1 to the last observation day (27 with the current
# obs_days). Set l_spec$dur_days to override (e.g. 1:28 if protocol day 28 
# is to be included - obs_days must then reach 28 as well).
sim20_dur_days <- function(l_spec){
  seq_len(max(l_spec$obs_days))
}

# total expected time in the decision states from a length-K vector of 
# expected time in each state
sim20_dur_dec <- function(dur, l_spec){
  sum(dur[match(l_spec$symptom_dec_scores, l_spec$symptom_score)])
}

# Day-by-day state occupancy probabilities starting from p_init at the onset of 
# symptoms (a Markov chain, so the marginal on day d is the day d-1 marginal
# times that day's transition matrix). 
#
# NB: the treatment overrides are passed on BY NAME to sim20_batch_abx. 
sim20_trans_matrix <- function(
    rand_day, trt, l_spec, 
    b_trt_def = NULL,
    b_trt_dis = NULL
) {
  
  l_mod_par <- l_spec[[paste0(l_spec$mod, "_par")]]
  K <- length(l_mod_par$p_init)
  day_seq <- 2:l_spec$max_symptom_days
  
  # effects for time, abx use, def and dis
  offsets <- sim20_batch_abx(
    rand_day = rand_day, trt = trt, l_spec = l_spec, day_seq = day_seq, 
    b_trt_def = b_trt_def, b_trt_dis = b_trt_dis
  )$offset
  
  p <- matrix(0, nrow = l_spec$max_symptom_days, ncol = K)
  p[1, ] <- l_mod_par$p_init
  
  alpha <- l_mod_par$alpha
  b_prev <- l_mod_par$b_prev
  b_prev_x_time <- l_mod_par$b_prev_x_time
  
  for (j in seq_along(day_seq)) {
    day_of_sympt <- day_seq[j]
    tt <- day_of_sympt - 1
    # length-K, one lp per prev state
    # offset is g_time + g_abx + g_def + g_dis
    lp <- b_prev + offsets[j]  
    
    # cumulative probs: K x (K-1)
    cum_p <- sapply(seq_len(K - 1), function(k) plogis(alpha[k] - lp))  
    trans <- matrix(0, K, K)
    trans[, 1] <- cum_p[, 1]
    for (k in 2:(K - 1)) {
      trans[, k] <- cum_p[, k] - cum_p[, k - 1]
    }
    trans[, K] <- 1 - cum_p[, K - 1]
    p[day_of_sympt, ] <- as.vector(p[day_of_sympt - 1, ] %*% trans)
  }
  # max_symptom_days x K: row r = P(state) at day_of_sympt = r
  p   
}


# Expected days per state over the post allocation window sim20_dur_days(), 
# averaged over the rand_day scenarios. Averages equally over rand_days 
# (matches sample(l_spec$rand_days,...) being an unweighted draw). Sums over the 
# FULL daily grid, not just the sparsely observed obs_days - the true expected 
# duration is a property of the underlying daily process, matching the 
# fitted-model contrast, which sums the predicted occupancy over every day in 
# the window.
#
# Returns a length-K vector named by score.
sim20_expected_dur <- function(
    trt, l_spec, 
    b_trt_def = NULL, b_trt_dis = NULL
) {
  
  dur_days <- sim20_dur_days(l_spec)
  K <- length(l_spec$symptom_score)
  stopifnot(
    "dur window runs past max_symptom_days" = 
      max(l_spec$rand_days) + max(dur_days) <= l_spec$max_symptom_days
  )
  
  durs <- vapply(l_spec$rand_days, function(rand_day) {
    p <- sim20_trans_matrix(
      rand_day, trt, l_spec, b_trt_def = b_trt_def, b_trt_dis = b_trt_dis)
    # day d after allocation is day of symptoms rand_day + d 
    colSums(p[rand_day + dur_days, , drop = FALSE])
  }, numeric(K))
  
  # average across rand_day scenarios
  out <- rowMeans(durs)
  names(out) <- l_spec$symptom_score
  out
}


# Calibrate the treatment effects for a scenario config. 
#
# For type one evaluation we want a treatment effect that would induce a 
# diff in expected time in the decision states (symptom_dec_scores) equal to the 
# NI margin. If any other simulation parameter changes, the treatment effect on 
# the log odds scale will need to be revised in order to continue to induce the 
# same NI margin in terms of diff in times.
#
# b_trt_dis only ever appears in the dis arm offset, and b_trt_def only in the
# def arm offset. That is, the two calibrations are decoupled and can be
# solved as two independent root-finds.
#
# l_spec:       the config 
# target_delta: target difference in expected time in the decision states 
#               (treatment minus soc). Default is the NI margin, 
#               +dec_delta_ni (i.e. trt spends dec_delta_ni more days in the 
#               higher symptom states, which is the NI boundary). 
# interval:     root range for the coefficients. Needs to span the solution 
#               (note that def is already worse than soc at b_trt_def = 0 
#               because abx starts later, so the solution for def can be 
#               negative).
sim20_calibrate_trt <- function(
    l_spec, 
    target_delta_def = 0, # l_spec$dec_delta_ni,
    target_delta_dis = 1,
    interval = c(-2, 2),
    tol = 1e-8
) {
  
  # recovery just function of time
  # l_spec = sim20_cfg_default()
  # add in for effects to be induced by timing
  str(l_spec$m_2_par)
  
  # ensure l_spec$m_2_par$b_abx is set appropriately
  
  l_spec$m_2_par$b_abx <- -0.02
  target_delta_def = 1.2
  target_delta_dis = 1.2
  interval = c(-2, 2)
  tol = 1e-8
  
  # CHECK YOUR ABX EFFECTS FIRST!!!!
  l_trt_status = sim20_trt_init()
  sim20_dur_contrast(l_spec, l_trt_status = sim20_trt_init())$contr
  
  # average duration in each state over post rand follow up period
  dur_soc <- sim20_expected_dur("soc", l_spec)
  d_soc <- sim20_dur_dec(dur_soc, l_spec)
  
  # difference (trt - soc) in time in the decision states, less the target. 
  # zero when we hit the target
  f_def <- function(b_trt) {
    dur <- sim20_expected_dur(
      "def", l_spec, b_trt_def = b_trt, b_trt_dis = 0)
    sim20_dur_dec(dur, l_spec) - d_soc - target_delta_def
  }
  f_dis <- function(b_trt) {
    dur <- sim20_expected_dur(
      "dis", l_spec, b_trt_def = 0, b_trt_dis = b_trt)
    sim20_dur_dec(dur, l_spec) - d_soc - target_delta_dis
  }
  
  root <- function(f, nm){
    f_end <- c(f(interval[1]), f(interval[2]))
    if(sign(f_end[1]) == sign(f_end[2])){
      stop(
        nm, ": no sign change over interval [", interval[1], ", ", interval[2], 
        "]. (diff - target) at the ends: ", 
        paste(sprintf("%.3f", f_end), collapse = ", "),
        ". At b = 0 it is ", sprintf("%.3f", f(0)), 
        ". Widen the interval or check the target is achievable.")
    }
    uniroot(f, interval = interval, tol = tol)$root
  }
  
  root(f_def, "def")
  root(f_dis, "dis")
  
  b_trt_def_star <- root(f_def, "def")
  b_trt_dis_star <- root(f_dis, "dis")
  
  dur_dis <- sim20_expected_dur(
    "dis", l_spec, b_trt_def = 0, b_trt_dis = b_trt_dis_star)
  dur_def <- sim20_expected_dur(
    "def", l_spec, b_trt_def = b_trt_def_star, b_trt_dis = 0)
  
  l_cal <- list(
    b_trt_dis = b_trt_dis_star,
    b_trt_def = b_trt_def_star,
    dur_soc   = dur_soc,
    dur_dis   = dur_dis,
    dur_def   = dur_def,
    # difference (trt - soc) in the decision states at the solution. This 
    # should equal target_delta
    delta_dis = sim20_dur_dec(dur_dis, l_spec) - d_soc,
    delta_def = sim20_dur_dec(dur_def, l_spec) - d_soc,
    # and with no treatment effect (b = 0) - the baseline diff due to the 
    # regimen alone (def starts abx later, dis stops it earlier)
    delta_dis_b0 = f_dis(0) + target_delta,
    delta_def_b0 = f_def(0) + target_delta
  )
  
  # lines to paste into the yml
  cat("\nTarget difference in expected days in states ", 
      paste(range(l_spec$symptom_dec_scores), collapse = ":"), 
      " over days ", paste(range(sim20_dur_days(l_spec)), collapse = ":"), 
      ": ", target_delta, "\n", sep = "")
  cat("(diff at b = 0: dis ", sprintf("%.3f", l_cal$delta_dis_b0), 
      ", def ", sprintf("%.3f", l_cal$delta_def_b0), ")\n", sep = "")
  cat("\nFor the yml:\n")
  cat("  b_trt_dis: ", sprintf("%.4f", b_trt_dis_star), "\n", sep = "")
  cat("  b_trt_def: ", sprintf("%.4f", b_trt_def_star), "\n", sep = "")
  cat("\nExpected days in each state (rows soc, dis, def):\n")
  print(round(rbind(soc = l_cal$dur_soc, dis = l_cal$dur_dis, def = l_cal$dur_def), 3))
  cat("\nAchieved difference in decision states: dis ", 
      sprintf("%.4f", l_cal$delta_dis), ", def ", 
      sprintf("%.4f", l_cal$delta_def), "\n", sep = "")
  
  invisible(l_cal)
}

sim20_dur_contrast <- function(
    l_spec, l_trt_status
    
){
  
  nms <- names(l_trt_status$d1)
  
  durs <- sapply(nms, function(nm){
    dur <- sim20_expected_dur(nm, l_spec)
    dur_dec <- sim20_dur_dec(dur, l_spec)
    dur_dec
  })
  
  def_vs_soc <- durs["def"] - durs["soc"]
  dis_vs_soc <- durs["dis"] - durs["soc"]
  
  list(
    durs = durs, contr = c(def_vs_soc = def_vs_soc, dis_vs_soc = dis_vs_soc)
  )
}

# Suggest b_prev simulation parameters based on 
# b_prev[s] = \phi × (latent midpoint of state s) + c.
# 
# \phi: this is the persistence on the latent scale. phi = 0 gives independence.
# Midpoint: the midpoint is the middle of state s’s cutpoint interval. 
# For the end states it is 1 logit beyond the outer cutpoint.
# c: this centres the vector so p_init stays roughly invariant when there is no time effect.
sim20_b_prev <- function(phi, p_init, alpha){
  K <- length(p_init)
  mid <- c(alpha[1] - 1, (alpha[-1] + alpha[-(K - 1)]) / 2, alpha[K - 1] + 1)
  mean_next <- function(b){
    cum <- sapply(seq_len(K - 1), function(k) plogis(alpha[k] - b))
    tr <- cbind(cum[, 1], cum[, -1, drop = FALSE] - cum[, -(K - 1), drop = FALSE],
                1 - cum[, K - 1])
    sum((p_init %*% tr) * seq_len(K))
  }
  b0 <- phi * mid
  c0 <- uniroot(function(cc) mean_next(b0 + cc) - sum(p_init * seq_len(K)),
                c(-30, 30))$root
  b0 + c0
}

sim20_enrol_time <- function(
    N,
    lambda = function(t, lambda_inf = 1.52, ramp_up = 90) { 
      lambda_inf * pmin(t/ramp_up, 1) },
    lambda_max = 1.52,
    ramp_up_period  = 90
) {
  
  t <- 0
  events <- numeric(0)
  while (length(events) < N) {
    # Propose next event from homogeneous PP
    t <- t + rexp(1, rate = lambda_max)
    
    # Accept with probability lambda(t) / lambda_max
    lambda_t <- lambda(t, lambda_max, ramp_up_period)
    if (runif(1) < lambda_t / lambda_max) {
      events <- c(events, t)
    }
  }
  # event times
  events
}


sim20_cfg_upd <- function(l_spec){
  # i don;t know why but sometimes vector parameters from yaml come in as lists
  # here i just unlist to convert to vectors.
  
  l_spec$n_batch <-  unlist(l_spec$n_batch)
  
  l_spec$n_batch <-  unlist(l_spec$n_batch)
  
  tmp <- unlist(l_spec$symptom_days)
  l_spec$symptom_days <- tmp[1]:tmp[2]
  # max_symptom_days gets picked up from sim20_cfg_derived
  
  # the day (or set of days) at which the randomisation occurs 
  # (some time after the start of the exac)
  tmp <- unlist(l_spec$rand_days)
  l_spec$rand_days <- tmp[1]:tmp[2]
  
  l_spec$obs_days <- unlist(l_spec$obs_days)
  
  tmp <- unlist(l_spec$symptom_score)
  l_spec$symptom_score <- tmp[1]:tmp[2]
  
  l_spec$symptom_dec_scores <- unlist(l_spec$symptom_dec_scores)
  
  l_spec$obs_days <- unlist(l_spec$obs_days)
  
  l_spec$m_1_par$p_init <- unlist(l_spec$m_1_par$p_init)
  l_spec$m_1_par$b_prev <- unlist(l_spec$m_1_par$b_prev)
  l_spec$m_1_par$b_time <- unlist(l_spec$m_1_par$b_time)
  
  l_spec$stop_when_resolved <- as.logical(l_spec$stop_when_resolved)
  
  l_spec <- sim20_cfg_derived(l_spec)
  
  l_spec
}

sim20_cfg_derived <- function(l_spec){
  
  # maximum day of follow up from actual start of symptoms (not randomisation)
  l_spec$max_symptom_days <- max(l_spec$symptom_days)
  
  l_spec$m_1_par$alpha <- qlogis(
    cumsum(l_spec$m_1_par$p_init))[-length(l_spec$m_1_par$p_init)]
  
  l_spec[["m_2_par"]] <- copy(l_spec$m_1_par)
  
  if(unname(Sys.info()[1]) == "Darwin"){
    log_info("On mac, reset cores to 5")
    l_spec$mc_cores <- 5
  } 
  
  l_spec$mc_out_dir <- here::here("tmp") 
  
  # example trials that keep their posterior (evenly spaced, includes trial 1)
  if(l_spec$n_ex > 0){
    l_spec$n_ex <- pmin(l_spec$n_ex, l_spec$n_sim)
    l_spec$ex_trial_ix <- unique(
      round(seq(1, l_spec$n_sim, length.out = l_spec$n_ex)))
  }
  
  # l_spec$smry_pars <- c(
  #   "a", "b_prev", "b_time", "b_abx",  "b_trt_def",  "b_trt_dis"
  #   )
  
  l_spec
  
}


sim20_cfg_default <- function(n_sim = 50){
  
  l_spec <- list(
    
    desc = "Only time impacts recovery",
    n_sim = n_sim,
    seed = 4231,
    mc_cores = 40,
    mcmc_warmup = 1000,
    mcmc_iter = 1000,
    mcmc_chain = 1,
    # "hmc" or "laplace" (laplace is really inaccurate but quick for just testing func)
    mcmc_type = "hmc", 
    mcmc_re_draws = 200, 
    # for Gauss-Hermite nodes
    mcmc_re_nodes = 7,
    
    mod = "m_2",
    
    # example trials
    n_ex = 4,
    # enrolment
    n_batch =  c(400, 100, 100),
    
    pt_per_day =  1.2,
    ramp_up_days =  60,
    
    symptom_days = 1:34,
    rand_days = 4:6,
    
    symptom_score = 1:11,
    
    # 3-10 on the original scale (4-11 here)
    symptom_dec_scores = 4:11,
    
    obs_days =  c(0, 2, 4, 6, 8, 10, 12, 14, 16, 20, 24, 28),
    
    # day abx started
    strat_def_day = 7,
    # day abx stoppe
    strat_dis_day = 7,
    
    # default duration of abx in the soc group
    abx_days_soc = 14,
    abx_days_def = 14,
    abx_days_dis = 7,
    
    pr_mis = 0.0,
    
    dec_delta_ni = 1,
    dec_thresh_ni = 0.98,
    dec_thresh_fut = 0.65,
    
    stop_when_resolved = TRUE
    
  )
  
  
  l_spec[["m_1_par"]] <- list(
    
    # if you change this you need to recalibrate everything else!!
    p_init =  c(
      0.001, 0.010, 0.050,
      0.18, 0.18, 0.19, 0.185, 0.162, 0.040,
      0.001, 0.001
    ),
    
    b_prev = c(
      -5.51, -3.97, -2.51, 
      -1.56, -1, -0.53, 
      -0.07, 0.45, 2.13, 
      3.79, 4.79
    ),
    
    # set up as a quadratic function
    # want the time effect to initially cause an increase in symptom sev
    # and then start to lead to a decrease in sympt sev as recovery progresses
    b_time = c(0.20, -0.015) ,
    
    # effect of abx linear with time (from commencement)
    b_abx = 0.0, 
    
    # effect of trt with time    
    # def deteriorates effect of abx due to delay
    b_trt_def = 0.0,
    # dis deteriorates effect of abx due to discontinuation
    b_trt_dis = 0.0,
    
    # spline setup
    df_time = 4
  )
  
  K <- length(l_spec$symptom_score); par <- l_spec$m_1_par
  
  l_spec <- sim20_cfg_derived(l_spec)
  
  l_spec
}

sim20_plot_sop_exac <- function(
    d_batch, symptoms = FALSE
){
  
  d_fig_1 <- copy(d_batch)
  
  if(symptoms){
    
    grp <- sim20_score_grp()
    d_fig_1 <- rbindlist(lapply(names(grp), function(g){
      d_g <- d_fig_1[score %in% as.character(grp[[g]]), ]
      d_g[, symptoms := g]
      d_g
    }))
    
    d_fig_1 <- d_fig_1[, .N, keyby = .(day, symptoms, trt)]
    d_fig_1[, N_tot := sum(N), keyby = .(day, trt)]
    d_grid <- CJ(
      day = l_spec$symptom_days,
      trt = c("soc", "def", "dis"),
      symptoms = names(grp))
    d_fig_1 <- base::merge(d_grid, d_fig_1, by = c("day", "symptoms", "trt"), all.x = T)
    d_fig_1[is.na(N), N := 0]
    d_fig_1[, N_tot := sum(N), keyby = .(day, trt)]
    d_fig_1[, p_obs := N/N_tot]
    d_fig_1[, symptoms := factor(symptoms, levels = names(grp))]
    d_fig_1[, trt := factor(trt, levels = c("soc", "def", "dis"))]
    d_fig_1 <- d_fig_1[, .(day, trt, symptoms, p_obs)]
    
    
    # compare observed proportions vs grouped sop
    p_1 <- ggplot(d_fig_1, aes(x = day, y = p_obs, group = trt, lty = trt)) +
      geom_line() +
      scale_linetype_discrete("") +
      facet_wrap(~symptoms, ncol  = 1) +
      theme(legend.position = "bottom")
    
    print(p_1)
  } else {
    
    d_fig_1 <- d_fig_1[, .N, keyby = .(day, score, trt)]
    d_fig_1[, N_tot := sum(N), keyby = .(day, trt)]
    d_grid <- CJ(
      day = l_spec$symptom_days,
      trt = c("soc", "def", "dis"),
      score = l_spec$symptom_score)
    d_fig_1 <- base::merge(d_grid, d_fig_1, by = c("day", "score", "trt"), all.x = T)
    d_fig_1[is.na(N), N := 0]
    d_fig_1[, N_tot := sum(N), keyby = .(day, trt)]
    d_fig_1[, p_obs := N/N_tot]
    d_fig_1[, score := factor(score, levels = l_spec$symptom_score)]
    d_fig_1[, trt := factor(trt, levels = c("soc", "def", "dis"))]
    d_fig_1 <- d_fig_1[, .(day, trt, score, p_obs)]
    
    
    # compare observed proportions vs grouped sop
    p_1 <- ggplot(d_fig_1, aes(x = day, y = p_obs, group = trt, lty = trt)) +
      geom_line() +
      scale_linetype_discrete("") +
      facet_wrap(~score, ncol  = 2) +
      theme(legend.position = "bottom")
    
    print(p_1)
  }
  
}

# post randomisation plots
sim20_plot_sop_vs_obs <- function(
    d_obs, d_smry, symptoms = FALSE
){
  
  d_fig_1 <- copy(d_obs)
  
  if(symptoms == T){
    grp <- sim20_score_grp()
    d_fig_1 <- rbindlist(lapply(names(grp), function(g){
      d_g <- d_fig_1[score %in% as.character(grp[[g]]), ]
      d_g[, symptoms := g]
      d_g
    }))
    # only gives you N by observation days
    d_fig_1 <- d_fig_1[, .N, keyby = .(day, symptoms, trt)]
    d_fig_1[, N_tot := sum(N), keyby = .(day, trt)]
    d_grid <- CJ(
      day = l_spec$obs_days,
      trt = c("soc", "def", "dis"),
      symptoms = names(grp))
    d_fig_1 <- base::merge(d_grid, d_fig_1, by = c("day", "symptoms", "trt"), all.x = T)
    d_fig_1[is.na(N), N := 0]
    d_fig_1[, N_tot := sum(N), keyby = .(day, trt)]
    d_fig_1[, p_obs := N/N_tot]
    d_fig_1[, symptoms := factor(symptoms, levels = names(grp))]
    d_fig_1[, trt := factor(trt, levels = c("soc", "def", "dis"))]
    d_fig_1 <- d_fig_1[, .(day, trt, symptoms, p_obs)]
    
    d_fig_2 <- copy(d_smry[, .(day, trt, symptoms, mu)])
    d_fig_2[, symptoms := factor(symptoms, levels = names(grp))]
    d_fig_2[, trt := factor(trt, levels = c("soc", "def", "dis"))]
    
    d_fig <- base::merge(
      d_fig_2, d_fig_1, by = c("day", "trt", "symptoms"), all.x = T
    )
    
    # compare observed proportions vs grouped sop
    p_1 <- ggplot(d_fig, aes(x = day, y = mu, group = trt, col = trt)) +
      geom_line() +
      geom_point(
        aes(y = p_obs)
      ) +
      scale_color_discrete("") +
      facet_wrap(~symptoms, ncol  = 1) +
      theme(legend.position = "bottom")
    
    print(p_1)
  } else {
    
    # only gives you N by observation days
    d_fig_1 <- d_fig_1[, .N, keyby = .(day, score, trt)]
    d_fig_1[, N_tot := sum(N), keyby = .(day, trt)]
    d_grid <- CJ(
      day = l_spec$obs_days,
      trt = c("soc", "def", "dis"),
      score = l_spec$symptom_score)
    d_fig_1 <- base::merge(d_grid, d_fig_1, by = c("day", "score", "trt"), all.x = T)
    d_fig_1[is.na(N), N := 0]
    d_fig_1[, N_tot := sum(N), keyby = .(day, trt)]
    d_fig_1[, p_obs := N/N_tot]
    d_fig_1[, score := factor(score, levels = l_spec$symptom_score)]
    d_fig_1[, trt := factor(trt, levels = c("soc", "def", "dis"))]
    d_fig_1 <- d_fig_1[, .(day, trt, score, p_obs)]
    
    d_fig_2 <- copy(d_smry[, .(day, trt, score, mu)])
    d_fig_2[, score := factor(score, levels = l_spec$symptom_score)]
    d_fig_2[, trt := factor(trt, levels = c("soc", "def", "dis"))]
    
    d_fig <- base::merge(
      d_fig_2, d_fig_1, by = c("day", "trt", "score"), all.x = T
    )
    
    # compare observed proportions vs grouped sop
    p_1 <- ggplot(d_fig, aes(x = day, y = mu, group = trt, col = trt)) +
      geom_line() +
      geom_point(
        aes(y = p_obs)
      ) +
      scale_color_discrete("") +
      facet_wrap(~score, ncol  = 2) +
      theme(legend.position = "bottom")
    
    print(p_1)
  }
  
}

# Examples --------

# exacerbation progression over entire period they are sick
sim20_ex_1 <- function(){
  
  # The separate parameters in the generator (b_abx, b_trt_dis, b_trt_def) are 
  # a scenario-design device, and the analysis doesn't need to recover them. 
  # They let us build:
  
  # Null: b_abx = 0 and the arm terms at 0, so all arms are equal and you check 
  # type-I error (assuming zero clinical margin).
  # Timing only: an effective antibiotic with the arm terms at 0, so differences 
  # arise purely from the schedules.
  # Timing plus compounding: an effective antibiotic with positive arm terms 
  # (relapse after stopping, harm from deferral).
  
  # 1. only time impacts recovery
  # 2. time and abx impacts recov
  # 3. time and abx and trt impacts recov
  
  
  # matching up dgp with occ probs
  l_spec <- sim20_cfg_default()
  l_spec$mod = "m_2"
  l_spec$mcmc_type = "hmc"
  l_spec$n_batch[1] <- 8000
  l_spec$is <- 1
  l_spec$ie <- l_spec$is + l_spec$n_batch[1] - 1
  l_spec$batch <- 1
  
  l_trt_status = sim20_trt_init()
  fn_decision = sim20_dec
  fn_data = sim20_stan_data
  fn_stanfit = sim20_fit
  
  str(l_spec$m_1_par)
  # nrs - add 1 to everything - so here we do 1:11 but in real life:
  # 0-2: usual No symptoms beyond usual and no problems undertaking usual activity 
  # 3-5: mild Increase in usual symptoms, no impact on daily activity 
  # 6-8: mod Increase in usual symptoms, reducing ability for daily activity 
  # 9-10: reqhosp Increase in usual symptoms and hospitalisation 
  l_spec$m_2_par$p_init <- c(
    0.001, 0.010, 0.050,
    0.18, 0.18, 0.19, 0.185, 0.162, 0.040,
    0.001, 0.001
  )
  sum(l_spec$m_2_par$p_init)
  l_spec$m_2_par$alpha <- qlogis(
    cumsum(l_spec$m_2_par$p_init))[-length(l_spec$m_2_par$p_init)]
  
  #
  # markov - adjustment for previous days score and correlation structure.
  # 
  # the sign alone does not tell you whether a patient sticks or moves away to 
  # the current score. 
  # The tomorrow's score distribution is P(score <= k) = plogis(alpha[k] − lp), 
  # with lp = b_prev[prev] + the time terms. A positive shift moves tomorrow’s 
  # scores up and a negative shift moves them down, 
  # **relative to the baseline distribution you get at lp = 0**. 
  # That baseline is p_init, at the time of writing, the median is around 7.
  # median(sample(1:11, 1000, replace = T, prob = l_spec$m_2_par$p_init)) 
  # 
  # So for a patient at 6 today:
  # 
  # Sticky to 6: b_prev[6] has to be negative, around −0.8, because 6 sits 
  # below the baseline median. 
  # Sticky to 9: b_prev[9] has to be clearly positive, since 9 sits above the 
  # baseline. 
  # A positive b_prev[6]: doesn’t push the patient away from 6 in any absolute 
  # sense. It makes tomorrow’s score tend to be worse than the baseline. 
  # That happens to be away from 6 only when 6 is below the baseline median.
  #
  # What creates stickiness is the pattern across states. b_prev has to 
  # increase with the previous score, at a rate comparable to the cutpoint spacing.
  # 
  # If b_prev is flat, there is no persistence at all, whatever its sign.
  # If it rises too slowly, the effect is lost.
  #
  # In a nutsheell, the absolute level of the vector isn’t meaningful on its own, 
  # only its profile across states and where that sits relative to the cutpoints.
  
  # calculating reasonable values for b_prev. the phi is very roughly 
  # analogous to the lag 1 correlation in symptom score but depends on the 
  # cutpoint scaling. 
  # Writing the model as a latent variable, tomorrow’s latent location is \phi 
  # times the latent midpoint of today’s state, plus logistic noise, i.e.
  # the ar1 coefficient but on th e latent scale
  # dput(round(sim20_b_prev(phi = 0.7, l_spec$m_2_par$p_init, l_spec$m_2_par$alpha), 2))
  
  # l_spec$m_2_par$b_prev <- c(
  #   -5.51, -3.97, -2.51,
  #   -1.56, -1, -0.53,
  #   -0.07, 0.45, 2.13,
  #   3.79, 4.79)
  
  
  ## Scenarios --------
  
  # only time needed for recovery
  l_spec$m_2_par$b_time <- c(0.2, -0.015) 
  l_spec$m_2_par$b_abx <- 0.0
  l_spec$m_2_par$b_trt_def <- 0.0
  l_spec$m_2_par$b_trt_dis <- 0.0
  l_dat <- sim20_batch(l_spec, l_trt_status)
  # true
  sim20_dur_contrast(l_spec, l_trt_status)$contr
  # observed
  round(prop.table(table(l_dat$d_obs[day == 0, score])), 2)
  sim20_plot_sop_exac(l_dat$d_batch, symptoms = T)
  
  # antibiotic timing induces effects
  l_spec$m_2_par$b_time <- c(0.2, -0.015) 
  l_spec$m_2_par$b_abx <- -0.025
  l_spec$m_2_par$b_trt_def <- 0.0
  l_spec$m_2_par$b_trt_dis <- 0.0
  l_dat <- sim20_batch(l_spec, l_trt_status)
  sim20_dur_contrast(l_spec, l_trt_status)$contr
  sim20_plot_sop_exac(l_dat$d_batch, symptoms = T)
  
  # defer futher delays recovery
  l_spec$m_2_par$b_abx <- -0.025
  l_spec$m_2_par$b_trt_def <- 0.1
  l_spec$m_2_par$b_trt_dis <- 0.0
  l_dat <- sim20_batch(l_spec, l_trt_status)
  sim20_plot_sop_exac(l_dat$d_batch, symptoms = T)
  
  # dis pushes out recovery
  l_spec$m_2_par$b_abx <- -0.025
  l_spec$m_2_par$b_trt_def <- 0.0
  l_spec$m_2_par$b_trt_dis <- 0.2
  l_dat <- sim20_batch(l_spec, l_trt_status)
  sim20_plot_sop_exac(l_dat$d_batch, symptoms = T)
  
  # if abx has no effect then it is implausible to think that discontinue
  # or defer will have any effect.
  l_spec$m_2_par$b_abx <- 0.0
  l_spec$m_2_par$b_trt_def <- 0.0
  l_spec$m_2_par$b_trt_dis <- 0.2
  l_dat <- sim20_batch(l_spec, l_trt_status)
  sim20_plot_sop_exac(l_dat$d_batch, symptoms = T)
  
}

# demo of main function calls
sim20_ex_2 <- function(){
  
  # matching up dgp with occ probs
  l_spec <- sim20_cfg_default()
  l_spec$mod = "m_2"
  l_spec$mcmc_type = "laplace"
  l_spec$n_batch[1] <- 1000
  l_spec$is <- 1
  l_spec$ie <- l_spec$is + l_spec$n_batch[1] - 1
  l_spec$batch <- 1
  l_spec$m_2_par$b_trt_def
  l_spec$m_2_par$b_trt_dis
  l_spec$m_2_par$df_time <- 4
  
  l_spec$m_2_par$p_init
  qlogis(
    cumsum(l_spec$m_2_par$p_init))[-length(l_spec$m_2_par$p_init)]
  l_spec$m_2_par$alpha
  
  l_trt_status = sim20_trt_init()
  fn_decision = sim20_dec
  fn_data = sim20_stan_data
  fn_stanfit = sim20_fit
  
  # data generation
  l_dat <- sim20_batch(l_spec, l_trt_status)
  l_dat$d_btch
  l_dat$d_obs
  
  # model data
  l_stan <- sim20_stan_data(dd = copy(l_dat$d_obs), l_spec, l_trt_status)
  str(l_stan)
  
  # model fit
  dd = copy(l_dat$d_obs)
  
  pr_mis <- 0.1
  ix_mis <- sample(1:nrow(dd), size = round(nrow(dd)*pr_mis), replace = F)
  dd_mis <- dd[!(seq_len(.N) %in% ix_mis)]
  
  l_fit <- sim20_fit(
    dd = copy(dd_mis),
    fn_data = sim20_stan_data,
    l_spec, l_trt_status
  )
  
  sim20_plot_sop_vs_obs(dd_mis, l_fit$d_sop_symp_smry, symptoms = T)
  sim20_plot_sop_vs_obs(
    d_obs = copy(dd_mis), 
    d_smry = copy(l_fit$d_sop_smry), symptoms = F)
  
  
}


sim20_ex_3 <- function(){
  
  # matching up dgp with occ probs
  # load sim specification
  f_spec <- here::here("./etc/sim20/cfg-sim20-v11.yml")
  l_spec <- config::get(file = f_spec)
  stopifnot("Config is null" = !is.null(l_spec))
  l_spec <- sim20_cfg_upd(l_spec)
  
  l_spec$mod = "m_2"
  l_spec$mcmc_type = "hmc"
  l_spec$n_batch[1] <- 1000
  l_spec$is <- 1
  l_spec$ie <- l_spec$is + l_spec$n_batch[1] - 1
  l_spec$batch <- 1
  
  l_trt_status = sim20_trt_init()
  fn_decision = sim20_dec
  fn_data = sim20_stan_data
  fn_stanfit = sim20_fit
  
  # data generation
  l_dat <- sim20_batch(l_spec, l_trt_status)
  l_dat$d_btch
  l_dat$d_obs
  
  # model fit
  dd = copy(l_dat$d_obs)
  l_fit <- sim20_fit(
    dd = copy(l_dat$d_obs),
    fn_data = sim20_stan_data,
    l_spec, l_trt_status
  )
  
  # plots
  sim20_plot_sop_vs_obs(l_dat$d_obs, l_fit$d_sop_symp_smry, symptoms = F)
  
  
}



# Reporting --------
# Summaries used by the quarto report (mars-sim20-report.qmd). Each takes the 
# list of trials for one scenario (r, each element the output of 
# sim20_run_trial) and the config saved with it (l_spec). The layout follows 
# the sim_05_smry_* functions in sim-05.R so the reports line up across 
# projects.
#
# Elements of r[[i]] that are used:
#   d_all_obs   observed (post randomisation) patient data, all analyses
#   d_cum_dec   one row per contrast per analysis: posterior summary of the 
#               contrast and the locked decision at that analysis
#   l_res       per analysis: allocation weights in/new and, for the example 
#               trials only, l_fit (which holds the draws of the occupancy 
#               probabilities, d_sop)
#   l_trt_status final allocation weights
#   n_enrol     patients enrolled when the trial ended
#
# Decisions are stored as "ni" (strategy non-inferior to soc) or "fut" (strategy
# futile, i.e. likely to extend days with symptoms by more than the margin). 
# Contrasts are strategy minus soc in expected days in the decision states so 
# a negative difference favours the strategy. There is no superiority decision.

sim20_arm_labs <- function(){
  c(soc = "SoC", def = "Deferred", dis = "Discontinue")
}

sim20_dec_labs <- function(){
  data.table(
    contrast = rep(c("def_vs_soc", "dis_vs_soc"), each = 2),
    rule = rep(c("ni", "fut"), 2),
    lab = c(
      "Deferred non-inferior to standard care",
      "Deferred futile relative to standard care",
      "Discontinue non-inferior to standard care",
      "Discontinue futile relative to standard care")
  )
}

# the arms that make up each contrast
sim20_contr_arms <- function(){
  list(def_vs_soc = c("soc", "def"), dis_vs_soc = c("soc", "dis"))
}

# days after allocation on which patients are observed, excluding day 0 
# (randomisation). The occupancy summaries used to compare the model against 
# the observed data are averaged over these days, not the whole of 
# sim20_dur_days, because visits are only every few days and the 
# average over the visit days is not the average over all of the days 
# when the occupancy probabilities are changing over time.
sim20_obs_days_fu <- function(l_spec){
  setdiff(l_spec$obs_days, 0)
}

# observed data (d_all_obs) does not carry the enrolment batch. patient ids 
# run consecutively through the batches so it can be recovered from the id.
sim20_id_batch <- function(id, l_spec){
  nb <- l_spec$n_batch
  findInterval(id, cumsum(c(0, nb[-length(nb)])) + 1L)
}

# decisions at the end of each trial: one row per sim and contrast with the 
# locked decision (NA if none), the analysis it was made at and the number 
# enrolled at that analysis
sim20_final_dec <- function(r){
  
  rbindlist(lapply(seq_along(r), function(i_sim){
    d <- r[[i_sim]]$d_cum_dec
    # number of patients at each analysis, to pick up the number enrolled at
    # the time a decision was made
    d_n <- unique(d[, .(i_dec = i_anlys, n_enrl = n_pt)])
    # state at the last analysis run for each contrast, NA indicates no decision
    d_fin <- d[i_anlys == max(i_anlys), .(contrast, dec, i_dec)]
    base::merge(d_fin, d_n, by = "i_dec", all.x = TRUE, sort = FALSE)
  }), idcol = "i_sim")
}

# cumulative probability of each decision by interim. decisions are locked so a
# decision made at an earlier analysis is retained at later ones. mcse is the
# monte carlo standard error of the probability.
sim20_smry_pr_dec <- function(r, l_spec){
  
  n_sim <- length(r)
  n_anlys <- length(l_spec$n_batch)
  d_fin <- sim20_final_dec(r)
  d_lab <- sim20_dec_labs()
  
  d_out <- rbindlist(lapply(seq_len(nrow(d_lab)), function(k){
    d_ct <- d_fin[contrast == d_lab$contrast[k]]
    data.table(
      contrast = d_lab$contrast[k],
      rule = d_lab$rule[k],
      lab = d_lab$lab[k],
      i_anlys = seq_len(n_anlys),
      mu = vapply(seq_len(n_anlys), function(i){
        sum(d_ct$dec == d_lab$rule[k] & d_ct$i_dec <= i, na.rm = TRUE) / n_sim
      }, numeric(1))
    )
  }))
  d_out[, mcse := sqrt(mu * (1 - mu) / n_sim)]
  d_out[, rule := factor(rule, levels = c("ni", "fut"))]
  d_out[]
}

# number enrolled at the time of the (first and only, since locked) decision for 
# each contrast and rule. All patients inform every contrast because the 
# contrasts come from a single joint model so n_inform equals n_enrolled.
# n_arms is the number randomised to the two arms that make up the contrast.
sim20_smry_dec_info <- function(r, l_spec) {
  
  n_sim <- length(r)
  d_fin <- sim20_final_dec(r)
  d_first <- d_fin[
    !is.na(dec), .(i_sim, contrast, rule = dec, i_anlys = i_dec, n_enrl)]
  d_lab <- sim20_dec_labs()
  
  if (nrow(d_first) == 0) {
    # no decisions in any trial. return the same table as below with no 
    # decisions so that the tables in the report still work
    d_smry <- copy(d_lab)
    d_smry[, `:=`(
      n_dec = 0L, pr_dec = 0, 
      mu_n_enrl = NA_real_, q025_n_enrl = NA_real_, q975_n_enrl = NA_real_,
      mu_n_info = NA_real_, q025_n_info = NA_real_, q975_n_info = NA_real_,
      prop_info = NA_real_, mu_n_arms = NA_real_, mu_anlys = NA_real_)]
    d_smry[, rule := factor(rule, levels = c("ni", "fut"))]
    setcolorder(d_smry, c("contrast", "rule", "lab"))
    return(list(d_inform_tot = d_first, d_smry = d_smry))
  }
  
  # data is long (one row per patient visit) so get one row per patient
  d_pt <- lapply(r, function(rr) unique(rr$d_all_obs[, .(id, trt)], by = "id"))
  arms_in <- sim20_contr_arms()
  
  d_first[, n_arms := mapply(function(s, ct, i){
    d <- d_pt[[s]]
    as.double(sum(sim20_id_batch(d$id, l_spec) <= i & d$trt %in% arms_in[[ct]]))
  }, i_sim, contrast, i_anlys)]
  
  d_first[, `:=`(n_enrl = as.double(n_enrl), n_inform = as.double(n_enrl))]
  d_first[, inform_prop := n_inform / n_enrl]
  
  d_smry <- d_first[, .(
    n_dec = .N,
    pr_dec = .N / n_sim,
    mu_n_enrl = mean(n_enrl),
    q025_n_enrl = quantile(n_enrl, 0.025, names = FALSE),
    q975_n_enrl = quantile(n_enrl, 0.975, names = FALSE),
    mu_n_info = mean(n_inform),
    q025_n_info = quantile(n_inform, 0.025, names = FALSE),
    q975_n_info = quantile(n_inform, 0.975, names = FALSE),
    prop_info = mean(inform_prop),
    mu_n_arms = mean(n_arms),
    mu_anlys = mean(i_anlys)
  ), keyby = .(contrast, rule)]
  
  # include decisions that never occurred
  d_smry <- base::merge(
    d_lab, d_smry, by = c("contrast", "rule"), all.x = TRUE, sort = FALSE)
  d_smry[is.na(n_dec), `:=`(n_dec = 0L, pr_dec = 0)]
  d_smry[, rule := factor(rule, levels = c("ni", "fut"))]
  setorder(d_smry, contrast, rule)
  
  list(
    # one row per decision made
    d_inform_tot = d_first,
    d_smry = d_smry
  )
}

# trial level resolution. The trial has a single domain (soc, def, dis) and 
# is resolved once both strategies have a decision, at which point only soc is 
# left receiving patients and (if stop_when_resolved) enrolment stops. Returns
#  d_pr:    cumulative probability the trial is resolved by interim
#  d_n:     number enrolled when the trial was resolved
#  d_trial: number enrolled in the whole trial
sim20_smry_trial <- function(r, l_spec){
  
  n_sim <- length(r)
  n_anlys <- length(l_spec$n_batch)
  
  # number of contrasts with a locked decision at each analysis
  d_res <- rbindlist(lapply(r, function(rr){
    rr$d_cum_dec[, .(n_dec = sum(!is.na(dec)), n_ct = .N, n_enrl = n_pt[1]), 
                 by = i_anlys]
  }), idcol = "i_sim")
  
  # first analysis at which every contrast has a decision
  d_first <- d_res[n_dec == n_ct][order(i_sim, i_anlys), .SD[1], by = i_sim]
  
  d_pr <- data.table(i_anlys = seq_len(n_anlys))
  d_pr[, mu := vapply(i_anlys, function(i) sum(d_first$i_anlys <= i) / n_sim, 
                      numeric(1))]
  
  if (nrow(d_first) == 0) {
    d_n <- data.table(
      n_dec = 0L, pr_dec = 0, mu_n_enrl = NA_real_, 
      q025_n_enrl = NA_real_, q975_n_enrl = NA_real_)
  } else {
    d_n <- d_first[, .(
      n_dec = .N,
      pr_dec = .N / n_sim,
      mu_n_enrl = mean(n_enrl),
      q025_n_enrl = quantile(n_enrl, 0.025, names = FALSE),
      q975_n_enrl = quantile(n_enrl, 0.975, names = FALSE)
    )]
  }
  
  n_final <- vapply(r, function(rr) as.double(rr$n_enrol), numeric(1))
  d_trial <- data.table(
    mu_n_enrl = mean(n_final),
    q025_n_enrl = quantile(n_final, 0.025, names = FALSE),
    q975_n_enrl = quantile(n_final, 0.975, names = FALSE),
    pr_stop_early = mean(n_final < sum(l_spec$n_batch))
  )
  
  list(d_pr = d_pr, d_n = d_n, d_trial = d_trial)
}

# True effects for a scenario, from the data generating parameters. Contrasts 
# in expected days (days 1 to max(dur_days) after allocation) in each symptom 
# score, in groups of scores (sim20_score_grp) and in the decision states 
# (state = "dec"). Uses sim20_expected_dur, so is the same quantity the fitted 
# model is estimating (sim20_post_dur).
sim20_true_effects <- function(l_spec){
  
  trts <- names(sim20_trt_init()$d1)
  # K x 3 expected days in each score by trt
  dur <- vapply(trts, function(trt) sim20_expected_dur(trt, l_spec), 
                numeric(length(l_spec$symptom_score)))
  
  grp <- lapply(sim20_score_grp(), as.character)
  st <- c(
    setNames(as.list(rownames(dur)), rownames(dur)),
    grp,
    list(dec = as.character(l_spec$symptom_dec_scores))
  )
  
  rbindlist(lapply(names(st), function(s){
    d <- colSums(dur[st[[s]], , drop = FALSE])
    data.table(
      contrast = c("def_vs_soc", "dis_vs_soc"), 
      state = s, 
      truth = unname(c(d["def"] - d["soc"], d["dis"] - d["soc"])))
  }))
}

# True state occupancy probabilities for groups of symptom scores under the 
# data generating parameters, averaged equally over the randomisation days 
# (the same population the fitted model sees). Returns
#  d_day:   by trt, group and day after allocation (0 = randomisation)
#  d_avg:   average over the days patients are observed (sim20_obs_days_fu)
#  d_base:  distribution of the score at randomisation (same for all arms)
#  d_onset: by trt, group and day from onset of symptoms (all days, including
#           those before randomisation which are not seen by the analysis)
sim20_true_sop <- function(l_spec){
  
  trts <- names(sim20_trt_init()$d1)
  scores <- l_spec$symptom_score
  K <- length(scores)
  grp_def <- sim20_score_grp()
  days <- 0:max(l_spec$obs_days)
  avg_days <- sim20_obs_days_fu(l_spec)
  
  avg_rd <- function(trt, f){
    Reduce(`+`, lapply(l_spec$rand_days, function(rd){
      f(sim20_trans_matrix(rd, trt, l_spec), rd)
    })) / length(l_spec$rand_days)
  }
  
  # probability of each score by day after allocation
  d_post <- rbindlist(lapply(trts, function(trt){
    p <- avg_rd(trt, function(p, rd) p[rd + days, , drop = FALSE])
    data.table(
      trt = trt, day = rep(days, times = K), 
      score = rep(scores, each = length(days)), p = as.vector(p))
  }))
  
  # and by day from onset
  d_onset <- rbindlist(lapply(trts, function(trt){
    p <- avg_rd(trt, function(p, rd) p)
    data.table(
      trt = trt, day_sympt = rep(seq_len(nrow(p)), times = K), 
      score = rep(scores, each = nrow(p)), p = as.vector(p))
  }))
  
  grp_sum <- function(d, keys){
    d_g <- rbindlist(lapply(names(grp_def), function(g){
      d_x <- d[score %in% grp_def[[g]], .(p = sum(p)), by = keys]
      d_x[, symptoms := g]
      d_x
    }))
    d_g[, symptoms := factor(symptoms, levels = names(grp_def))]
    d_g[]
  }
  
  d_day <- grp_sum(d_post, c("trt", "day"))
  
  list(
    d_day = d_day[, .(trt, symptoms, day, truth = p)],
    d_avg = d_day[day %in% avg_days, .(truth = mean(p)), by = .(trt, symptoms)],
    d_base = d_post[trt == "soc" & day == 0, .(score, truth = p)],
    d_onset = grp_sum(d_onset, c("trt", "day_sympt"))[
      , .(trt, symptoms, day_sympt, truth = p)]
  )
}

# occupancy probabilities for groups of symptom scores from the posterior 
# draws of the occupancy probabilities (d_sop from sim20_fit: one row per draw,
# day, trt and score).
#  d_day: by trt, group and day (day 0 = randomisation), summarised over draws
#  d_avg: average over the days patients are observed (sim20_obs_days_fu) for 
#         each draw, summarised over the draws, i.e. the expected proportion of 
#         observed follow up days spent in the group. Averaged over the same 
#         days as the observed data so the two can be compared directly.
sim20_sop_smry <- function(d_sop, l_spec){
  
  grp_def <- sim20_score_grp()
  avg_days <- sim20_obs_days_fu(l_spec)
  
  smry <- function(d, keys){
    d[, .(
      mu = mean(p),
      q_025 = quantile(p, 0.025, names = FALSE),
      q_975 = quantile(p, 0.975, names = FALSE)
    ), keyby = keys]
  }
  
  d_grp <- rbindlist(lapply(names(grp_def), function(g){
    d_g <- d_sop[score %in% grp_def[[g]], .(p = sum(prob)), by = .(ix_draw, trt, day)]
    d_g[, symptoms := g]
    d_g
  }))
  d_grp[, symptoms := factor(symptoms, levels = names(grp_def))]
  
  list(
    d_day = smry(d_grp, c("trt", "symptoms", "day")),
    d_avg = smry(
      d_grp[day %in% avg_days, .(p = mean(p)), by = .(ix_draw, trt, symptoms)], 
      c("trt", "symptoms"))
  )
}

# which simulated trial to use as the example. Unless ix is given, the 
# example is picked from the trials that kept their posterior (ex_trial_ix) 
# and is the one that ran through the most interim analyses (the first of 
# those if tied), so there is more to see.
sim20_example_ix <- function(r, ix = NULL){
  
  if(!is.null(ix)) return(as.integer(ix))
  
  has_post <- vapply(r, function(rr) {
    !is.null(rr$l_res[[1]]$l_sop) || !is.null(rr$l_res[[1]]$l_fit)
  }, logical(1))
  # no example trials were kept, fall back to the first trial
  if(!any(has_post)) return(1L)
  
  n_anlys <- vapply(r, function(rr) length(rr$l_res), numeric(1))
  n_anlys[!has_post] <- -Inf
  which.max(n_anlys)
}

# Summaries of one simulated trial. 
#  d_enrol:   patients enrolled in each batch and cumulatively, by arm
#  d_alloc:   target allocation weights entering each batch against the 
#             realised allocation in the batch
#  d_base:    observed distribution of the score at randomisation against the 
#             true one
#  d_obs_day: observed proportion of patients in each symptom group by day and
#             arm (all patients in the trial)
#  d_obs_int: observed proportion of follow up observations in each symptom 
#             group by arm using the patients enrolled by each interim
#  d_dec:     posterior summaries and decisions for each contrast by interim
#  d_wgt:     allocation weights entering and after each analysis
#  d_sop_day, d_sop_avg: estimated occupancy probabilities for groups of 
#             symptom scores by interim (only if the posterior was kept)
#  d_true_*:  truth
sim20_smry_example <- function(r, l_spec, ix = NULL){
  
  ix <- sim20_example_ix(r, ix)
  rr <- r[[ix]]
  n_anlys <- length(rr$l_res)
  trts <- names(sim20_trt_init()$d1)
  grp_def <- sim20_score_grp()
  K <- length(l_spec$symptom_score)
  
  d_obs <- copy(rr$d_all_obs)
  d_obs[, batch := sim20_id_batch(id, l_spec)]
  grp_map <- setNames(rep(names(grp_def), lengths(grp_def)), unlist(grp_def))
  d_obs[, symptoms := factor(grp_map[as.character(score)], levels = names(grp_def))]
  d_obs[, trt := factor(trt, levels = trts)]
  # one row per patient
  d_pt <- unique(d_obs, by = "id")[, .(id, trt, batch)]
  
  # enrolment by batch (the batch enrolled before the analysis of the same 
  # number) and arm, including arms with no patients
  d_enrol <- base::merge(
    CJ(batch = seq_len(n_anlys), trt = factor(trts, levels = trts)), 
    d_pt[, .(n = .N), by = .(batch, trt)], 
    by = c("batch", "trt"), all.x = TRUE)
  d_enrol[is.na(n), n := 0L]
  setorder(d_enrol, trt, batch)
  d_enrol[, n_cum := cumsum(n), by = trt]
  
  # target allocation weights entering each batch against the realised 
  d_alloc <- rbindlist(lapply(seq_len(n_anlys), function(i){
    w <- rr$l_res[[i]]$l_trt_status_in$d1
    d_b <- d_pt[batch == i]
    data.table(
      batch = i, arm = names(w), target = as.numeric(w),
      n = vapply(names(w), function(a) sum(d_b$trt == a), numeric(1), 
                 USE.NAMES = FALSE),
      n_batch = nrow(d_b))
  }))
  d_alloc[, realised := n / n_batch]
  
  l_true <- sim20_true_sop(l_spec)
  
  # score at randomisation against the true distribution
  d_0 <- d_obs[day == 0]
  d_base <- data.table(
    score = l_spec$symptom_score,
    obs = tabulate(d_0$score, nbins = K) / nrow(d_0)
  )
  d_base <- base::merge(d_base, l_true$d_base, by = "score")
  
  # observed symptoms by day and arm, all patients
  d_obs_day <- base::merge(
    CJ(trt = factor(trts, levels = trts), day = l_spec$obs_days, 
       symptoms = factor(names(grp_def), levels = names(grp_def))),
    d_obs[, .(n = .N), by = .(trt, day, symptoms)], 
    by = c("trt", "day", "symptoms"), all.x = TRUE)
  d_obs_day[is.na(n), n := 0L]
  d_obs_day[, prop := n / sum(n), by = .(trt, day)]
  
  # by interim, proportion of the follow up observations (day > 0) in each 
  # group for the patients enrolled to that point
  d_grid_int <- CJ(
    trt = factor(trts, levels = trts), 
    symptoms = factor(names(grp_def), levels = names(grp_def)))
  d_obs_int <- rbindlist(lapply(seq_len(n_anlys), function(i){
    d <- base::merge(
      d_grid_int, d_obs[batch <= i & day > 0, .(n = .N), by = .(trt, symptoms)], 
      by = c("trt", "symptoms"), all.x = TRUE)
    d[is.na(n), n := 0L]
    d[, prop := n / sum(n), by = trt]
    d[, i_anlys := i]
    d
  }))
  
  # allocation weights by analysis
  d_wgt <- rbindlist(lapply(seq_len(n_anlys), function(i){
    w_in <- rr$l_res[[i]]$l_trt_status_in$d1
    w_new <- rr$l_res[[i]]$l_trt_status_new$d1
    data.table(
      i_anlys = i, arm = names(w_in), 
      w_in = as.numeric(w_in), w_new = as.numeric(w_new))
  }))
  
  # estimated occupancy probabilities, only if the posterior was kept
  has_post <- !is.null(rr$l_res[[1]]$l_sop) || !is.null(rr$l_res[[1]]$l_fit$d_sop)
  d_sop_day <- d_sop_avg <- NULL
  if(has_post){
    l_sop <- lapply(seq_len(n_anlys), function(i){
      # results files from before l_sop was stored hold the draws instead
      if(!is.null(rr$l_res[[i]]$l_sop)) rr$l_res[[i]]$l_sop else {
        sim20_sop_smry(rr$l_res[[i]]$l_fit$d_sop, l_spec) }
    })
    d_sop_day <- rbindlist(lapply(seq_len(n_anlys), function(i){
      data.table(i_anlys = i, l_sop[[i]]$d_day)
    }))
    d_sop_avg <- rbindlist(lapply(seq_len(n_anlys), function(i){
      data.table(i_anlys = i, l_sop[[i]]$d_avg)
    }))
  }
  
  list(
    ix = ix,
    n_anlys = n_anlys,
    n_enrol = rr$n_enrol,
    has_post = has_post,
    d_enrol = d_enrol,
    d_alloc = d_alloc,
    d_base = d_base,
    d_obs_day = d_obs_day,
    d_obs_int = d_obs_int,
    d_dec = copy(rr$d_cum_dec),
    d_wgt = d_wgt,
    d_sop_day = d_sop_day,
    d_sop_avg = d_sop_avg,
    d_true_day = l_true$d_day,
    d_true_avg = l_true$d_avg,
    d_true_onset = l_true$d_onset
  )
}

# all of the summaries for the results of one simulation scenario
sim20_smry_all <- function(r, l_spec){
  list(
    l_spec = l_spec,
    dec_pr = sim20_smry_pr_dec(r, l_spec),
    l_dec_info = sim20_smry_dec_info(r, l_spec),
    l_trial = sim20_smry_trial(r, l_spec),
    # true differences in expected days in the symptom states
    d_true = sim20_true_effects(l_spec),
    l_example = sim20_smry_example(r, l_spec)
  )
}


sim20_load_res <- function(){
  
  f_list <- list.files(
    here::here("data/sim20-01"), pattern = "\\.qs2$", full.names = TRUE)
  
  scenario_files <- lapply(f_list, qs2::qs_read)
  
  scenario_names <- vapply(scenario_files, function(x) x$l_spec$desc, character(1))
  names(scenario_files) <- scenario_names
  
  # design and decision rules are common to the scenarios (checked below)
  l_spec1 <- scenario_files[[1]]$l_spec
  par1 <- l_spec1[[paste0(l_spec1$mod, "_par")]]
  
  l <- scenario_files[[1]]
  oc_by_scenario <- parallel::mclapply(scenario_files, function(l) {
    sim20_smry_all(l$r, l$l_spec)
  }, mc.cores = min(6, length(scenario_files)))
  
  names(oc_by_scenario)
  
  oc_by_scenario[[4]]$l_example$d_base
  
}

# Run loop -------
sim20_run <- function(){
  
  log_info(paste0(match.call()[[1]]))
  
  default_cfg <- F
  if(!default_cfg){
    # load sim specification
    f_spec <- here::here("./etc", args[2])
    l_spec <- config::get(file = f_spec)
    stopifnot("Config is null" = !is.null(l_spec))
    l_spec <- sim20_cfg_upd(l_spec)
  } else {
    l_spec <- sim20_cfg_default()
  }
  
  message("\n\n")
  message("====================")
  if(!default_cfg){
    message("Config           ", f_spec)
  } else {
    message("Config           sim20_cfg_default")
  }
  
  message("Desc             ", l_spec$desc)
  message("Sims             ", l_spec$n_sim)
  message("MCMC type        ", l_spec$mcmc_type)
  message("Batches          ", paste0(l_spec$n_batch, collapse = ", "))
  message("pr_mis           ", paste0(l_spec$pr_mis, collapse = ", "))
  message("b_trt_dis        ", paste0(l_spec$m_2_par$b_abx, collapse = ", "))
  message("b_trt_dis        ", paste0(l_spec$m_2_par$b_trt_def, collapse = ", "))
  message("b_trt_dis        ", paste0(l_spec$m_2_par$b_trt_dis, collapse = ", "))
  
  message("====================")
  message("\n\n")
  
  
  # str(l_spec)
  dir.create(l_spec$mc_out_dir, showWarnings = FALSE, recursive = TRUE)
  l_spec$return_posterior = F  ; e = NULL; ix <- 1
  log_info("Starting simulation")
  
  l_trt_status = sim20_trt_init()
  fn_decision = sim20_dec
  fn_data = sim20_stan_data
  fn_stanfit = sim20_fit
  
  RNGkind("L'Ecuyer-CMRG"); set.seed(l_spec$seed)
  message("Running main loop")
  r <- pbapply::pblapply(
    X=1:l_spec$n_sim, cl = l_spec$mc_cores, FUN=function(ix) {
      
      log_info("Simulation ", ix);
      l_spec$ix_sim <- ix
      
      if(ix %in% l_spec$ex_trial_ix){ l_spec$return_posterior = T  
      } else { l_spec$return_posterior = F }
      
      ll <- tryCatch({
        sim20_run_trial(
          l_spec,
          l_trt_status
          # also takes
          # 1. function that kicks off analyses and returns revised 
          # domain allocations once decision threshold realised
          # 2. data generation and 
          # 3. model fitting
          # but just use defaults.
        )
      },
      error=function(e) {
        log_info("ERROR in MCLAPPLY LOOP (see terminal output):")
        message(" ERROR in MCLAPPLY LOOP " , e);
        log_info("Traceback (see terminal output):")
        message(traceback())
        stop(paste0("Stopping with error ", e))
      })
      
      ll
    })
  
  message("Finsihed main loop")
  log_info("Length of result set ", length(r))
  log_info("Sleep for 2 secs before processing")
  Sys.sleep(2)
  
  if(!default_cfg){
    
    message("Saving results")
    
    scen <- substr(basename(f_spec), 12, 13)
    fname <- paste0("sim20-", scen, "-", format(Sys.time(), "%Y%m%d-%H%M%S"), ".qs2")
    log_info("sim20_run: saving to file ", fname)
    
    qs2::qs_save(
      list(
        r = r,
        l_spec = l_spec, 
        l_trt_status = sim20_trt_init()
      ),
      file = here::here("data", "sim20", fname)
    )
    
  }
  message("Finshed sim")
  
}

sim20_run_none <- function(){
  log_info("sim20_run_none: Nothing doing here bud.")
}

sim20_main <- function(){
  funcname <- paste0(args[1], "()")
  log_info("Main, invoking ", funcname)
  eval(parse(text=funcname))
}



# set SIM20_SOURCE_ONLY=true to source the functions (e.g. in a report) 
# without kicking off a run
if(!interactive() && Sys.getenv("SIM20_SOURCE_ONLY") != "true"){
  sim20_main()
}




