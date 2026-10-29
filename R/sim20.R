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
  args[1] = "sim_05_run_none"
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


# Sys.setenv(SIM20_SOURCE_ONLY = T)
# don't compile the models when just sourcing the functions (e.g. in the 
# report) with SIM05_SOURCE_ONLY=true
if(Sys.getenv("SIM20_SOURCE_ONLY") != "true"){
  # m_1 <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(mod_1))
  # m_2 <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(mod_2))
  
  m_1 <- cmdstanr::cmdstan_model("stan/sim20-v01.stan")
  
  l_mod <- list()
  l_mod[["m_1"]] <- m_1
} else {
  l_mod <- list()
}

# Trial ---------
sim20_run_trial <- function(
    l_spec,
    # initial domain state (allocation wgts)
    l_trt_status = sim20_trt_status_init(),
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
    
    d_all_dgp <- rbind(d_all_dgp, l_dat$d_cohort)
    d_all_obs <- rbind(d_all_obs, l_dat$d_obs)
    
    # data.table passes by reference. If you do not copy you will end up with 
    # any column additions that were done to dd.
    l_res[[i]] <- fn_decision(
      dd = copy(d_all_obs), l_trt_status, l_spec, l_dec, fn_data, fn_stanfit
    )
    
    l_trt_status <- l_res[[i]]$l_trt_status_new
    l_dec       <- l_res[[i]]$l_dec_new
    
    d_cum_dec <- rbind(d_cum_dec, l_res[[i]]$d_dec)
    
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
  
  log_info("sim_05_run_trial: finished trial ", l_spec$ix_sim)
  
  list(
    d_all_dgp = d_all_dgp,
    d_all_obs = d_all_obs,
    d_cum_dec = d_cum_dec,
    
    # includes the domain state entering and after each analysis
    l_res = l_res,
    
    # final locked decisions and allocation weights
    l_dec = l_dec,
    l_trt_status = l_trt_status,
    
    n_enrol = n_enrol
  )
}

# Data -------

sim20_batch_orig <- function(
    l_spec,
    l_trt_status = sim20_trt_status_init()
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
    id  = rep(id_batch, each = l_spec$max_symptom_days),
    day = rep(l_spec$symptom_days, times = N_batch),
    trt = rep(trt_assig, each = l_spec$max_symptom_days),
    rand_day = rep(pt_rand_day, each = l_spec$max_symptom_days)
  )
  # enrolment time (day)
  d_btch[, t0 := l_spec$t0[id]]
  
  # symptom score over entire duration of exacerbation (we don't see all of these)
  score <- integer(nrow(d_btch))
  # initial states
  score[seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)] <-
    sample(l_spec$symptom_score, N_batch, replace = T, prob = l_mod_par$p_init)

  
  # linear predictor components
  abx_today <- numeric(length(score))
  
  eta <- numeric(length(score))
  eta[seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)] <- NA_real_
  par_prev <- numeric(length(score))
  par_prev[seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)] <- NA_real_
  par_time_pre_trt <- numeric(length(score))
  par_time_pre_trt[seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)] <- NA_real_
  par_time_post_trt <- numeric(length(score))
  par_time_post_trt[seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)] <- NA_real_
  par_trt_dis <- numeric(length(score))
  par_trt_dis[seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)] <- NA_real_
  par_trt_def <- numeric(length(score))
  par_trt_def[seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)] <- NA_real_
  par_prev_x_time <- numeric(length(score))
  par_prev_x_time[seq(1L, by = l_spec$max_symptom_days, length.out = N_batch)] <- NA_real_
  
  i <- 1
  
  for(i in seq_len(N_batch)) {
    
    total_abx_days <- 0
    abx_completed <- 0
    # accumulators for deferred group
    deferred_days <- 0
    
    first <- (i - 1L) * l_spec$max_symptom_days + 1L
    last  <- first + l_spec$max_symptom_days - 1L
    
    trt_i <- trt_assig[i]
    # cat("trt_i: ", trt_i, "\n")
    
    rand_day <- pt_rand_day[i]
    
    # temp
    r <- first + 1L
    
    for(r in (first + 1L):last) {
      
      prev <- score[r - 1L]
      # we deduct 1 from tt so that on day 2 there is only one unit
      # increment of the linear effect 
      tt   <- d_btch$day[r] - 1
      # how many days are we from rand?
      tt_day_from_rand <- pmax(d_btch$day[r] - rand_day, 0)
      
      if(trt_i == "soc"){
        
        abx_today[r] <- as.integer(
          # abx has been started
          tt_day_from_rand > 0 & 
            # abx is course is not yet finished
            !abx_completed)
        
        # post treatment time trend can quadratic
        beta_time_post_trt <- as.integer(abx_today[r] | abx_completed) * (
          l_mod_par$b_time_post_trt[1] * tt_day_from_rand + 
            l_mod_par$b_time_post_trt[2] * tt_day_from_rand^2
        )
        
        total_abx_days <- sum(abx_today[(first + 1L):last])
        abx_completed <- as.integer(total_abx_days >= 14)
        
      }
      
      b_trt_dis <- b_trt_def <- 0.0
      
      if(trt_i == "def"){
        
        # deferred until they have had at least 7 days of symptoms from onset
        # and have passed randomisation
        abx_today[r] <- as.integer(
          # abx trt has been assigned and could be active
          tt_day_from_rand > 0 & 
            # symptoms days from onset has passed the threshold days
            tt >= l_spec$strat_def_day & 
            # we have not already had a course of abx (no stop/start)
            !abx_completed)
        
        # cat("r: ", r, " tt ", tt, " rand_day ",rand_day , " abx_today[r] ", abx_today[r] ,  "\n") 
        
        # accumulator - every day we could have received abx as have been rand
        # but held off because there hadn't yet been the required number of days 
        # from onset to trigger the use of abx
        deferred_days <- deferred_days + as.integer(tt_day_from_rand > 0 & tt < l_spec$strat_def_day)
        days_on_trt <- as.integer(tt >= l_spec$strat_def_day) * pmax(tt_day_from_rand - deferred_days, 0)
        
        # we assume some deleterious impact of not starting treatment soon enough
        # and the effect impacts the early stages of recovery
        b_trt_def <- l_mod_par$b_trt_def  * deferred_days
        
        # cat("r: ", r, " deferred_days ", deferred_days, " b_trt_def ", b_trt_def     ,"\n") 
        
        # post treatment time trend can quadratic
        # for deferred it contributes only from when when abx was started
        beta_time_post_trt <- as.integer(abx_today[r] | abx_completed) * (
          l_mod_par$b_time_post_trt[1] * days_on_trt + 
            l_mod_par$b_time_post_trt[2] * days_on_trt^2
        )
        
        # cat("r: ", r, " days_on_trt ", days_on_trt, " beta_time_post_trt ", beta_time_post_trt     ,"\n") 
        
        total_abx_days <- sum(abx_today[(first + 1L):last])
        abx_completed <- as.integer(total_abx_days >= 14)
        
        # cat("r: ", r, " total_abx_days ", total_abx_days, " abx_completed ", abx_completed     ,"\n") 
      }
      
      if(trt_i == "dis"){
        
        # only assume pt recvs abx if tt_day_from_rand < 7 
        # abx_completed is used to keep the post trt time trend in place even
        # after the pt finishes trt
        abx_today[r] <- as.integer(
          # we have started abx treatment
          tt_day_from_rand > 0 &
            # total days of rand less than reduced abx course of 7 days
            tt_day_from_rand <= l_spec$strat_dis_day & 
            # the single abx course has not been completed yet (no stop/start)
            !abx_completed
        )
        
        # count of days after discontining 
        # e.g. 9 days after rand with discontinue at 7 days = 2 days since discontinued
        days_after_discon <- pmax(tt_day_from_rand - l_spec$strat_dis_day, 0)
        # once pt stops assume deterioration in their sym relative to soc
        b_trt_dis <- l_mod_par$b_trt_dis  * days_after_discon
        
        # post treatment time trend can quadratic
        beta_time_post_trt <- as.integer(abx_today[r] | abx_completed) * (
          l_mod_par$b_time_post_trt[1] * tt_day_from_rand + 
            l_mod_par$b_time_post_trt[2] * tt_day_from_rand^2
        )
        
        total_abx_days <- sum(abx_today[(first + 1L):last])
        # for discontinue, we assume abx completed if it runs for 7 days
        abx_completed <- as.integer(total_abx_days >= 7)
      }
      
      lp <-
        # no immediate shift associated with trt but rather 
        # progressive effect over time
        l_mod_par$b_prev[prev] +
        l_mod_par$b_time_pre_trt * tt +
        # this is the change in trajectory resulting from being put onto soc abx
        beta_time_post_trt +
        
        # treatment effects are progressive but cannot apply before rand
        b_trt_dis +
        b_trt_def +
        
        # permit non-homogeneous progression of trans matrices
        l_mod_par$b_prev_x_time[prev] * tt
      
      # cumulative prob
      p <- plogis(l_mod_par$alpha - lp)
      u <- runif(1)
      
      score[r] <-
        if (u < p[1]) { 1L
        } else if (u < p[2]) { 2L
        } else if (u < p[3]) { 3L
        } else if (u < p[4]) { 4L
        } else if (u < p[5]) { 5L
        } else if (u < p[6]) { 6L
        } else if (u < p[7]) { 7L
        } else if (u < p[8]) { 8L
        } else if (u < p[9]) { 9L
        } else if (u < p[10]) { 10L
        } else { 11L
        }
      
      eta[r] = lp
      par_prev[r] = l_mod_par$b_prev[prev]
      par_time_pre_trt[r] = l_mod_par$b_time_pre_trt * tt
      par_time_post_trt[r] = beta_time_post_trt
      par_trt_dis[r] = b_trt_dis
      par_trt_def[r] = b_trt_def
      par_prev_x_time[r] = l_mod_par$b_prev_x_time[prev] * tt
      
    }
  }
  
  d_btch[, batch := l_spec$batch]
  d_btch[, score := score]
  d_btch[, abx_today := abx_today]
  d_btch[, eta := eta]
  # 
  d_btch[, par_prev := par_prev]
  d_btch[, par_time_pre_trt := par_time_pre_trt]
  d_btch[, par_time_post_trt := par_time_post_trt]
  d_btch[, par_trt_dis := par_trt_dis]
  d_btch[, par_trt_def := par_trt_def]
  d_btch[, par_prev_x_time := par_prev_x_time]
  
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
  
  list(
    d_btch = d_btch,
    d_obs    = d_obs
  )
}


sim20_batch <- function(
    l_spec,
    l_trt_status = sim20_trt_status_init()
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
  # enrolment time (day)
  d_btch[, t0 := l_spec$t0[id]]
  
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
  par_prev <- na_first()
  par_time_pre_trt <- na_first()
  par_time_post_trt <- na_first()
  par_trt_dis <- na_first()
  par_trt_def <- na_first()
  par_prev_x_time <- na_first()
  
  i <- 1
  for(i in seq_len(N_batch)) {
    
    
    first <- (i - 1L) * l_spec$max_symptom_days + 1L
    last  <- first + l_spec$max_symptom_days - 1L
    rows  <- (first + 1L):last
    
    # abx use and the time/trt components of the lp do not depend on the 
    # state so are worked out for the patient up front
    sch <- sim20_batch_abx(
      rand_day = pt_rand_day[i], 
      trt = trt_assig[i], 
      l_spec, 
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
  
  d_btch[, batch := l_spec$batch]
  d_btch[, score := score]
  d_btch[, abx_today := abx_today]
  
  d_btch[, eta := eta]
  d_btch[, par_prev := par_prev]
  d_btch[, par_time_pre_trt := par_time_pre_trt]
  d_btch[, par_time_post_trt := par_time_post_trt]
  d_btch[, par_trt_dis := par_trt_dis]
  d_btch[, par_trt_def := par_trt_def]
  d_btch[, par_prev_x_time := par_prev_x_time]
  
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
  
  list(
    d_btch = d_btch,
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
  
  
  if(is.null(b_trt_dis)){
    b_trt_def <- l_mod_par$b_trt_def
  }
  if(is.null(b_trt_dis)){
    b_trt_dis <- l_mod_par$b_trt_dis
  }
  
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
        l_mod_par$b_time_post_trt[1] * tt_day_from_rand +
          l_mod_par$b_time_post_trt[2] * tt_day_from_rand^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 14)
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
        l_mod_par$b_time_post_trt[1] * days_on_trt +
          l_mod_par$b_time_post_trt[2] * days_on_trt^2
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
        l_mod_par$b_time_post_trt[1] * tt_day_from_rand +
          l_mod_par$b_time_post_trt[2] * tt_day_from_rand^2
      )
      total_abx_days <- sum(abx_today[1:j])
      # for discontinue, we assume abx completed if it runs for 7 days
      abx_completed  <- as.integer(total_abx_days >= 7)
    }
    
    pre[j]  <- l_mod_par$b_time_pre_trt * tt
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
  
  tb_2 <- splines::ns(d_grid$day, df = l_mod_par$df_time, Boundary.knots = range(d_grid$day))
  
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
  
  l_mod <- list(
    ld = ld,
    # need to save these out for post processing...
    knots = knots,
    bndry_knots = bndry_knots,
    d_grid = d_grid
  )
  l_mod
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
    l_smry = list(
      d_sop_smry = l_fit$d_sop_smry,
      d_dur_smry = l_fit$d_dur_smry,
      d_con_smry = l_fit$d_contr_smry
    ),
    # only keep the full posterior for the example trials
    l_fit = if(isTRUE(l_spec$return_posterior)) {
      l_fit[c("f_1", "d_sop", "d_dur", "d_contr", "spline_spec")] } else { NULL }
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
sim20_trt_status_init <- function() {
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
    l_trt_status = sim20_trt_status_init()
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
      data = l_stan$ld, mode = f_1_optim, draws = 2000, refresh = 0)
    
  } else {
    stop("mcmc_type not available: ", l_spec$mcmc_type, 
         " (sim20_fit_gam is not wired in)")
  }
  

  
  # probability of having each score by day
  d_sop <- sim20_post_sop(f_1, l_stan, l_spec)
  d_sop_smry <- d_sop[, .(
    mu = mean(prob),
    sd = sd(prob),
    q_025 = quantile(prob, 0.025, names = FALSE),
    q_975 = quantile(prob, 0.975, names = FALSE)
  ), keyby = .(day, trt, score)]
  
  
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
  d_dur <- d_sop[day > 0, .(dur = sum(prob)), keyby = .(trt, ix_draw, score)]
  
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
    score >= l_spec$symptom_dec_scores, .(dur = sum(dur)), keyby = .(trt, ix_draw)]
  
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

# Day-by-day transition-matrix starting from p_init at the onset of symptoms
sim20_trans_matrix <- function(
    rand_day, trt, l_spec, 
    b_trt_def,
    b_trt_dis
) {
  
  l_mod_par <- l_spec[[paste0(l_spec$mod, "_par")]]
  K <- length(l_mod_par$p_init)
  day_seq <- 2:l_spec$max_symptom_days
  offsets <- sim20_batch_abx(
    rand_day, trt, l_spec, day_seq, 
    b_trt_def, b_trt_dis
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
  # max_symptom_days x K: row r = P(state) at day_of_sympt = r
  p   
}

# Expected days per category, avg over the rand_day scenarios 
# Averages equally over rand_days (matches sample(l_spec$rand_days,...)
# being an unweighted draw). Sums over the FULL daily grid (day 0-27),
# not just the sparsely observed obs_days - true expected duration is a
# property of the underlying daily process, matching the
# fitted-model comparison sums over every day 0-27, not the 10 observed
# days per patient.
sim20_expected_dur <- function(
    trt, l_spec, 
    b_trt_dis, b_trt_def
) {
  # days post symptoms on which rand can occur
  rand_days <- l_spec$rand_days
  # rand_day <- 4
  durs <- sapply(rand_days, function(rand_day) {
    # compute transition matrix assume current randomisation day
    p <- sim20_trans_matrix(rand_day, trt, l_spec, b_trt_dis, b_trt_def)
    # 28 x K, day 0..27
    obs_window <- p[rand_day:(rand_day + 28), , drop = FALSE]   
    
    # duration in each category assuming rand on this day
    colSums(obs_window)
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
sim20_calibrate_trt <- function(
    l_spec, 
    target_delta = 1,
    # root range
    interval = c(-1, 1)
) {
  
  # never apply to soc
  trt <- "soc" 
  b_trt_def <- 0
  b_trt_dis <- 0
  interval <- c(-2, 2)
  # average duration in each state over post rand follow up period
  dur_soc <- sim20_expected_dur("soc", l_spec, b_trt_def  = 0, b_trt_dis = 0)   
  
  f_def <- function(b_trt) {
    dur <- sim20_expected_dur(trt = "def", l_spec, b_trt_def = b_trt, b_trt_dis = 0)
    # rtn zero when hit target
    sum(dur[l_spec$symptom_dec_scores]) - sum(dur_soc[l_spec$symptom_dec_scores]) - target_delta
  }
  f_dis <- function(b_trt) {
    dur <- sim20_expected_dur(trt = "dis", l_spec, b_trt_def = 0, b_trt_dis = b_trt)
    # rtn zero when hit target
    sum(dur[l_spec$symptom_dec_scores]) - sum(dur_soc[l_spec$symptom_dec_scores]) - target_delta
  }
  
  b_trt_def_star <- uniroot(f_def, interval = interval)$root
  b_trt_dis_star <- uniroot(f_dis, interval = interval)$root
  
  
  l_cal <- list(
    b_trt_dis = b_trt_dis_star,
    b_trt_def = b_trt_def_star,
    dur_soc   = dur_soc,
    dur_dis   = sim_19_expected_dur("dis", l_spec, 0, b_trt_dis_star),
    dur_def   = sim_19_expected_dur("def", l_spec, b_trt_def_star, 0)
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

sim20_cfg_default <- function(n_sim = 50){
  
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
    # "hmc" or "laplace" (laplace is really inaccurate but quick for just testing func)
    mcmc_type = "laplace", 
    mcmc_re_draws = 200, 
    
    mod = "m_1",
    
    # example trials
    n_ex = 4,
    # enrolment
    n_batch =  c(400, 100, 100),
    
    pt_per_day =  1.2,
    ramp_up_days =  60,
    
    followup = 720,
    followup_dec = 720,
    
    symptom_days = 1:34,
    rand_days = 4:6,
    
    symptom_score = 1:11,
    
    # 3-10 on the original scale (4-11 here)
    symptom_dec_scores = 4:11,
    
    obs_days =  seq(0, 27, by = 3),
    
    strat_dis_day = 7,
    strat_def_day = 7,
    
    dec_delta_ni = 1,
    dec_thresh_ni = 0.98,
    dec_thresh_fut = 0.65,
    
    stop_when_resolved = TRUE
    
  )
  # maximum day of follow up from actual start of symptoms (not randomisation)
  l_spec$max_symptom_days <- max(l_spec$symptom_days)
  
  l_spec[["m_1_par"]] <- list(
    
    p_init =  c(
      0.001, 0.001, 0.001, 
      0.05, 0.05, 0.09, 
      0.15, 0.3, 0.35, 
      0.004, 0.003),
    
    b_prev = c(
      0, 0, 0, 0.1, 
      0.1, 0.1, 0.2, 
      0.2, 0.2, 0.3, 
      0.3
      ),
    
    b_time_pre_trt = 0.05,
    b_time_post_trt = c(-0.350, 0.001),
    
    b_trt_dis = 0,
    b_trt_def = 0,
    
    b_prev_x_time = c(
      0, 0, 0, 
      0, 0, 0, 
      0, 0, 0, 
      0, 0
      ),
    
    # spline setup
    df_time = 4
  )
  
  l_spec$m_1_par$alpha <- qlogis(
    cumsum(l_spec$m_1_par$p_init))[-length(l_spec$m_1_par$p_init)]
  
  # enrolment times, redrawn for each trial in sim_05_run_trial. kept here 
  # for the examples that call the batch functions directly
  l_spec$t0 <- sim20_enrol_time(
    sum(l_spec$n_batch), 
    lambda_max = l_spec$pt_per_day, 
    ramp_up_period = l_spec$ramp_up_days)
  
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
  
  l_spec
}

# Examples --------

# demo of main function calls
sim20_ex_1 <- function(){
  
  # matching up dgp with occ probs
  l_spec <- sim20_cfg_default()
  l_spec$mod = "m_1"
  l_spec$is <- 1
  l_spec$ie <- l_spec$is + l_spec$n_batch[1] - 1
  l_spec$batch <- 1
  l_trt_status = sim20_trt_status_init()
  
  # data generation
  l_dat <- sim20_batch(l_spec, l_trt_status)
  l_dat$d_btch
  l_dat$d_obs
  
  # model data
  l_stan <- sim20_stan_data(dd = l_dat$d_obs, l_spec, l_trt_status)
  str(l_stan)
  
  # model fit
  l_fit <- sim20_fit(
    dd = l_dat$d_obs,
    fn_data = sim20_stan_data,
    l_spec, l_trt_status
    )
  l_fit$d_pred_l
  d_fig <- l_fit$d_pred_l[, .(mu = mean(prob)), keyby = .(trt, day, score)]
  d_fig[, score := factor(score)]
  ggplot(d_fig, aes(x = day, y = mu, col = score)) +
    geom_line(lwd = 0.4) + 
    facet_wrap(trt ~ .)
  
  # decision
  
  
}

# Run loop -------
sim20_run <- function(){
  
  log_info(paste0(match.call()[[1]]))
  
  default_cfg <- T
  if(!default_cfg){
    # load sim specification
    f_spec <- here::here("./etc", args[2])
    l_spec <- config::get(file = f_spec)
    stopifnot("Config is null" = !is.null(l_spec))
    l_spec <- sim20_update_cfg(l_spec)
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
  message("b_trt_dis        ", paste0(l_spec$m_1_par$b_trt_dis, collapse = ", "))
  message("b_trt_def        ", paste0(l_spec$m_1_par$b_trt_def, collapse = ", "))
  message("b_time_pre_trt   ", paste0(l_spec$m_1_par$b_time_pre_trt, collapse = ", "))
  message("b_time_post_trt  ", paste0(l_spec$m_1_par$b_time_post_trt, collapse = ", "))
  message("====================")
  message("\n\n")
  
  
  # str(l_spec)
  dir.create(l_spec$mc_out_dir, showWarnings = FALSE, recursive = TRUE)
  l_spec$return_posterior = F  ; e = NULL; ix <- 1
  log_info("Starting simulation")
  
  l_trt_status = sim20_trt_status_init()
  fn_decision = sim20_dec
  fn_data = sim20_stan_data
  fn_stanfit = sim20_fit
  
  RNGkind("L'Ecuyer-CMRG"); set.seed(l_spec$seed)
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
  
  
  log_info("Length of result set ", length(r))
  log_info("Sleep for 2 secs before processing")
  Sys.sleep(2)
  
  scen <- substr(basename(f_spec), 13, 14)
  fname <- paste0("sim20-", scen, "-", format(Sys.time(), "%Y%m%d-%H%M%S"), ".qs2")
  log_info("sim20_run: saving to file ", fname)
  
  
  qs2::qs_save(
    list(
      r = r,
      l_spec = l_spec, 
      l_dom_state0 = sim20_trt_status_init(),
      model = l_mod[[l_spec$mod]]$print()
    ),
    file = here::here("data", "sim20", fname)
  )
  
}

sim20_run_none <- function(){
  log_info("sim20_run_none: Nothing doing here bud.")
}

sim20_main <- function(){
  funcname <- paste0(args[1], "()")
  log_info("Main, invoking ", funcname)
  eval(parse(text=funcname))
}



# set SIM05_SOURCE_ONLY=true to source the functions (e.g. in a report) 
# without kicking off a run
if(!interactive() && Sys.getenv("SIM05_SOURCE_ONLY") != "true"){
  sim20_main()
}




