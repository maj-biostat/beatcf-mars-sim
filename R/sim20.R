# up to model fit, just got 
# sim20_ex_1 working laplace takes about 15 secs to fit.
# next is to work through the decisions analogous to the way it is done in chilli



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
    fn_decision = sim20_decision,
    # data processing function - put the row level data into a list format 
    # suitable for the stan model
    fn_data = sim20_stan_data,
    # fit the model and transform the posterior into the contrasts we need
    fn_stanfit = sim20_stan_fit
){
  
  log_info("sim20_run_trial: starting trial ", l_spec$ix_sim)
  
  # accrued data
  d_all_dgp <- data.table()
  d_all_obs <- data.table()
  
  # one row per contrast per analysis
  d_cum_dec <- data.table()
  
  l_res <- vector("list", length(l_spec$n_batch))
  
  # patients enrolled to date
  n_enrol <- 0L
  i <- batch <- 1
  
  for (i in seq_along(l_spec$n_batch)) {
    
    # patient index range for this batch
    l_spec$ix_batch <- i
    l_spec$is <- n_enrol + 1L
    l_spec$ie <- n_enrol + l_spec$n_batch[i]
    n_enrol   <- l_spec$ie
    
    l_dat <- sim20_batch(l_spec, l_trt_status = l_trt_status)
    
    d_all_dgp <- rbind(d_all_dgp, l_dat$d_cohort)
    d_all_obs <- rbind(d_all_obs, l_dat$d_obs)
    
    # analysis after cohort i. 
    l_dec <- fn_decision(
      dd = d_all_obs, l_trt_status, l_spec, fn_data, fn_stanfit
    )
    
    
    
  }
  
  # drop any analyses we did not get to
  list(
    d_all_dgp = d_all_dgp,
    d_all_obs = d_all_obs,
    l_res = l_res
  )
}

# Data -------

sim20_batch <- function(
    l_spec,
    l_trt_status = sim_05_domain_state_open()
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
  
  d_btch[, batch := l_spec$ix_batch]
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


sim20_decision <- function(
    dd, 
    l_trt_status, 
    l_spec,
    l_dec, 
    fn_data = sim20_stan_data,
    fn_stanfit = sim20_stan_fit
){
  
  # fit model and extract relevant contrasts
  l_fit <- fn_stanfit(
    dd, fn_data, l_spec, l_trt_status
  )
  
  # for each of the contrasts:
  # mod/sev days compression minus soc  
  # mod/sev days cs minus soc  
  # mod/sev days ns minus soc  
  # mod/sev days ns minus cs  
  # work out the summary statistics including the prob superiority and 
  # prob futility/inferiority...
  d_smry <- sim_05_contrast_smry(d_contrast = l_fit$d_contrast, l_spec)
  # next we evaluate the posterior probs against the sup/fut/inf decision margins 
  # and thresholds. each comparison has to be set up separately because the
  # domains are a bit different...
  l_upd <- sim_05_dec_update(d_smry, l_dec, l_spec, batch)
  
  # allocation weights for the next batch
  l_dom_state_new <- sim_05_domain_state_update(
    l_upd$l_dec, l_dom_state_open = sim_05_domain_state_open())
  
  d_dec <- copy(d_smry)
  d_dec[, `:=`(
    i_anlys = batch,
    n_pt = uniqueN(d_cum_dat$id),
    evaluated = unname(l_upd$evaluated[contrast]),
    dec = unname(l_upd$l_dec$dec[contrast]),
    i_dec = unname(l_upd$l_dec$i_anlys[contrast])
  )]
  # TRUE if the decision was made at this analysis (as opposed to carried over)
  d_dec[, dec_now := !is.na(i_dec) & i_dec == i_anlys]
  setcolorder(d_dec, c("i_anlys", "n_pt", "contrast"))
  
  list(
    l_dom_state_in = l_trt_status,
    l_dom_state_new = l_dom_state_new,
    l_dec_new = l_upd$l_dec,
    d_dec = d_dec,
    # posterior summaries at this analysis for every trial (for reporting on 
    # recovered effects): direct parameters and durations in pain states
    l_smry = list(
      d_par_smry = l_fit$d_par_smry,
      d_dur_smry = l_fit$d_dur_smry
    ),
    # only keep the full posterior for the example trials
    l_fit = if(isTRUE(l_spec$return_posterior)) {
      l_fit[c("f_1", "d_contrast", "d_dur_w", "d_sop_smry")] } else { NULL }
  )
  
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


# Fit and post proc ----

sim20_stan_fit <- function(
    dd,
    fn_data = sim20_stan_data, 
    l_spec,
    l_trt_status
){
  
  l_stan <- fn_data(dd, l_spec, l_trt_status)
  
  foutname <- paste0(
    format(Sys.time(), format = "%Y%m%d%H%M%S"), 
    "-sim-", l_spec$ix_sim, 
    "-intrm-", l_spec$ix_batch)
  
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
         " (sim20_stan_fit_gam is not wired in)")
  }
  
  # probability of having each score by day
  d_pred_l <- sim20_post_score(f_1, l_stan, l_spec)
  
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



# posterior draws of the probability of each score on each day/regimen in the
# prediction grid -> probability of each symptom state. Returns one row per
# draw, grid point and state.
sim20_post_score <- function(f_1, l_stan, l_spec){
  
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


# Util --------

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

sim20_default_cfg <- function(n_sim = 50){
  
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
    
    obs_days =  seq(0, 27, by = 3),
    
    strat_dis_day = 7,
    strat_def_day = 7,
    
    dec_delta_ni = 1,
    dec_thresh_ni = 0.98,
    dec_thresh_fut = 0.65
    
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
  l_spec <- sim20_default_cfg()
  l_spec$mod = "m_1"
  l_spec$is <- 1
  l_spec$ie <- l_spec$is + l_spec$n_batch[1] - 1
  l_spec$ix_batch <- 1
  l_trt_status = sim20_trt_status_init()
  
  # data generation
  l_dat <- sim20_batch(l_spec, l_trt_status)
  l_dat$d_btch
  l_dat$d_obs
  
  # model data
  l_stan <- sim20_stan_data(dd = l_dat$d_obs, l_spec, l_trt_status)
  str(l_stan)
  
  # model fit
  l_fit <- sim20_stan_fit(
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
    l_spec <- sim20_default_cfg()
  }
  
  message("\n\n")
  message("====================")
  message("Config           ", f_spec)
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




