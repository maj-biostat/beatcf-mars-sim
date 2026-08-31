

# source dependencies
toks <- unlist(data.table::tstrsplit(getwd(), "/")) 
if(toks[length(toks)] == "beatcf-mars-sim"){
  prefix_cfg <- "./etc/sim19/"
  prefix_stan <- "./stan"
  prefix_fig <- "./fig"
  prefix_data <- "./data"
  prefix_r <- "./R"
} else {
  prefix_cfg <- "../etc/sim19/"
  prefix_stan <- "../stan"
  prefix_fig <- "../fig"
  prefix_data <- "../data"
  prefix_r <- "../R"
}

source(paste0(prefix_r, '/libs.R'))
source(paste0(prefix_r, '/init.R'))
source(paste0(prefix_r, '/util.R'))




sim19_cohort <- function(l_spec){
  
  id_cohort <- l_spec$is:l_spec$ie
  N_cohort  <- length(id_cohort)
  n_day     <- l_spec$max_day
  
  # trt assignment
  trt_subj <- sample(l_spec$trt_lab[l_spec$trt_active], N_cohort, replace = T)
  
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
  
  # work directly on vectors
  score <- integer(nrow(d_cohort))
  # initial states
  score[seq(1L, by = n_day, length.out = N_cohort)] <-
    sample(l_spec$score, N_cohort, replace = T, prob = l_spec$p_init)
  
  # cache coefficients
  b_time_pre_trt        <- l_spec$b_time_pre_trt
  b_prev       <- l_spec$b_prev
  b_prev_x_time  <- l_spec$b_prev_x_time
  alpha       <- l_spec$alpha
  
  # linear predictor components
  abx_today <- numeric(length(score))
  
  eta <- numeric(length(score))
  eta[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_prev <- numeric(length(score))
  par_prev[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_time_pre_trt <- numeric(length(score))
  par_time_pre_trt[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_time_post_trt <- numeric(length(score))
  par_time_post_trt[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_trt_dis <- numeric(length(score))
  par_trt_dis[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_trt_def <- numeric(length(score))
  par_trt_def[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_prev_x_time <- numeric(length(score))
  par_prev_x_time[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_

  i <- 1
  
  for(i in seq_len(N_cohort)) {
    
    total_abx_days <- 0
    abx_completed <- 0
    # accumulators for deferred group
    deferred_days <- 0
    
    first <- (i - 1L) * n_day + 1L
    last  <- first + n_day - 1L
    
    trt_i <- trt_subj[i]
    # cat("trt_i: ", trt_i, "\n")
    
    rand_day <- pt_rand_day[i]
    
    # temp
    r <- first + 1L
    
    for(r in (first + 1L):last) {
      
      prev <- score[r - 1L]
      # we deduct 1 from tt so that on day 2 there is only one unit
      # increment of the linear effect 
      tt   <- d_cohort$day[r] - 1
      # how many days are we from rand?
      tt_day_from_rand <- pmax(d_cohort$day[r] - rand_day, 0)
    
      if(trt_i == "soc"){
        
        abx_today[r] <- as.integer(
          # abx has been started
          tt_day_from_rand > 0 & 
            # abx is course is not yet finished
            !abx_completed)
        
        # post treatment time trend can quadratic
        beta_time_post_trt <- as.integer(abx_today[r] | abx_completed) * (
          l_spec$b_time_post_trt[1] * tt_day_from_rand + 
            l_spec$b_time_post_trt[2] * tt_day_from_rand^2
        )
        
        total_abx_days <- sum(abx_today[(first + 1L):last])
        abx_completed <- as.integer(total_abx_days >= 14)
        
      }
      
      b_trt_dis <- b_trt_def <- 0.0
      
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
        b_trt_dis <- l_spec$b_trt_dis  * days_after_discon
        
        # post treatment time trend can quadratic
        beta_time_post_trt <- as.integer(abx_today[r] | abx_completed) * (
          l_spec$b_time_post_trt[1] * tt_day_from_rand + 
            l_spec$b_time_post_trt[2] * tt_day_from_rand^2
        )
        
        total_abx_days <- sum(abx_today[(first + 1L):last])
        # for discontinue, we assume abx completed if it runs for 7 days
        abx_completed <- as.integer(total_abx_days >= 7)
      }
      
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
        b_trt_def <- l_spec$b_trt_def  * deferred_days
        
        # cat("r: ", r, " deferred_days ", deferred_days, " b_trt_def ", b_trt_def     ,"\n") 
        
        # post treatment time trend can quadratic
        # for deferred it contributes only from when when abx was started
        beta_time_post_trt <- as.integer(abx_today[r] | abx_completed) * (
          l_spec$b_time_post_trt[1] * days_on_trt + 
            l_spec$b_time_post_trt[2] * days_on_trt^2
        )
        
        # cat("r: ", r, " days_on_trt ", days_on_trt, " beta_time_post_trt ", beta_time_post_trt     ,"\n") 
        
        total_abx_days <- sum(abx_today[(first + 1L):last])
        abx_completed <- as.integer(total_abx_days >= 14)
        
        # cat("r: ", r, " total_abx_days ", total_abx_days, " abx_completed ", abx_completed     ,"\n") 
      }
      
      
      lp <-
        # no immediate shift associated with trt but rather 
        # progressive effect over time
        l_spec$b_prev[prev] +
        l_spec$b_time_pre_trt * tt +
        # this is the change in trajectory resulting from being put onto soc abx
        beta_time_post_trt +
        
        # treatment effects are progressive but cannot apply before rand
        b_trt_dis +
        b_trt_def +
        
        # permit non-homogeneous progression of trans matrices
        l_spec$b_prev_x_time[prev] * tt
        
      p <- numeric(length(l_spec$p_init)-1)
      p[1] <- plogis(alpha[1] - lp)
      p[2] <- plogis(alpha[2] - lp)
      p[3] <- plogis(alpha[3] - lp)
      p[4] <- plogis(alpha[4] - lp)
      p[5] <- plogis(alpha[5] - lp)
      p[6] <- plogis(alpha[6] - lp)
      p[7] <- plogis(alpha[7] - lp)
      p[8] <- plogis(alpha[8] - lp)
      p[9] <- plogis(alpha[9] - lp)
      p[10] <- plogis(alpha[10] - lp)
      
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
      par_prev[r] = l_spec$b_prev[prev]
      par_time_pre_trt[r] = l_spec$b_time_pre_trt * tt
      par_time_post_trt[r] = beta_time_post_trt
      par_trt_dis[r] = b_trt_dis
      par_trt_def[r] = b_trt_def
      par_prev_x_time[r] = l_spec$b_prev_x_time[prev] * tt
      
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
  
  # View(d_cohort)
  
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


sim19_stan_data <- function(dd, l_spec){
  
  dd[, trt := factor( trt, levels = l_spec$trt_lab )] 
  
  # is it reasonable to assume that all states are represented or is this 
  # going to cause me grief...? probably
  K <- length(l_spec$score)
  dd[, y := match(score, l_spec$score)]
  
  # basic - might be more refined with actual analysis
  tb_1 <- ns(dd$day, df = l_spec$df_time, Boundary.knots = range(dd$day))
  
  knots <- attr(tb_1, "knots")
  bndry_knots <- attr(tb_1, "Boundary.knots")
  
  dis_ind <- as.numeric(dd$trt == "dis")
  def_ind <- as.numeric(dd$trt == "def")
  
  X_time <- tb_1
  # zero rows for non-dis observations
  X_dis  <- tb_1 * dis_ind   
  # zero rows for non-def observations
  X_def  <- tb_1 * def_ind   
  
  colnames(X_time) <- paste0("time_b", seq_len(l_spec$df_time))
  colnames(X_dis)  <- paste0("dis_x_time_b", seq_len(l_spec$df_time))
  colnames(X_def)  <- paste0("def_x_time_b", seq_len(l_spec$df_time))
  
  X <- cbind(X_time, X_dis, X_def)
  
  # only want to predict for the unique trt and day (not for every person)
  # we deal with the random effect by mcmc approx
  d_grid <- CJ(
    day = seq(0, max(dd$day), by = 1),
    trt = l_spec$trt_lab
  )
  
  tb_2 <- ns(d_grid$day, df = l_spec$df_time, Boundary.knots = range(d_grid$day))
  
  # same again but using tb_2 and grid
  dis_ind <- as.numeric(d_grid$trt == "dis")
  def_ind <- as.numeric(d_grid$trt == "def")
  X_time <- tb_2
  X_dis  <- tb_2 * dis_ind   
  X_def  <- tb_2 * def_ind   
  colnames(X_time) <- paste0("time_b", seq_len(l_spec$df_time))
  colnames(X_dis)  <- paste0("dis_x_time_b", seq_len(l_spec$df_time))
  colnames(X_def)  <- paste0("def_x_time_b", seq_len(l_spec$df_time))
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



sim19_transition_matrix <- function(day, trt, rand_day, l_spec)
{
  
  # prob from and to stats
  P <- matrix(0,length(l_spec$p_init), length(l_spec$p_init))
  p <- numeric(length(l_spec$p_init))
  
  for(prev in l_spec$symptom_score){
      
    tt <- day - 1
    tt_day_from_rand <- pmax(day - rand_day, 0)

    # enables strengthening/weakening effect over time
    beta_time_post_trt <- l_spec$b_time_post_trt[1] * tt_day_from_rand + 
      l_spec$b_time_post_trt[2] * tt_day_from_rand^2
    
    lp <-
      # no immediate shift associated with trt but rather 
      # incremental effect over time
      l_spec$b_prev[prev] +
      # time effects which persist in absence of trt, e.g. 
      # if we don't give abx then people, on avg, will tend
      # to get worse over the follow up period
      l_spec$b_time_pre_trt * tt +
      beta_time_post_trt 
    
    # +
      
      # trt x time interaction for discontinue only applies after rand day
      # and after 7 days have elapse
      # as.integer(trt == "dis" & prev <= 3 & tt_day_from_rand > 7) * l_spec$b_trt_dis  +
      
      # defer
      # as.integer(trt == "def" & prev <= 3 & tt > 7) * l_spec$b_trt_def  +
      
      
      # l_spec$b_prev_x_time[prev] * tt 
    
    p[1] <- plogis(l_spec$alpha[1] - lp)
    p[2] <- plogis(l_spec$alpha[2] - lp) - sum(p[1])
    p[3] <- plogis(l_spec$alpha[3] - lp) - sum(p[1:2])
    p[4] <- plogis(l_spec$alpha[4] - lp) - sum(p[1:3])
    p[5] <- plogis(l_spec$alpha[5] - lp) - sum(p[1:4])
    p[6] <- plogis(l_spec$alpha[6] - lp) - sum(p[1:5])
    p[7] <- plogis(l_spec$alpha[7] - lp) - sum(p[1:6])
    p[8] <- plogis(l_spec$alpha[8] - lp) - sum(p[1:7])
    p[9] <- plogis(l_spec$alpha[9] - lp) - sum(p[1:8])
    p[10] <- plogis(l_spec$alpha[10] - lp) - sum(p[1:9])
    p[11] <- 1 - sum(p[1:10])
    
    P[prev,] <- p
    
  }

  P
  
}


sim19_sop <- function(days = 1:28, rand_day = min(l_spec$rand_days), l_spec)
{
  
  # day 1 is first day of symptoms and we assume that the mix is per p_init
  stopifnot(days[1] == 1)
  
  out <- matrix(NA, length(days), length(l_spec$p_init))
  out[1,] <- l_spec$p_init
  d_sop <- data.table()
  
  for(trt in l_spec$trt_lab){
    # starting point
    pi <- l_spec$p_init
    
    for(i in 2:max(days)){
      
      day = days[i]
      Pt <- sim19_transition_matrix(day, trt, rand_day, l_spec)
      pi <- drop(pi %*% Pt)
      
      out[i,] <- pi
    }
    
    d_sop <- rbind(
      d_sop, 
      data.table(
        trt = trt,
        day = days,
        `1` = out[,1],
        `2` = out[,1],
        `3` = out[,1],
        `4` = out[,1],
        `5` = out[,1],
        `6` = out[,1],
        `7` = out[,1],
        `8` = out[,1],
        `9` = out[,1],
        `10` = out[,1],
        `11` = out[,1]
      )
    )
  }
  
  d_sop
  
}


sim19_update_cfg <- function(l_spec){
  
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
  l_spec$trt_active <- as.logical(l_spec$trt_active)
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
  
  # no real need to do this - already in a form that is ok
  # l_spec$b_time_post_trt <- unlist(l_spec$b_time_post_trt)
  # consider time effect of form ax^2 + bx + c
  l_spec$b_time_pre_trt <- unlist(l_spec$b_time_pre_trt)
  l_spec$b_time_post_trt <- unlist(l_spec$b_time_post_trt)
  
  # not applicable until on trt is randomised
  l_spec$b_trt_dis <- unlist(l_spec$b_trt_dis)
  l_spec$b_trt_def <- unlist(l_spec$b_trt_def)
  
  
  l_spec$b_prev_x_time <- unlist(l_spec$b_prev_x_time)
  
  l_spec$smry_pars <- c(
    "a", "b_prev", 
    "b_time", 
    "b_prev_x_time", 
    "b_trt_x_time")
  
  l_spec$full_pars <- c("a[1]", "a[2]",
                        "b_prev[1]", "b_prev[2]", "b_prev[3]",
                        "b_time", 
                        "b_prev_x_time[1]", "b_prev_x_time[2]", "b_prev_x_time[3]",
                        "b_trt_x_time[1]", "b_trt_x_time[2]", "b_trt_x_time[3]"
                        )
  
  l_spec$non_zero_pars <- c("a[1]", "a[2]",
                        "b_prev[2]", "b_prev[3]",
                        "b_time", 
                        "b_prev_x_time[2]", "b_prev_x_time[3]",
                        "b_trt_x_time[2]", "b_trt_x_time[3]"
                        )
  
  if(l_spec$nex > 0){
    l_spec$nex <- pmin(l_spec$nex, l_spec$nsim)
    l_spec$ex_trial_ix <- sort(sample(1:l_spec$nsim, size = l_spec$nex, replace = F))
    l_spec$ex_trial_ix[1] <- 1
  }
    
  # convert to the induced expected difference in sojourn times
  l_spec$delta_lab <- c("delta_dis", "delta_def")
  d_sop <- sim19_sop(days = l_spec$symptom_days, rand_day = min(l_spec$rand_days), l_spec)
  
  # d_tbl <- dcast(d_sop, day ~ trt, value.var = "none")
  # 
  # l_spec$dur_tru <- c( 
  #   d_tbl[day > 0, sum(soc)],
  #   d_tbl[day > 0, sum(dis)],
  #   d_tbl[day > 0, sum(def)]
  # )
  # names(l_spec$dur_tru) <- l_spec$trt_lab
  # 
  # l_spec$delta_dur_tru <- c( 
  #   d_tbl[day > 0, sum(dis - soc)],
  #   d_tbl[day > 0, sum(def - soc)]
  # )
  # names(l_spec$delta_dur_tru) <- l_spec$delta_lab
   
  l_spec
}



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
  
  list(
    d_tbl_1 = d_tbl_1,
    d_tbl_2 = d_tbl_2
  )
}

sim19_plot_sample <- function(d, l_spec, include_rand_line = F){
  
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


sim19_ex_fig <- function(){
  
  source("R/libs.R")
  source("R/init.R")
  source("R/util.R")
  
  # CFG
  f_cfgsc <- file.path("./etc/sim19/cfg-sim19-v01.yml")
  l_spec <- config::get(file = f_cfgsc)
  l_spec <- sim19_update_cfg(l_spec)
  l_spec$N_pt <- c(4000)
  l_spec$t_0 <- seq_along(1:sum(l_spec$N_pt)) 
  l_spec$is <- 1
  l_spec$ie <- sum(l_spec$N_pt)
  message("N: ", paste0(cumsum(l_spec$N_pt), collapse = ", "))
  
  # PLOT
  l_dat <- sim19_cohort(l_spec)
  # here the day is the day of symptoms from onset (some of which we do not see)
  sim19_plot_sample(l_dat$d_cohort, l_spec,  include_rand_line = T)
  sim19_plot_sample(l_dat$d_obs, l_spec,   include_rand_line = F)
  
}


sim19_ex_mod_mcmc <- function(){
  
  source("R/libs.R")
  source("R/init.R")
  source("R/util.R")
  # detach("package:config", unload = TRUE)
  
  # CFG
  f_cfgsc <- file.path("./etc/sim19/cfg-sim19-v01.yml")
  l_spec <- config::get(file = f_cfgsc)
  l_spec <- sim19_update_cfg(l_spec)
  l_spec$N_pt <- c(500)
  l_spec$t_0 <- seq_along(1:sum(l_spec$N_pt)) 
  l_spec$is <- 1
  l_spec$ie <- sum(l_spec$N_pt)
  message("N: ", paste0(cumsum(l_spec$N_pt), collapse = ", "))
  
  # MODEL 
  # standard model setup, nothing fancy
  m_1 <- cmdstanr::cmdstan_model("stan/sim19-v01.stan")
  # use the following to test out reduce sum
  # m_1 <- cmdstanr::cmdstan_model("stan/sim19-v04.stan", cpp_options = list(stan_threads = TRUE))
  
  # trying/failing to implemented embedded laplace approx
  # m_2 <- cmdstanr::cmdstan_model("stan/sim19-v02.stan")
  
  l_dat <- sim19_cohort(l_spec)
  # View(l_dat$d_obs)
  dd <- copy(l_dat$d_obs)
  l_mod <- sim19_stan_data(dd, l_spec)
  # only for reduce_sum
  # l_mod$ld$grainsize <- 1
  
  # options(mc.cores = 1)
  f_1 <- m_1$sample(
    l_mod$ld,
    iter_warmup = l_spec$mcmc_warmup, iter_sampling = l_spec$mcmc_iter,
    parallel_chains = l_spec$mcmc_chain, chains = l_spec$mcmc_chain,
    # threads_per_chain = 4, # for reduce_sum in v04
    refresh = 100, show_exceptions = F,
    max_treedepth = 11
  )
  f_1$summary(variables = c("b", "cuts", "sigma_u"))
  
  # laplace - cannot recover sigma to the point where we can get an adequate 
  # representation of p_state :(
  # f_2_optim <- m_1$optimize(data = l_mod$ld, jacobian = T)
  # f_2 <- m_1$laplace(data = l_mod$ld, mode = f_2_optim, draws = 2000, refresh = 0)
  # f_2$summary(variables = c("b", "cuts", "sigma_u"))
  
  # draws_1 <- f_1$draws(format = "matrix")
  # p_1 <- mcmc_hist(draws_1[, grep("^cuts\\[",      colnames(draws_1)), drop = FALSE]) 
  # mcmc_dens_overlay(draws_1, pars = "sigma_u")
  # mcmc_intervals(draws_1[, grep("^cuts\\[",      colnames(draws_1)), drop = FALSE]) 
  # mcmc_areas(draws, pars = c("alpha", "beta"))
  # mcmc_trace(draws, pars = "alpha", n_warmup = 1000)
  
  b_post <- f_1$draws(variables = c("b"), format = "matrix")
  c_post <- f_1$draws(variables = c("cuts"), format = "matrix")
  s_post <- f_1$draws(variables = c("sigma_u"), format = "matrix")
  # n_draws x (N_grid*K)
  p_post <- f_1$draws(variables = c("p_score"), format = "matrix")
  n_draws <- nrow(p_post)
  
  res <- vector("list", nrow(l_mod$d_grid))
  for (i in seq_len(nrow(l_mod$d_grid))) {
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
      day = l_mod$d_grid$day[i], trt = l_mod$d_grid$trt[i], ix_draw = seq_len(n_draws),
      state = rep(colnames(cat_p), each = n_draws), prob = as.vector(cat_p)
    )
  }
  d_pred_l <- rbindlist(res)
  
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
  p_1
  #
  
  # comparison across groups
  d_pred_w <- dcast(d_pred_l, ix_draw + day + state ~ trt, value.var = "prob")
  d_pred_w[, state := factor(state, levels = l_spec$state_lab)]
  d_pred_w[, delta_dis := dis - soc ]
  d_pred_w[, delta_def := def - soc]
  d_pred_smry_2 <- d_pred_w[, .(
    delta_dis = sum(delta_dis),
    delta_def = sum(delta_def)
  ), keyby = .(ix_draw, state)]
  d_pred_smry_2[, .(
    mu_delta_dis = mean(delta_dis),
    mu_delta_def = mean(delta_def)
  ), keyby = state]
  
}



# gam with spline and random effect
sim19_ex_mod_gam <- function(){
  
  source("R/libs.R")
  source("R/init.R")
  source("R/util.R")
  # detach("package:config", unload = TRUE)
  
  # CFG
  f_cfgsc <- file.path("./etc/sim19/cfg-sim19-v01.yml")
  l_spec <- config::get(file = f_cfgsc)
  l_spec <- update_sim19_cfg(l_spec)
  l_spec$N_pt <- c(500)
  l_spec$t_0 <- seq_along(1:sum(l_spec$N_pt)) 
  l_spec$is <- 1
  l_spec$ie <- sum(l_spec$N_pt)
  message("N: ", paste0(cumsum(l_spec$N_pt), collapse = ", "))
  
  l_dat <- sim19_cohort(l_spec)
  # View(l_dat$d_obs)
  l_mod <- sim19_stan_data(copy(l_dat$d_obs), l_spec)
  
  f_2 <- bam(
    y ~ trt + s(day, by = trt, bs = "cr", k = 4) + s(id, bs = "re"),
    family  = ocat(R = l_mod$ld$K),
    data    = l_dat$d_obs,
    method  = "fREML",
    discrete = TRUE
  )
  f_2
  
  # bootstrap over id
  n_draws <- 1000
  # includes smoothing-parameter
  Vb <- vcov(f_2, unconditional = TRUE)   
  # uncertainty correction
  coef_draws <- MASS::mvrnorm(n_draws, mu = coef(f_2), Sigma = Vb)
  
  day_grid <- seq(min(l_dat$d_obs$day), max(l_dat$d_obs$day), by = 1)
  trt_grid <- levels(l_dat$d_obs$trt)
  d_grid <- CJ(day = day_grid, trt = factor(trt_grid, levels = trt_grid), sorted = FALSE)
  d_grid[, id := factor(l_dat$d_obs$id[1], levels = sort(unique(l_dat$d_obs$id)))]  
  
  # zero out the random-effect contribution
  lp <- predict(
    f_2, newdata = d_grid, type = "lpmatrix",
    # think this was only necessary for previous versions of mgcv
    discrete = FALSE,
    exclude = "s(id)")   
  
  # n_grid x n_draws
  eta_draws <- lp %*% t(coef_draws)   
  
  cum_p_from_eta <- function(eta_vec, cuts) {
    K <- length(cuts) + 1
    cum <- sapply(cuts, function(cc) plogis(cc - eta_vec))
    cbind(0, cum, 1)
  }
  
  state_lab_map <- cut(
    l_spec$state_opts,
    breaks  = c(-Inf, 3, 6, 9, Inf),
    labels  = c("minimal", "mild", "mod", "sev")
  )
  # length K-1, first fixed at -1
  cuts_hat <- f_2$family$getTheta(TRUE)   
  
  res <- vector("list", nrow(d_grid))
  for (i in seq_len(nrow(d_grid))) {
    
    cum_p <- cum_p_from_eta(eta_draws[i, ], cuts_hat)
    state_p <- cum_p[, -1, drop = FALSE] - cum_p[, -(l_mod$ld$K + 1), drop = FALSE]
    # group up state probs into state_labs (minimla, mild, ...)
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
  
  d_pred_smry_1 <- d_pred_l[, .(
    mu  = mean(prob),
    q_025 = quantile(prob, 0.025),
    q_975 = quantile(prob, 0.975)
  ), by = .(day, trt, state_lab)]
  d_pred_smry_1[, state_lab := factor(state_lab, levels = c(l_spec$state_lab))]
  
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
    facet_wrap(~ state_lab) 
  p_1
  #
  
}

# marginal likelihood with bootstrap to account for repeat measure
# boot isnt stable enough because degenerate resamples occur over long 
# enough boot iterations. - no good.
sim19_ex_mod_polr <- function(){
  
  source("R/libs.R")
  source("R/init.R")
  source("R/util.R")
  # detach("package:config", unload = TRUE)
  
  # CFG
  f_cfgsc <- file.path("./etc/sim19/cfg-sim19-v01.yml")
  l_spec <- config::get(file = f_cfgsc)
  l_spec <- update_sim19_cfg(l_spec)
  l_spec$N_pt <- c(500)
  l_spec$t_0 <- seq_along(1:sum(l_spec$N_pt)) 
  l_spec$is <- 1
  l_spec$ie <- sum(l_spec$N_pt)
  message("N: ", paste0(cumsum(l_spec$N_pt), collapse = ", "))
  
  l_dat <- sim19_cohort(l_spec)
  # View(l_dat$d_obs)
  l_mod <- sim19_stan_data(l_dat$d_obs, l_spec)
  
  form <- factor(y) ~ time_b1 + time_b2 + time_b3 + time_b4 +
    dis_x_time_b1 + dis_x_time_b2 + dis_x_time_b3 + dis_x_time_b4 +
    def_x_time_b1 + def_x_time_b2 + def_x_time_b3 + def_x_time_b4
  
  K <- length(l_spec$p_init)
  id_levels <- unique(l_dat$d_obs$id)
  N_id <- length(id_levels)
  d_mod <- cbind(y = l_dat$d_obs$y, id = l_dat$d_obs$id, data.table(l_mod$ld$X))
  
  f_3 <- polr(form, data = d_mod, method = "logistic", Hess = FALSE)
  
  # block bootstrap iterations - is this quicker than mcmc?
  B <- 500   
  c_boots <- matrix(NA_real_, nrow = B, ncol = K - 1)
  # 4 spline df x 3 arms
  b_boots  <- matrix(NA_real_, nrow = B, ncol = 12)   
  converged   <- logical(B)
  
  for (b in seq_len(B)) {
    
    boot_ids <- sample(id_levels, size = N_id, replace = TRUE)
    
    # rbindlist keeps each sampled subject's full block of rows together -
    # this IS the block bootstrap; duplicate ids are fine since clm's
    # formula never references id, it only sees the stacked rows.
    d_boot <- rbindlist(lapply(boot_ids, function(i) d_mod[id == i]))
    
    f_b <- tryCatch(
      polr(form, data = d_boot, method = "logistic", Hess = FALSE),
      # non-convergence often surfaces as a warning
      error   = function(e) NULL,
      warning = function(w) NULL   
    )
    
    if (is.null(f_b)) {
      converged[b] <- FALSE
      next
    }
    
    converged[b]     <- TRUE
    # K-1 cutpoints
    c_boots[b, ] <- f_b$zeta   
    # 12 slope coefficients, same order as form
    b_boots[b, ]  <- f_b$coefficients
  }
  
  
}

sim19_ex_sim <- function(){
  
  ## SIM SUMMARY
  l_res <- qs::qread(file.path("data/sim19-03/sim19-v01-20260627-175948.qs"))
  l_spec_res <- l_res$l_spec
  d_par <- data.table()
  d_tmp <- copy(l_res$d_post_smry_1[par %in% l_spec_res$non_zero_pars])
  d_tmp[, mu := nafill(mu, type = "locf"), keyby = .(sim, par)]
  
  d_smry <- d_tmp[, .(
    mu = mean(mu),
    lo = quantile(mu, prob = 0.025),
    hi = quantile(mu, prob = 0.975)
  ), keyby = .(ic, par)]
  
  d_smry[, N := cumsum(l_spec_res$N_pt)[ic]]
  d_smry[, stat := sprintf("%.3f (%.3f, %.3f)", mu, lo, hi)]
  d_smry[, par := factor(par, levels = l_spec_res$non_zero_pars)]
  d_tbl <- dcast(d_smry, par ~ N, value.var = "stat")  
  d_tbl[, tru := c(l_spec_res$alpha, l_spec_res$b_trt[-1],  l_spec_res$b_prev[-1], 
                   l_spec_res$b_time_1, l_spec_res$b_time_2, 
                   l_spec_res$b_prev_x_time[-1],
                   l_spec_res$b_trt_x_time[-1]
  )]
  kableExtra::kbl(d_tbl, format = "simple", digits = 4)
}



sim19_cfg_to_dtb <- function(l_spec){
  
  d_l_spec <- data.table(
    item = c("p_init", "nsim", "mcmc_type", "N_pt", "pt_per_day", 
             "ramp_up_days", "followup", "followup_dec", "visit_days", 
             "alpha", "b_trt", "b_prev", "b_time_1", "b_time_2", 
             "b_trt_x_time", "b_prev_x_time", 
             "dec_delta_ni", "dec_thresh_ni", "dec_thresh_fut", 
             "dur_tru", "delta_dur_tru")
  )
  d_l_spec[item == "p_init", val := paste0(l_spec$p_init, collapse = ", ")]
  d_l_spec[item == "nsim", val := paste0(l_spec$nsim, collapse = ", ")]
  d_l_spec[item == "mcmc_type", val := paste0(l_spec$mcmc_type, collapse = ", ")]
  d_l_spec[item == "N_pt", val := paste0(l_spec$N_pt, collapse = ", ")]
  d_l_spec[item == "pt_per_day", val := paste0(l_spec$pt_per_day, collapse = ", ")]
  d_l_spec[item == "ramp_up_days", val := paste0(l_spec$ramp_up_days, collapse = ", ")]
  d_l_spec[item == "followup", val := paste0(l_spec$followup, collapse = ", ")]
  d_l_spec[item == "followup_dec", val := paste0(l_spec$followup_dec, collapse = ", ")]
  d_l_spec[item == "visit_days", val := paste0(l_spec$visit_days, collapse = ", ")]
  d_l_spec[item == "alpha", val := paste0(l_spec$alpha, collapse = ", ")]
  d_l_spec[item == "b_trt", val := paste0(l_spec$b_trt, collapse = ", ")]
  d_l_spec[item == "b_prev", val := paste0(l_spec$b_prev, collapse = ", ")]
  d_l_spec[item == "b_time_1", val := paste0(l_spec$b_time_1, collapse = ", ")]
  d_l_spec[item == "b_time_2", val := paste0(l_spec$b_time_2, collapse = ", ")]
  d_l_spec[item == "b_trt_x_time", val := paste0(l_spec$b_trt_x_time, collapse = ", ")]
  d_l_spec[item == "b_prev_x_time", val := paste0(l_spec$b_prev_x_time, collapse = ", ")]
  
  d_l_spec[item == "dec_delta_ni", val := paste0(l_spec$dec_delta_ni, collapse = ", ")]
  d_l_spec[item == "dec_thresh_ni", val := paste0(l_spec$dec_thresh_ni, collapse = ", ")]
  d_l_spec[item == "dec_thresh_fut", val := paste0(l_spec$dec_thresh_fut, collapse = ", ")]
  d_l_spec[item == "dur_tru", val := paste0(l_spec$dur_tru, collapse = ", ")]
  d_l_spec[item == "delta_dur_tru", val := paste0(l_spec$delta_dur_tru, collapse = ", ")]
  d_l_spec[]
  
  
  
  
  
}


# use to approximate treatment effects that will lead to desired differences
# across arms in terms of soujourn time
sim19_calibrate_trt <- function(l_spec){
  
  source("R/libs.R")
  source("R/init.R")
  source("R/util.R")
  
  f_cfgsc <- file.path("./etc/sim19/cfg-sim19-v02.yml")
  l_spec <- config::get(file = f_cfgsc)
  
  l_spec <- update_sim19_cfg(l_spec)
  l_spec$t_0 <- seq_along(1:sum(l_spec$N_pt))
  
  l_spec$is <- 1
  l_spec$ie <- sum(l_spec$N_pt)
  
  # where are we at the moment
  days <- 1:max(l_spec$visit_days)
  d_sop <- sim19_sop(days, l_spec)
  # just a summary of sops
  dcast(d_sop[day > 0], day ~ trt, value.var = "none" )[day %in% c(1, 4, 7, 14, 21, 28)]
  
  # set this above 1 if you want to target effects that are materially
  # worse than the NI of 1
  l_spec$dec_delta_ni <- 1.0
  explr_interval <- c(-5, 5)
  message("Traget NI margin  : ", l_spec$dec_delta_ni)
  
  f_obj <- function(b_trt) {
    l_spec$b_trt["def"] <- b_trt
    d_sop <- sim19_sop(days, l_spec)
    d_tbl <- dcast(d_sop[day > 0], day ~ trt, value.var = "none")
    delta <- d_tbl[, sum(def - soc)]
    (delta + l_spec$dec_delta_ni)^2
  }
  
  f_trt <- stats::optimise(f = f_obj, interval = explr_interval)
  # nominated treatment effect
  message("Trt effect to induce NI  : ", f_trt$minimum)
  
  # Recompute as a sanity check
  l_spec$b_trt["def"] <- f_trt$minimum
  d_sop <- sim19_sop(days, l_spec)
  
  d_tbl <- dcast(d_sop[day > 0], day ~ trt, value.var = "none" )
  # Duration in no symptom state by trt
  d_tbl[, .(dis = sum(dis), def = sum(def), soc = sum(soc), delta_def = sum(def - soc))]
  
  
}