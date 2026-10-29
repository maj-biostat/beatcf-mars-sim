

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
  b_time_pre_trt <- l_spec$b_time_pre_trt
  b_prev <- l_spec$b_prev
  b_prev_x_time <- l_spec$b_prev_x_time
  alpha <- l_spec$alpha
  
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
  # d_sop <- sim19_sop(days = l_spec$symptom_days, rand_day = min(l_spec$rand_days), l_spec)
  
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



sim19_data_tbls <- function(d, l_spec){
  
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

sim19_plot_sample <- function(d, l_spec, include_rand_line = F){
  
  l_fig <- sim19_data_tbls(d, l_spec)
  
  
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
  
  l_dat_smry <- sim19_data_tbls(l_dat$d_obs, l_spec)
  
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



# Reproduces sim19_cohort()'s abx_today / beta_time_post_trt / b_trt_dis /
# b_trt_def implementation, but without simulating any state path -
# none of these quantities depend on the state.
sim19_offset_schedule <- function(
    rand_day, trt, l_spec, day_seq,
    b_trt_dis, b_trt_def
    ) {
  
  n <- length(day_seq)
  abx_today <- numeric(n)
  offset    <- numeric(n)
  
  total_abx_days <- 0
  abx_completed  <- 0
  deferred_days  <- 0
  
  for (j in seq_len(n)) {
    day_of_sympt <- day_seq[j]
    tt <- day_of_sympt - 1
    tt_day_from_rand <- max(day_of_sympt - rand_day, 0)
    
    b_trt_dis_term <- 0
    b_trt_def_term <- 0
    beta_time_post_trt <- 0
    
    if (trt == "soc") {
      abx_today[j] <- as.integer(tt_day_from_rand > 0 & !abx_completed)
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * tt_day_from_rand +
          l_spec$b_time_post_trt[2] * tt_day_from_rand^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 14)
    }
    
    if (trt == "dis") {
      abx_today[j] <- as.integer(
        tt_day_from_rand > 0 &
          tt_day_from_rand <= l_spec$strat_dis_day &
          !abx_completed
      )
      days_after_discon <- max(tt_day_from_rand - l_spec$strat_dis_day, 0)
      b_trt_dis_term <- b_trt_dis * days_after_discon
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * tt_day_from_rand +
          l_spec$b_time_post_trt[2] * tt_day_from_rand^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 7)
    }
    
    if (trt == "def") {
      abx_today[j] <- as.integer(
        tt_day_from_rand > 0 &
          tt >= l_spec$strat_def_day &
          !abx_completed
      )
      deferred_days <- deferred_days +
        as.integer(tt_day_from_rand > 0 & tt < l_spec$strat_def_day)
      days_on_trt <- as.integer(tt >= l_spec$strat_def_day) *
        max(tt_day_from_rand - deferred_days, 0)
      b_trt_def_term <- b_trt_def * deferred_days
      beta_time_post_trt <- as.integer(abx_today[j] | abx_completed) * (
        l_spec$b_time_post_trt[1] * days_on_trt +
          l_spec$b_time_post_trt[2] * days_on_trt^2
      )
      total_abx_days <- sum(abx_today[1:j])
      abx_completed  <- as.integer(total_abx_days >= 14)
    }
    
    offset[j] <- l_spec$b_time_pre_trt * tt + beta_time_post_trt +
      b_trt_dis_term + b_trt_def_term
  }
  
  offset
}

# Day-by-day transition-matrix starting from p_init at the onset of symptoms
sim19_propagate <- function(
    rand_day, trt, l_spec, 
    b_trt_dis, b_trt_def,
    max_day_of_sympt
    ) {
  
  K <- length(l_spec$p_init)
  day_seq <- 2:max_day_of_sympt
  offsets <- sim19_offset_schedule(
    rand_day, trt, l_spec, day_seq,
    b_trt_dis, b_trt_def
    )
  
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
sim19_expected_duration <- function(
    trt, l_spec, 
    b_trt_dis, b_trt_def
    ) {
  # days post symptoms on which rand can occur
  rand_days <- l_spec$rand_days
  max_day_of_sympt <- max(l_spec$symptom_days)
  # rd <- 4
  durs <- sapply(rand_days, function(rd) {
    # compute transition matrix assume current randomisation day
    p <- sim19_propagate(rd, trt, l_spec, b_trt_dis, b_trt_def, max_day_of_sympt)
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

# Calibration via root-finding
# b_trt_dis only ever appears in the dis arm offset, and b_trt_def
# only in def arm offset. That is, the two calibrations are decoupled and can be
# solved as two independent root-finds.
target_delta <- 0 # -l_spec$dec_delta_ni
target_state <- "minimal"
interval <- c(-1, 1)
sim19_calibrate_trt <- function(
    l_spec, 
    # ni margin to target 
    target_delta,
    # differences in expected time in minimal state
    target_state = "minimal",
    # root range
    interval = c(0, 1)
    ) {
  
  source("R/libs.R")
  source("R/init.R")
  source("R/util.R")
  
  # CFG
  f_cfgsc <- file.path("./etc/sim19/cfg-sim19-v01.yml")
  l_spec <- config::get(file = f_cfgsc)
  l_spec <- sim19_update_cfg(l_spec)
  
  # b_trt_dis/def
  trt <- "soc"
  b_trt_dis <- 0
  b_trt_def <- 0
  
  dur_soc <- sim19_expected_duration("soc", l_spec, 0, 0)   
  # never apply to soc
  
  f_dis <- function(b_trt) {
    dur <- sim19_expected_duration("dis", l_spec, b_trt_dis = b_trt, b_trt_def = 0)
    dur[target_state] - dur_soc[target_state] - target_delta
  }
  f_def <- function(b_trt) {
    dur <- sim19_expected_duration("def", l_spec, b_trt_dis = 0, b_trt_def = b_trt)
    dur[target_state] - dur_soc[target_state] - target_delta
  }
  
  b_trt_dis_star <- uniroot(f_dis, interval = interval)$root
  b_trt_def_star <- uniroot(f_def, interval = interval, trace = 2)$root
  
  list(
    b_trt_dis = b_trt_dis_star,
    b_trt_def = b_trt_def_star,
    dur_soc   = dur_soc,
    dur_dis   = sim19_expected_duration("dis", l_spec, b_trt_dis_star, 0),
    dur_def   = sim19_expected_duration("def", l_spec, 0, b_trt_def_star)
  )
}

