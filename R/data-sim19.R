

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
  
  ## subject-level quantities
  trt_subj <- sample(
    l_spec$trt_lab[l_spec$trt_active],
    N_cohort,
    replace = TRUE
  )
  
  if(length(l_spec$rand_days) == 1){
    pt_rand_day <- rep(l_spec$rand_days, N_cohort)
  } else {
    pt_rand_day <- sample(l_spec$rand_days, size = N_cohort, replace = T)  
  }
  
  
  ## cohort data
  d_cohort <- data.table(
    id  = rep(id_cohort, each = n_day),
    day = rep(l_spec$symptom_days, times = N_cohort),
    trt = rep(trt_subj, each = n_day),
    rand_day = rep(pt_rand_day, each = n_day)
  )
  
  d_cohort[, t_0 := l_spec$t_0[id]]
  
  
  ## work directly on vectors
  state <- integer(nrow(d_cohort))
  
  ## initial states
  state[seq(1L, by = n_day, length.out = N_cohort)] <-
    sample(
      l_spec$state_opts,
      N_cohort,
      replace = TRUE,
      prob = l_spec$p_init
    )
  
  ## cache coefficients
  b_time_pre_trt        <- l_spec$b_time_pre_trt
  
  b_prev       <- l_spec$b_prev
  b_trt_x_time <- l_spec$b_trt_x_time
  b_prev_x_time  <- l_spec$b_prev_x_time
  
  alpha       <- l_spec$alpha
  
  eta <- numeric(length(state))
  eta[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  
  
  par_prev <- numeric(length(state))
  par_prev[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_time_pre_trt <- numeric(length(state))
  par_time_pre_trt[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_time_post_trt <- numeric(length(state))
  par_time_post_trt[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_trt_x_time <- numeric(length(state))
  par_trt_x_time[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_
  par_prev_x_time <- numeric(length(state))
  par_prev_x_time[seq(1L, by = n_day, length.out = N_cohort)] <- NA_real_

  i <- 1
  
  for(i in seq_len(N_cohort)) {
    
    # 
    first <- (i - 1L) * n_day + 1L
    last  <- first + n_day - 1L
    
    trt_i <- trt_subj[i]
    rand_day <- pt_rand_day[i]
    
    for(r in (first + 1L):last) {
      
      prev <- state[r - 1L]
      # we deduct 1 from tt so that on day 2 there is only one unit
      # increment of the linear effect 
      tt   <- d_cohort$day[r] - 1
      tt_day_from_rand <- pmax(d_cohort$day[r] - rand_day, 0)
      
      # enables strengthening/weakening effect over time
      beta_post_trt <- l_spec$b_time_post_trt[1] * tt_day_from_rand + 
        l_spec$b_time_post_trt[2] * tt_day_from_rand^2
      
      lp <-
        # no immediate shift associated with trt but rather 
        # progressive effect over time
        l_spec$b_prev[prev] +
        l_spec$b_time_pre_trt * tt +
        # this is the change in trajectory resulting from being put onto soc abx
        beta_post_trt +
        # trt x time interaction only applies after rand day and manifests the
        # progressive effects of the alternative strategies relative to soc
        l_spec$b_trt_x_time[trt_i] * tt_day_from_rand +
        # permit non-homogeneous progression of trans matrices
        l_spec$b_prev_x_time[prev] * tt
        
      p0 <- plogis(alpha[1] - lp)
      p1 <- plogis(alpha[2] - lp)
      p2 <- plogis(alpha[3] - lp)
      
      u <- runif(1)
      
      state[r] <-
        if (u < p0) {
          1L
        } else if (u < p1) {
          2L
        } else if (u < p2) {
          3L
        } else {
          4L
        }
      
      eta[r] = lp
      par_prev[r] = l_spec$b_prev[prev]
      par_time_pre_trt[r] = l_spec$b_time_pre_trt * tt
      par_time_post_trt[r] = beta_post_trt
      par_trt_x_time[r] = l_spec$b_trt_x_time[trt_i] * tt_day_from_rand
      par_prev_x_time[r] = l_spec$b_prev_x_time[prev] * tt
      
    }
  }
  
  d_cohort[, state := state]
  d_cohort[, eta := eta]
  d_cohort[, par_prev := par_prev]
  d_cohort[, par_time_pre_trt := par_time_pre_trt]
  d_cohort[, par_time_post_trt := par_time_post_trt]
  d_cohort[, par_trt_x_time := par_trt_x_time]
  d_cohort[, par_prev_x_time := par_prev_x_time]
  
  d_obs <- copy(d_cohort)
  setorder(d_obs, id, day)
  
  # Need to compute previous state and previous day before we subset
  # otherwise we will end up referencing day 7 as the previous day from day 14
  d_obs[, `:=`(
    prev_state = data.table::shift(state, 1L),
    prev_day   = data.table::shift(day, 1L)
  ), by = id]
  
  d_obs <- d_obs[day %in% l_spec$obs_days]
  
  list(
    d_cohort = d_cohort,
    d_obs    = d_obs
  )
  
}


sim19_stan_data <- function(dd, l_spec){
  
  # For the day zero of onset, we have no prev state. We can either assume that they
  # were well the day before or just drop that observation and include it in day 1
  # of follow up. I do the latter.
  dd[, gap_len := day - prev_day]
  dd <- dd[day != 0]
  # gives 16 days of follow up per pt 14 whole days and then 1 obs in wk 3 and 4
  dd[, trt_idx := match(trt, l_spec$trt_lab)]
  
  dd[, x_time := copy(day)]
  # scaling makes this sample a lot faster but is a pain in the arse
  # for linear predictors with interactions
  # additionally means you need to back scale intercepts
  dd[, x_time := scale(x_time)]
  
  dd[, x_trt := factor(trt_idx)]
  dd[, x_prev := factor(prev_state, levels = l_spec$state_opts)]
  
  X <- model.matrix(~ x_trt + x_prev +
                      x_time + I(x_time^2) +
                      x_prev * x_time +
                      x_trt * x_time, 
                    data = dd)
  X_mod <- X[, -1]
  
  ld <- list(
    N  = nrow(dd),
    P = ncol(X_mod),
    X = X_mod,
    y = dd$state,
    # Indexing parameters within design matrix.
    # First list any variable with no dependency on time
    ix_trt_2 = 1,
    ix_trt_3 = 2,
    ix_prev_2 = 3,
    ix_prev_3 = 4,
    ix_time_1 = 5,
    ix_time_2 = 6,
    ix_prev_time_2 = 7,
    ix_prev_time_3 = 8,
    ix_trt_time_2 = 9,
    ix_trt_time_3 = 10,
    mu_days = mean(dd$day),
    sd_days = sd(dd$day)
  )
  stopifnot(names(X_mod)[ld$ix_trt_2] == "x_trt2")
  stopifnot(names(X_mod)[ld$ix_trt_3] == "x_trt3")
  stopifnot(names(X_mod)[ld$ix_prev_2] == "x_prev2")
  stopifnot(names(X_mod)[ld$ix_prev_3] == "x_prev3")
  stopifnot(names(X_mod)[ld$ix_time_1] == "x_time")
  stopifnot(names(X_mod)[ld$ix_time_2] == "I(x_time^2)")
  stopifnot(names(X_mod)[ld$ix_prev_time_2] == "x_prev2:x_time")
  stopifnot(names(X_mod)[ld$ix_prev_time_3] == "x_prev3:x_time")
  stopifnot(names(X_mod)[ld$ix_trt_time_2] == "x_trt2:x_time")
  stopifnot(names(X_mod)[ld$ix_trt_time_3] == "x_trt3:x_time")
  
  ld
}



sim19_transition_matrix <- function(day, trt, rand_day, l_spec)
{
  
  # prob from and to stats
  P <- matrix(0,length(l_spec$state_lab),length(l_spec$state_lab))
  
  for(prev in l_spec$state_opts){
      
    tt <- day - 1
    tt_day_from_rand <- pmax(day - rand_day, 0)
    
    # enables strengthening/weakening effect over time
    beta_post_trt <- l_spec$b_time_post_trt[1] + 
      l_spec$b_time_post_trt[2] * tt_day_from_rand^2
    
    lp <-
      # no immediate shift associated with trt but rather 
      # incremental effect over time
      l_spec$b_prev[prev] +
      # time effects which persist in absence of trt, e.g. 
      # if we don't give abx then people, on avg, will tend
      # to get worse over the follow up period
      l_spec$b_time_pre_trt * tt +
      beta_post_trt +
      # trt x time interaction only applies after rand day
      l_spec$b_trt_x_time[trt] * tt_day_from_rand +
      l_spec$b_prev_x_time[prev] * tt 
    
    p1 <- plogis(l_spec$alpha[1] - lp)
    p2 <- plogis(l_spec$alpha[2] - lp) - p1
    p3 <- plogis(l_spec$alpha[3] - lp) - p1 - p2
    p4 <- 1 - p1 - p2 - p3
    
    P[prev,] <- c(p1,p2,p3,p4)
    
  }
  
  # from 
  rownames(P) <- l_spec$state_lab
  # to 
  colnames(P) <- l_spec$state_lab
  P
  
}


sim19_sop <- function(days = 1:28, rand_day = min(l_spec$rand_days), l_spec)
{
  
  # day 1 is first day of symptoms and we assume that the mix is per p_init
  stopifnot(days[1] == 1)
  
  out <- matrix(NA, length(days), length(l_spec$state_lab))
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
        none = out[,1],
        mild = out[,2],
        mild = out[,3],
        sev = out[,4]
      )
    )
  }
  
  d_sop
  
}


update_sim19_cfg <- function(l_spec){
  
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
  
  l_spec$state_opts <- seq_along(l_spec$state_lab)
  names(l_spec$state_opts) <- l_spec$state_lab
  
  tmp <- unlist(l_spec$symptom_days)
  l_spec$symptom_days <- tmp[1]:tmp[2]
  l_spec$max_day <- max(l_spec$symptom_days)
  
  tmp <- unlist(l_spec$rand_days)
  l_spec$rand_days <- tmp[1]:tmp[2]
  
  # the days we actually get information on the symptoms
  l_spec$obs_days <- unlist(l_spec$obs_days)
  
  l_spec$b_prev <- unlist(l_spec$b_prev)
  
  # no real need to do this - already in a form that is ok
  # l_spec$b_time_post_trt <- unlist(l_spec$b_time_post_trt)
  # consider time effect of form ax^2 + bx + c
  l_spec$b_time_pre_trt <- unlist(l_spec$b_time_pre_trt)
  l_spec$b_time_post_trt <- unlist(l_spec$b_time_post_trt)
  
  # not applicable until on trt is randomised
  l_spec$b_trt_x_time <- unlist(l_spec$b_trt_x_time)
  names(l_spec$b_trt_x_time) <- l_spec$trt_lab
  
  l_spec$b_prev_x_time <- unlist(l_spec$b_prev_x_time)
  
  l_spec$smry_pars <- c(
    "a", "b_prev", "b_time", 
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
  l_spec$delta_lab <- c("delta_def", "delta_dis")
  d_sop <- sim19_sop(days = l_spec$symptom_days, rand_day = min(l_spec$rand_days), l_spec)
  d_tbl <- dcast(d_sop, day ~ trt, value.var = "none")
  
  l_spec$dur_tru <- c( 
    d_tbl[day > 0, sum(soc)],
    d_tbl[day > 0, sum(def)],
    d_tbl[day > 0, sum(dis)]
  )
  names(l_spec$dur_tru) <- l_spec$trt_lab
  
  l_spec$delta_dur_tru <- c( 
    d_tbl[day > 0, sum(def - soc)],
    d_tbl[day > 0, sum(dis - soc)]
  )
  names(l_spec$delta_dur_tru) <- l_spec$delta_lab
   
  l_spec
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
  d_tbl[, .(def = sum(def), dis = sum(dis), soc = sum(soc), delta_def = sum(def - soc))]
  
  
}


sim19_ex_fig <- function(){
  
  source("R/libs.R")
  source("R/init.R")
  source("R/util.R")
  
  # CFG
  f_cfgsc <- file.path("./etc/sim19/cfg-sim19-v01.yml")
  l_spec <- config::get(file = f_cfgsc)
  l_spec <- update_sim19_cfg(l_spec)
  l_spec$N_pt <- c(4000, 100, 100)
  l_spec$t_0 <- seq_along(1:sum(l_spec$N_pt)) 
  l_spec$is <- 1
  l_spec$ie <- sum(l_spec$N_pt)
  message("N: ", paste0(cumsum(l_spec$N_pt), collapse = ", "))
  
  # PLOT
  d_cohort <- sim19_cohort(l_spec)$d_cohort
  d_tbl_1 <- copy(d_cohort)
  d_tbl_1[, state := factor(
    state, levels = l_spec$state_opts, labels = names(l_spec$state_opts))]
  d_tbl_1[, trt := factor(trt, levels = l_spec$trt_lab)]
  d_tbl_2 <- d_tbl_1[, .(.N), keyby = .(state, trt, day)]
  d_tbl_2 <- base::merge(
    d_tbl_2, 
    d_tbl_1[, .(N_unit = length(unique(id))), keyby = .(trt)],
    by = "trt", all.x = T
  )
  d_tbl_2[, prop := N/N_unit]
  p_1 <- ggplot(
    d_tbl_2, aes(x = day, y = prop, group = trt, lty = trt)) +
    geom_line(lwd = 0.4) +
    geom_vline(xintercept = min(l_spec$rand_days), col = 2, lwd = 0.3) +
    geom_vline(xintercept = max(l_spec$rand_days), col = 2, lwd = 0.3) +
    scale_linetype_discrete("") +
    scale_x_continuous("", breaks = seq(1, max(d_tbl_1$day), by = 2)) +
    scale_y_continuous("Proportion", limits = c(0, 1), breaks = seq(0, 1, by = 0.1)) +
    facet_wrap(~state, ncol = 2) +
    theme(
      legend.position = "bottom"
    )
  p_1
  View(d_cohort)
  
  p_2 <- ggplot(d_tbl_1, aes(fill = state, x = day)) +
    geom_bar(position = "fill") +
    scale_fill_discrete("") +
    scale_x_continuous("", breaks = seq(1, max(d_tbl_1$day), by = 5)) +
    scale_y_continuous("", breaks = seq(0, 1, by = 0.1)) +
    facet_wrap(~trt, ncol = 1) +
    theme(
      legend.position = "bottom"
    )
  p_1  + p_2
  
  # TRANSITION PROBS
  t_days <- 1:max(l_spec$visit_days)
  t_gaps <- rep(1, length = max(l_spec$visit_days))
  
  d_tran_trt <- data.table()
  jj <- kk <- 1
  for(jj in seq_along(l_spec$trt_lab)){
    for(kk in seq_along(t_days)){
      
      d_pr <- data.table(
        sim19_transition_matrix(t_days[kk], t_gaps[kk], l_spec$trt_lab[jj], l_spec)
      )
      d_pr[, `:=`(
        from = l_spec$state_lab, 
        trt = l_spec$trt_lab[jj],
        day = t_days[kk])]
      d_pr <- melt(
        d_pr, id.vars = c("trt", "from", "day"), 
        variable.name = "to", value.name = "p_tran"
      )
      d_tran_trt <- rbind(
        d_tran_trt, d_pr
      )
    }
  }
  d_tran_trt[, from := factor(from, levels = l_spec$state_lab)]
  d_tran_trt[, to := factor(to, levels = l_spec$state_lab)]
  d_tran_trt[, trt := factor(trt, levels = l_spec$trt_lab)]
  
  ggplot(
    data = d_tran_trt[day %in% c(1, 4, 7, 14, 21, 28)], 
    aes(x = from, y = to, size = p_tran)) +
    geom_point() +
    scale_x_discrete("Previous State") +
    scale_y_discrete("State") +
    scale_size_continuous("") +
    facet_wrap(trt~day, labeller = label_both, nrow = 3) +
    theme(
      legend.position = "bottom"
    )
  
  
    
  
}


sim19_ex_mod <- function(){
  
  source("R/libs.R")
  source("R/init.R")
  source("R/util.R")
  
  # CFG
  f_cfgsc <- file.path("./etc/sim19/cfg-sim19-v02.yml")
  l_spec <- config::get(file = f_cfgsc)
  l_spec <- update_sim19_cfg(l_spec)
  l_spec$N_pt <- c(4000, 100, 100)
  l_spec$t_0 <- seq_along(1:sum(l_spec$N_pt)) 
  l_spec$is <- 1
  l_spec$ie <- sum(l_spec$N_pt)
  message("N: ", paste0(cumsum(l_spec$N_pt), collapse = ", "))
  
  # MODEL
  l_dat <- sim19_cohort(l_spec)
  d_cohort <- l_dat$d_cohort
  d_obs <- l_dat$d_obs
  m_1 <- cmdstanr::cmdstan_model("stan/sim19-v01.stan")
  l_mod <- sim19_stan_data(d_obs, l_spec)
  # f_1_optim <- m_1$optimize(data = l_mod, jacobian = TRUE)
  # f_1 <- m_1$laplace(data = l_mod, mode = f_1_optim, draws = 2000, refresh = 0)
  f_1 <- m_1$sample(
    l_mod,
    iter_warmup = l_spec$mcmc_warmup, iter_sampling = l_spec$mcmc_iter,
    parallel_chains = l_spec$mcmc_chain, chains = l_spec$mcmc_chain,
    refresh = 100, show_exceptions = F,
    max_treedepth = 11
  )
  m_post <- f_1$draws(variables = l_spec$non_zero_pars, format = "matrix")
  d_mu_v_tru <- data.table(
    par = l_spec$non_zero_pars,
    tru = c(l_spec$alpha, 
            l_spec$b_prev[-1], 
            l_spec$b_time_1, 
            l_spec$b_time_2, 
            l_spec$b_prev_x_time[-1], l_spec$b_trt_x_time[-1]
    ),
    mu = colMeans(m_post), 
    lo = apply(m_post, 2, function(z){quantile(z, prob = 0.025)}),
    hi = apply(m_post, 2, function(z){quantile(z, prob = 0.975)})
  )
  d_mu_v_tru[, cover := lo < tru & tru < hi]
  kableExtra::kbl(d_mu_v_tru[], format = "simple", digits = 4)
  # 
  
  
  d_l_spec <- sim19_ex_sim(l_spec)
  kableExtra::kbl(d_l_spec[], format = "simple")
  
  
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


