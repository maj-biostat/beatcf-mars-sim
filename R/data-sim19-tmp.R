sim19_transition_matrix <- function(day, trt, rand_day, l_spec)
{
  
  # prob from and to stats
  P <- matrix(0,length(l_spec$p_init), length(l_spec$p_init))
  p <- numeric(length(l_spec$p_init))
  
  
  total_abx_days <- 0
  abx_completed <- 0
  # accumulators for deferred group
  deferred_days <- 0
  
  
  for(prev in l_spec$symptom_score){
    
    tt <- day - 1
    tt_day_from_rand <- pmax(day - rand_day, 0)
    
    # enables strengthening/weakening effect over time
    beta_time_post_trt <- 
      l_spec$b_time_post_trt[1] * tt_day_from_rand + 
      l_spec$b_time_post_trt[2] * tt_day_from_rand^2
    
    
    
    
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
      # incremental effect over time
      l_spec$b_prev[prev] +
      # time effects which persist in absence of trt, e.g. 
      # if we don't give abx then people, on avg, will tend
      # to get worse over the follow up period
      l_spec$b_time_pre_trt * tt +
      beta_time_post_trt 
    
    
    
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

