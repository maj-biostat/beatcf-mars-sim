

source("R/libs.R")
source("R/init.R")
source("R/util.R")
source("R/data-sim19.R")

# Command line arguments list scenario (true dose response),
# the number of simulations to run, the number of cores
# to use and the simulator to use.
args = commandArgs(trailingOnly=TRUE)

# Load cfg based on cmd line args.
if (length(args)<1) {
  log_info("Setting default run method (does nothing)")
  args[1] = "run_none_sim19"
  args[2] = "./sim19/cfg-sim19-v01.yml"
} else {
  log_info("Run method ", args[1])
  log_info("Scenario config ", args[2])
}


f_log <- file.path("./logs", "log.txt")
log_appender(appender_file(f_log))
# message(Sys.time(), " Log file initialised ", f_log)
log_info("*** START UP ***")


# Log setup
f_log_sim <- file.path("./logs", "log-sim.txt")
log_appender(appender_file(f_log_sim))
log_info("*** START UP ***")
# log_threshold(TRACE)

f_cfgsc <- file.path("./etc", args[2])
l_spec <- config::get(file = f_cfgsc)
stopifnot("Config is null" = !is.null(l_spec))


ix <- 1
m_1 <- cmdstanr::cmdstan_model("stan/sim19-v01.stan")

output_dir_mcmc <- paste0(getwd(), "/tmp")



#' Main trial loop, sequentially creating patient sample, assigning trt and 
#' running analyses and decision processes.
run_trial <- function(
    ix,
    l_spec,
    return_posterior = F
){
  
  log_info("Entered  run_trial for trial ", ix)
  
  # Get enrolment times for arbitrary large set of patients
  # Simpler to produce enrol times all in one hit rather than try to do them 
  # incrementally with a non-hom pp.
  
  # events per day
  lambda = l_spec$pt_per_day
  # ramp up over x months 
  rho = function(t) pmin(t/l_spec$ramp_up_days, 1)
  
  # day of enrolment
  l_spec$t_0 <- sim_ipp_thinning(sum(l_spec$N_pt), lambda, rho)
  
  # t_600 <- numeric(100)
  # for(i in 1:100){
  #   t_600[i] = sim_ipp_thinning(sum(l_spec$N_pt), lambda, rho)[600]
  # }
  # hist(t_600)
  
  # loop controls
  stop_enrol <- FALSE
  l_spec$ic <- 1 # interim number
  N_analys <- length(l_spec$N_pt)
  
  # minimally just need data, grids, spline basis, state probs, expc dur
  # and contrasts
  
  # summary sop - grouped scores into meaningful categories
  d_post_smry_1 <- CJ(
    ic = 1:N_analys,
    # catergorisation of scores...
    state = l_spec$state_lab,
    trt = l_spec$trt_lab,
    day = 0:max(l_spec$obs_days)
  )
  d_post_smry_1[, mu := NA_real_]
  d_post_smry_1[, lo := NA_real_]
  d_post_smry_1[, hi := NA_real_]
  
  # summary time in state, difference in time in state
  d_post_smry_2 <- CJ(
    ic = 1:N_analys,
    state = l_spec$state_lab,
    par = c(l_spec$trt_lab, l_spec$delta_lab)
  )
  d_post_smry_2[, mu := NA_real_]
  d_post_smry_2[, lo := NA_real_]
  d_post_smry_2[, hi := NA_real_]
  
  # decisions 
  d_post_smry_3 <- CJ(
    ic = 1:N_analys,
    rule = c("ni", "fut"),
    par = l_spec$delta_lab,
    p = NA_real_,
    dec = NA_integer_
  )
  
  # store all simulated trial pt data
  d_all_dgp <- data.table()
  d_all_obs <- data.table()
  
  # full posterior 
  d_post <- data.table()
  
  ## LOOP -------
  while(!stop_enrol){
    
    log_info("Trial ", ix, " cohort ", l_spec$ic)
    
    # next chunk of data on pts.
    if(l_spec$ic == 1){
      # starting pt index in data
      l_spec$is <- 1
      l_spec$ie <- l_spec$is + l_spec$N_pt[l_spec$ic] - 1
    } else {
      l_spec$is <- l_spec$ie + 1
      l_spec$ie <- l_spec$is + l_spec$N_pt[l_spec$ic] - 1
    }
    
    # id and time
    
    
    # We are assuming that the analysis takes place on pt having reached endpoint
    
    l_dat <- sim19_cohort(l_spec)
    
    log_info("Trial ", ix, " cohort ", l_spec$ic, " generated")
    
    # combine the existing and new data
    d_all_dgp <- rbind(d_all_dgp, l_dat$d_cohort)
    d_all_obs <- rbind(d_all_obs, l_dat$d_obs)
    
    # are we at the final analysis or interim?
    if(l_spec$ie == sum(l_spec$N_pt)){
      
      log_info("Trial ", ix, " final analysis, using all pt")
      # only those with events contribute
      dd <- copy(d_all_obs)
      l_mod <- sim19_stan_data(dd, l_spec)
      
    } else {
      # t_0 is the entry time (note that this is repeated for each id if they 
      # have more than one event over the 12 months)
      t_now <- d_all_obs[, max(t_0)]
      
      # we include participants that have had an exacerbation and for whom
      # we have completed the subsequent 90 day follow up
      incl_ids <- d_all_obs[t_0 + l_spec$followup_dec < t_now, unique(id)]
      # being careful of artifacts as data.table passes by reference.
      dd <- copy(d_all_obs[id %in% incl_ids])
      l_mod <- sim19_stan_data(dd, l_spec)
      
    }
    
    if(is.null(l_spec$spline_spec)){
      l_spec$spline_spec <- list(
        knots = l_mod$knots,
        bndry_knots = l_mod$bndry_knots
      )
    }
    
    # laplace just doesn't work for this setup so use hmc :(
    # slow...
    
    if(l_spec$mcmc_type == "hmc"){
      f_1 <- m_1$sample(
        l_mod$ld,
        iter_warmup = l_spec$mcmc_warmup, iter_sampling = l_spec$mcmc_iter,
        parallel_chains = l_spec$mcmc_chain, chains = l_spec$mcmc_chain,
        refresh = 100, show_exceptions = F,
        max_treedepth = 11
      )
    }
    
    if(l_spec$mcmc_type == "pathfinder"){
      
      f_1 <- m1$pathfinder(
        l_mod$ld, num_paths=20,
        single_path_draws=200,
        history_size=50, max_lbfgs_iters=100,
        refresh = 0, draws = 2000
        )
    }
    
    # incomplete and doesn't appear to be much quicker than mcmc once you
    # have to do the bootstrapping...
    if(l_spec$mcmc_type == "gam"){
      
      dd[, trt := factor( trt, levels = l_spec$trt_lab )] 
      state_levels <- sort(unique(dd$state))
      dd[, y := match(state, state_levels)]
      
      id_levels <- sort(unique(dd$id))
      dd[, ix_id := match(id, id_levels)]
      N_id <- length(id_levels)
      
      # ignore the repeat measure for now
      f_1 <- bam(
        y ~ trt + s(day, by = trt, bs = "cr", k = 4),
        family  = ocat(R = l_mod$ld$K),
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
          bam(y ~ trt + s(day, by = trt, bs = "cr", k = 4),
              family = ocat(R = l_mod$ld$K), 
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
      
      
    }
    
    # condense pr score to pr state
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
    
    if(return_posterior){
      
      # posterior
      d_post <- rbind(
        d_post,
        cbind(ic = l_spec$ic, d_pred_l)
      )
      
    }
    
    d_pred_w <- dcast(d_pred_l, ix_draw + day + state ~ trt, value.var = "prob")
    d_pred_w[, delta_def := def - soc]
    d_pred_w[, delta_dis := dis - soc]
    
    # posterior summary - what are the estimated sops
    d_post_smry_1[
      d_pred_l[
        , .(ic = l_spec$ic,
            mu = mean(prob), 
            lo = quantile(prob, prob = 0.025),
            hi = quantile(prob, prob = 0.975)),
        keyby = .(state, trt, day)
        ],
      on = .(ic, state, trt, day), `:=`(
        mu = i.mu, lo = i.lo, hi = i.hi
      )
    ]
    
    # posterior summary - days in state and treatment effects
    d_post_smry_2[
      melt(d_pred_w, id.vars = c("state", "ix_draw"), variable.name = "par")[
        , .(
          ic = l_spec$ic,
          mu = mean(value),
          lo = quantile(value, prob  = 0.025),
          hi = quantile(value, prob  = 0.975)
        ), keyby = .(state, par)
      ],
      on = .(ic, par, state), `:=`(
        mu = i.mu, lo = i.lo, hi = i.hi
      )
    ]
    
    # posterior summary - evaluating decision rules on the differences
    d_post_smry_3[
      melt(d_pred_w[state == "minimal", .(ix_draw, delta_def, delta_dis)], id.vars = c("ix_draw"), variable.name = "par")[
          , .(
            ic = l_spec$ic,
            rule = "ni",
            # probability that difference in number of symptom free days is above 
            # some nominal reduction
            p = mean(value > -l_spec$dec_delta_ni) ,
            dec = NA_real_
          ), keyby = .(par)
        ],
      on = .(ic, rule, par), `:=`(
        p = i.p, dec = i.dec
      )
    ]
    d_post_smry_3[ic == l_spec$ic & rule == "ni", dec := as.integer(p > l_spec$dec_thresh_ni)]
    
    d_post_smry_3[
      melt(d_pred_w[state == "minimal", .(ix_draw, delta_def, delta_dis)], id.vars = c("ix_draw"), variable.name = "par")[
        , .(
          ic = l_spec$ic,
          rule = "fut",
          # probability that difference in number of symptom free days is above 
          # some nominal reduction
          p = mean(value < -l_spec$dec_delta_ni) ,
          dec = NA_real_
        ), keyby = .(par)
      ],
      on = .(ic, rule, par), `:=`(
        p = i.p, dec = i.dec
      )
    ]
    d_post_smry_3[ic == l_spec$ic & rule == "fut", dec := as.integer(p > l_spec$dec_thresh_fut)]
    
    # evaluate status - have we stopped?
    d_stop <- d_post_smry_3[
      ic <= l_spec$ic,
      .(resolved = as.integer(sum(dec) > 0)), keyby = .(par)]
    
    if(all(d_stop$resolved)){
      log_info("Stop trial as all questions addressed ", ix)
      stop_enrol <- T
    } else if(any(d_stop$resolved)){
      
      if(d_stop[par == "delta_def", resolved]) {
        l_spec$trt_active["def"] <- FALSE
        log_info("Trial ", ix, " def stopped no further enrolment into this arm, analy id ",  l_spec$ic)
      }
      
      if(d_stop[par == "delta_dis", resolved]) {
        l_spec$trt_active["dis"] <- FALSE
        log_info("Trial ", ix,  " dis stopped no further enrolment into this arm, analy id ",  l_spec$ic)
      }
    }
    
    log_info("Trial ", ix, " allocation after cohort ", l_spec$ic, " alloc: ", paste0(l_spec$trt_active, collapse = ", "))
    
    # next interim
    l_spec$ic <- l_spec$ic + 1
    
    if(l_spec$ic > N_analys){
      stop_enrol <- T  
    }
  }
  
  # did we stop (for any reason) prior to the final interim?
  stop_at <- l_spec$ic - 1
  
  # lobstr::obj_size(d_w)
  # lobstr::obj_size(d_all)
  
  l_ret <- list(
    d_all_dgp = d_all_dgp,
    d_all_obs = d_all_obs,
    d_post_smry_1 = d_post_smry_1,
    d_post_smry_2 = d_post_smry_2,
    d_post_smry_3 = d_post_smry_3,
    # full posterior 
    d_post = d_post,
    stop_at = stop_at,
    l_spec = l_spec
  )
  
  return(l_ret)
}



#' Entry point for running trial simulation in parallel.
run_sim19 <- function(){
  
  tic()
  
  log_info(paste0(match.call()[[1]]))
  
  if(unname(Sys.info()[1]) == "Darwin"){
    log_info("On mac, reset cores to 5")
    l_spec$mc_cores <- 3
  }
  
  l_spec <- sim19_update_cfg(l_spec)
  
  return_posterior <- F
  str(l_spec)
  e = NULL
  ix <- 1
  
  ## LOOP -------
  
  log_info("Start simulation")
  
  r <- pbapply::pblapply(
    X=1:l_spec$nsim, cl = l_spec$mc_cores, FUN=function(ix) {
      log_info("Simulation ", ix);
      
      if(ix %in% l_spec$ex_trial_ix){
        return_posterior = T  
      } else {
        return_posterior = F
      }
      
      ll <- tryCatch({
        run_trial(ix, l_spec, return_posterior = return_posterior )
      },
      error=function(e) {
        log_info("ERROR in MCLAPPLY LOOP (see terminal output):")
        message(" ERROR in MCLAPPLY LOOP " , e); message(traceback())
        stop(paste0("Stopping with error ", e))
      })
      
      ll
    })
  
  
  Sys.sleep(10)
  
  # data from each simulated trial
  d_all_dgp <- rbindlist(lapply(1:length(r), function(i){ 
    r[[i]]$d_all_dgp
  } ), idcol = "sim")
  
  # data from each simulated trial
  d_all_obs <- rbindlist(lapply(1:length(r), function(i){ 
    r[[i]]$d_all_obs
  } ), idcol = "sim")
  
  d_post_smry_1 <- rbindlist(lapply(1:length(r), function(i){ 
    r[[i]]$d_post_smry_1
  } ), idcol = "sim")
  
  d_post_smry_2 <- rbindlist(lapply(1:length(r), function(i){ 
    r[[i]]$d_post_smry_2
  } ), idcol = "sim")
  
  d_post_smry_3 <- rbindlist(lapply(1:length(r), function(i){ 
    r[[i]]$d_post_smry_3
  } ), idcol = "sim")
  
  d_post <- rbindlist(lapply(1:length(r), function(i){ 
    r[[i]]$d_post
  } ), idcol = "sim")
  
  
  l_spec$toc <- toc()
  l <- list(
    l_spec = l_spec,
    d_all_dgp = d_all_dgp,
    d_all_obs = d_all_obs,
    d_post_smry_1 = d_post_smry_1,
    d_post_smry_2 = d_post_smry_2,
    d_post_smry_3 = d_post_smry_3,
    d_post = d_post
  )
  
  toks <- unlist(tstrsplit(args[2], "[-.]"))
  log_info("Tokens ", paste(toks, collapse = ", "))
  
  fname <- paste0("data/sim19/sim19-", toks[5],  "-", format(Sys.time(), "%Y%m%d-%H%M%S"), ".qs2")
  
  message("fname is ", fname)
  qs2::qs_save(l, file = fname)
  
  
  message("saved")
}

run_none_sim19 <- function(){
  log_info("run_none_sim19: Nothing doing here bud.")
}

main_sim19 <- function(){
  funcname <- paste0(args[1], "()")
  log_info("Main, invoking ", funcname)
  eval(parse(text=funcname))
}

main_sim19()




