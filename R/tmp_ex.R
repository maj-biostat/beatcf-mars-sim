library(data.table)
library(mvtnorm)
# for weibullph
library(flexsurv)
library(cmdstanr)


# Baseline ppfev with option for subject level heterogeneity
ppfev_0 <- function(age, A = 123, k = 0.4, p = 0.3, sd_ppfev = 3) {
  A * exp(-k * age^p) + rnorm(length(age), 0, sd_ppfev)
}

get_sim12_pt <- function(
    l_spec
){
  
  # baseline 
  # probably should include sex in this...?
  age <- rlnorm(1, meanlog = log(l_spec$age_mean), sdlog = l_spec$age_sd)
  age <- pmin(pmax(age, l_spec$age_min), l_spec$age_max)
  ppfev_baseline <- ppfev_0(age)
  
  # indep gamma frailty but with same param values for each transition
  u_he <- rgamma(1, shape = l_spec$g_a, rate = l_spec$g_r)
  u_eh <- rgamma(1, shape = l_spec$g_a, rate = l_spec$g_r)
  
  # entry time is zero, in a healthy state
  t <- 0
  state <- "H"
  states_list <- list()
  exac_count  <- 0
  
  names(l_spec$b_trt) <- c("soc","delay","defer")
  
  while (t < l_spec$followup) {
    
    if (state == "H") {
      
      # draw gap time H->E
      lambda <- u_he * exp(l_spec$mu_exacerb + 
                             l_spec$b_ppfev_exacerb * (ppfev_baseline - l_spec$ppfev_ref))
      
      gap <- flexsurv::rweibullPH(1, shape = l_spec$shape_he, scale = lambda)
      
      t_next <- t + gap
      if (t_next > l_spec$followup) {
        states_list[[length(states_list)+1]] <-
          data.table(state="H", start=t, stop=l_spec$followup, trt="none")
        break
      }
      
      states_list[[length(states_list)+1]] <-
        data.table(state="H", start=t, stop=t_next, trt="none")
      
      state <- "E"
      t <- t_next
      
    } else {
      
      # increment number of exacerbations
      exac_count <- exac_count + 1
      
      # we randomise treatment at the start of the exacerbation we just hit
      trt <- sample(c("soc","delay","defer"),1)
      # and then compute the recovery time on that basis
      lambda <- u_eh * exp(l_spec$mu_recov + 
                             l_spec$b_ppfev_recov * (ppfev_baseline - l_spec$ppfev_ref) + 
                             l_spec$b_trt[trt])
      gap <- flexsurv::rweibullPH(1, shape = l_spec$shape_eh, scale = lambda)
      
      t_next <- t + gap
      
      if (t_next > l_spec$followup) {
        states_list[[length(states_list)+1]] <-
          data.table(state="E", start=t, stop=l_spec$followup, trt=trt)
        break
      }
      
      states_list[[length(states_list)+1]] <-
        data.table(state="E", start=t, stop=t_next, trt=trt)
      
      # back to healthy
      state <- "H"
      t <- t_next
      
    }
    
  }
  
  d_pt <- rbindlist(states_list)
  d_pt <- cbind(age = age, ppfev_baseline = ppfev_baseline, d_pt)
  d_pt[, age := age + start/l_spec$followup]
  d_pt
  
}


get_sim12_cohort <- function(l_spec){
  
  pt_list <- list()
  
  i <- 1
  for(i in l_spec$is:l_spec$ie){
    
    pt_list[[i]] <- cbind(id = i,  t0 = l_spec$t0[i], get_sim12_pt(l_spec))
    
    i <- i + 1
  }
  
  d_cohort <- rbindlist(pt_list)
  
  d_cohort[, dur := stop - start]
 
  
  
  d_cohort[]
  
  
  
}




get_demo_spec <- function(){
  
  
  l_spec <- list()
  
  l_spec$desc <- "ppFEV1 equal in all"
  l_spec$nsim <- 100
  l_spec$mc_cores <- 40
  
  # example trials
  l_spec$nex <- 5
  # enrolment
  l_spec$N_pt <- 600
  l_spec$pt_per_day <- 0.57
  l_spec$ramp_up_days <- 120
  
  l_spec$followup <- 365
  
  # probability of missingness
  l_spec$pr_ymis <- 0.1
  
  # take log of mean before use in rlnorm
  l_spec$age_mean <-35
  # use as is:
  l_spec$age_sd <- 0.4
  l_spec$age_min <- 10
  l_spec$age_max <- 60
  
  # frailty parameters to link recurrences
  l_spec$sd_he <- 0.3
  l_spec$sd_eh <- 0.3 
  l_spec$rho_frailty <- -0.4
  l_spec$shape_he <- 1.1 
  l_spec$shape_eh <- 0.9
  l_spec$ppfev_ref <- 77.5
  
  l_spec$g_a <- 10
  l_spec$g_r <- 10
  
  # linear predictor exacerbation
  l_spec$mu_exacerb <- -4.5 
  l_spec$b_ppfev_exacerb <- -0.02
  # linear predictor recovery
  l_spec$mu_recov <- -0.5 
  l_spec$b_ppfev_recov <- 0.01
  # trt is c("soc","delay","defer")
  l_spec$b_trt <- c(0, -0.3, -0.2)
  
  
  l_spec$is <- 1 
  l_spec$ie <- sum(l_spec$N_pt)
  l_spec
  
}



example_stan <- function(){
  
  
  m1 <- cmdstanr::cmdstan_model("stan/sim12-v02.stan")
  
  l_spec <- get_demo_spec()
  l_spec$N_pt <- 1000
  l_spec$is <- 1
  l_spec$ie <- 1000
  
  
  d_cohort <- get_sim12_cohort(l_spec)
  
  
  # 
  d_tmp <- copy(d_cohort[state == "E"])
  d_tmp[, ppfev_std := ppfev_baseline - l_spec$ppfev_ref]
  d_tmp[, delay := as.numeric(trt == "delay")]
  d_tmp[, defer := as.numeric(trt == "defer")]
  X <- model.matrix(
    ~-1 + ppfev_std + delay + defer,
    data = d_tmp)
  
  ld_1 <- list(
    N_obs = nrow(d_tmp),
    N_id = length(unique(d_tmp$id)),
    y_obs = d_tmp$dur,
    P = ncol(X),
    X = X,
    id = d_tmp$id,
    pri_s_u = 1
  )
  
  d_tmp <- copy(d_cohort[state == "H"])
  d_tmp[, ppfev_std := ppfev_baseline - l_spec$ppfev_ref]
  X <- model.matrix(
    ~-1 + ppfev_std,
    data = d_tmp)
  
  ld_2 <- list(
    N_obs = nrow(d_tmp),
    N_id = length(unique(d_tmp$id)),
    y_obs = d_tmp$dur,
    P = ncol(X),
    X = X,
    id = d_tmp$id,
    pri_s_u = 1
  )
  
  output_dir_mcmc <- paste0(getwd(), "/tmp")
  foutname <- paste0(
    format(Sys.time(), format = "%Y%m%d%H%M%S"), "sim12")
  
  # # mcmc
  f_1_1 <- m1$sample(
    ld_1, iter_warmup = 500, iter_sampling = 500,
    parallel_chains = 1, chains = 1, refresh = 10, show_exceptions = T,
    max_treedepth = 11,
    output_dir = output_dir_mcmc,
    output_basename = foutname
  )
  f_1_1$summary(variables = c("shape", "b_0", "b", "u_a", "u_r"))
  
  f_1_2 <- m1$sample(
    ld_2, iter_warmup = 500, iter_sampling = 500,
    parallel_chains = 1, chains = 1, refresh = 10, show_exceptions = T,
    max_treedepth = 11,
    output_dir = output_dir_mcmc,
    output_basename = foutname
  )
  f_1_2$summary(variables = c("shape", "b_0", "b", "u_a", "u_r"))
  
  # laplace approx
  f_2_1_optim <- m1$optimize(data = ld_1, jacobian = TRUE)
  f_2_1 <- m1$laplace(data = ld_1, mode = f_2_1_optim, draws = 2000)
  f_2_1$summary(variables = c("shape", "b_0", "b", "u_a", "u_r"))
  
  f_2_2_optim <- m1$optimize(data = ld_2, jacobian = TRUE)
  f_2_2 <- m1$laplace(data = ld_2, mode = f_2_2_optim, draws = 2000)
  f_2_2$summary(variables = c("shape", "b_0", "b", "u_a", "u_r"))
  
 
  
}



score_change <- function(){
  
  library(data.table)
  library(ggplot2)
  
  

  d <- CJ(
    day = 0:28,
    prev_score = 0:10
  )  
  setorder(d, prev_score, day)
  d[prev_score %in% 0:2, prev_cat := "none (0-2)"]
  d[prev_score %in% 3:5, prev_cat := "mild (3-5)"]
  d[prev_score %in% 6:8, prev_cat := "mod (6-8)"]
  d[prev_score %in% 9:10, prev_cat := "sev (9-10)"]
  d[, prev_cat := factor(prev_cat, levels = c("none (0-2)", "mild (3-5)", "mod (6-8)", "sev (9-10)"))]
  
  # warping functions
  Hexp <- function(t, lambda){
    t * lambda
  }
  
  Sexp_warp <- function(t, tau, alpha, lambda, scale = 1){
    scale * exp(- (pmax(0, Hexp(t, lambda) - Hexp(tau, lambda)))^alpha )
  }
  
  # t <- 1:28
  # plot(t, round(Sexp_warp(t, 3, 2, 0.1, 2), 0))
  
  # 0 none
  # 1 none 
  # 2 none
  # 3 mild
  # 4 mild
  # 5 mild
  # 6 mod
  # 7 mod
  # 8 mod
  # 9 sev
  # 10 sev
  
  # tau is the threshold day from which decline is permitted
  # alpha is the steepness of decline (higher more steep)
  # lambda also influences steepness
  # scale is the starting point
  
  d[prev_score %in% 0,  delta_thresh := Sexp_warp(
    day, tau = 6, alpha = 2, lambda = 0.15, scale = 4)]
  d[prev_score %in% 1,  delta_thresh := Sexp_warp(day, 6, 2, 0.15, 3)]
  d[prev_score %in% 2,  delta_thresh := Sexp_warp(day, 6, 2, 0.15, 2)]
  
  d[prev_score %in% 3,  delta_thresh := Sexp_warp(day, 4, 2, 0.25, 3)]
  d[prev_score %in% 4,  delta_thresh := Sexp_warp(day, 4, 2, 0.25, 2)]
  d[prev_score %in% 5,  delta_thresh := Sexp_warp(day, 4, 2, 0.25, 1)]
  
  d[prev_score %in% 6,  delta_thresh := Sexp_warp(day, 3, 2.5, 0.25, 2)]
  d[prev_score %in% 7,  delta_thresh := Sexp_warp(day, 3, 2.5, 0.25, 1.5)]
  d[prev_score %in% 8,  delta_thresh := Sexp_warp(day, 3, 2.5, 0.25, 1)]
  
  d[prev_score %in% 9,  delta_thresh := Sexp_warp(day, 2, 2.5, 0.3, 0.5)]
  d[prev_score %in% 10,  delta_thresh := Sexp_warp(day, 2, 2.5, 0.3, 0.5)]
  
  d[, prev_score := factor(prev_score)]
  ggplot(
    d[day != 0], 
    aes(x = day, y = delta_thresh, col = prev_score, group = prev_score)) +
    geom_line() +
    scale_x_continuous("Day", breaks = seq(1, 28, by = 2)) +
    scale_y_continuous("Change in score from previous day") +
    scale_color_discrete("Previous days score") +
    facet_wrap(~prev_cat, ncol = 2) +
    theme_bw() +
    theme(
      legend.position = "bottom"
    ) +
    guides(col = guide_legend(byrow = T) )
#  
 
  
  
  
  
}
