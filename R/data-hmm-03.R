library(data.table)

sim_hmm_symptoms <- function(
    N = 300,
    n_days = 28,
    seed = NULL,
    
    # treatment allocation
    trt_prob = c(
      soc         = 1/3,
      discontinue = 1/3,
      defer       = 1/3
    ),
    
    # cumulative logit cut-points for latent state
    # None | Mild | Moderate | Severe
    cutpoints = c(-2.0, -0.5, 1.0),
    
    # transition model
    beta = list(
      intercept = 0,
      
      # effect of previous latent state
      # increasing values imply greater persistence / severity
      prev_state = c(
        none     = 0.0,
        mild     = 1.0,
        moderate = 2.0,
        severe   = 3.0
      ),
      
      # general improvement over time
      time = -0.10,
      
      # treatment effects relative to SOC
      trt = c(
        soc         = 0.0,
        discontinue = 0.15,
        defer       = 0.10
      ),
      
      # treatment-specific modification of recovery
      # positive values = slower improvement than SOC
      trt_time = c(
        soc         = 0.000,
        discontinue = 0.010,
        defer       = 0.005
      ),
      
      # patient-level heterogeneity
      sd_re = 0.60
    ),
    
    # baseline latent state probabilities
    baseline_prob = c(
      none     = 0.05,
      mild     = 0.20,
      moderate = 0.30,
      severe   = 0.45
    ),
    
    # observation model:
    # distribution of observed 0--10 score conditional on latent state
    obs_mean = c(
      none     = 0.5,
      mild     = 3.0,
      moderate = 6.0,
      severe   = 8.5
    ),
    
    obs_sd = c(
      none     = 0.8,
      mild     = 1.2,
      moderate = 1.4,
      severe   = 1.0
    )
) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  state_levels <- c(
    "none",
    "mild",
    "moderate",
    "severe"
  )
  
  K <- length(state_levels)
  
  stopifnot(length(cutpoints) == K - 1)
  
  # ------------------------------------------------------------
  # Helper: probabilities from cumulative logit model
  # ------------------------------------------------------------
  
  state_probs <- function(eta, cutpoints) {
    
    cum_prob <- plogis(cutpoints - eta)
    
    c(
      cum_prob[1],
      diff(cum_prob),
      1 - cum_prob[length(cum_prob)]
    )
  }
  
  
  # ------------------------------------------------------------
  # Patient-level data
  # ------------------------------------------------------------
  
  d_patient <- data.table(
    id = seq_len(N),
    
    trt = sample(
      names(trt_prob),
      size = N,
      replace = TRUE,
      prob = trt_prob
    ),
    
    re = rnorm(
      N,
      mean = 0,
      sd = beta$sd_re
    )
  )
  
  
  # ------------------------------------------------------------
  # Longitudinal data
  # ------------------------------------------------------------
  
  d <- d_patient[
    ,
    .(day = 0:n_days),
    by = .(id, trt, re)
  ]
  
  
  # ------------------------------------------------------------
  # Baseline latent state
  # ------------------------------------------------------------
  
  d[
    day == 0,
    latent_state :=
      sample(
        state_levels,
        size = .N,
        replace = TRUE,
        prob = baseline_prob
      )
  ]
  
  
  # ------------------------------------------------------------
  # Simulate latent Markov process
  # ------------------------------------------------------------
  
  for (tt in seq_len(n_days)) {
    
    d[
      day == tt,
      prev_state := d[
        day == tt - 1,
        latent_state
      ]
    ]
    
    d[
      day == tt,
      eta :=
        beta$intercept +
        beta$prev_state[prev_state] +
        beta$time * day +
        beta$trt[trt] +
        beta$trt_time[trt] * day +
        re
    ]
    
    d[
      day == tt,
      latent_state := mapply(
        function(x) {
          
          p <- state_probs(
            eta = x,
            cutpoints = cutpoints
          )
          
          sample(
            state_levels,
            size = 1,
            prob = p
          )
          
        },
        eta
      )
    ]
  }
  
  
  # ------------------------------------------------------------
  # Convert latent state to numeric ordering
  # ------------------------------------------------------------
  
  d[
    ,
    latent_state_num :=
      match(
        latent_state,
        state_levels
      ) - 1L
  ]
  
  
  # ------------------------------------------------------------
  # Observation model
  #
  # Generate continuous latent symptom intensity, then round
  # and truncate to the observed 0--10 scale.
  # ------------------------------------------------------------
  
  d[
    ,
    symptom_score_cont :=
      rnorm(
        .N,
        mean = obs_mean[latent_state],
        sd = obs_sd[latent_state]
      )
  ]
  
  d[
    ,
    symptom_score :=
      pmin(
        10L,
        pmax(
          0L,
          as.integer(
            round(symptom_score_cont)
          )
        )
      )
  ]
  
  
  # ------------------------------------------------------------
  # Clean up temporary variables
  # ------------------------------------------------------------
  
  setorder(d, id, day)
  
  d[
    ,
    c(
      "prev_state",
      "eta",
      "symptom_score_cont"
    ) := NULL
  ]
  
  return(d[])
}



d_sim <- sim_hmm_symptoms(
  N = 300,
  n_days = 28,
  seed = 123
)

d_fig <- d_sim[, .(
  mu = mean(symptom_score)
), keyby = .(trt, day)]

ggplot(d_fig, aes(x = day, y = mu)) +
  geom_point() +
  geom_line() +
  facet_wrap(~trt, ncol = 1)



