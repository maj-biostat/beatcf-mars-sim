# From Damiano 2017 - hmm stan tutorial

library(data.table)
library(ggplot2)
library(patchwork)

A_control <- matrix(
  c(
    # From NONE
    0.88, 0.10, 0.015, 0.005,
    # From MILD
    0.20, 0.65, 0.13, 0.02,
    # From MODERATE
    0.08, 0.30, 0.50, 0.12,
    # From SEVERE
    0.02, 0.08, 0.40, 0.50
  ), nrow = 4, byrow = TRUE
)
A_active <- matrix(
  c(
    # From NONE
    0.78, 0.18, 0.03, 0.01,
    # From MILD
    0.12, 0.62, 0.22, 0.04,
    # From MODERATE
    0.04, 0.24, 0.56, 0.16,
    # From SEVERE
    0.01, 0.05, 0.39, 0.55
  ), nrow = 4, byrow = TRUE
)
pi1 <- c(
  0.35, # none
  0.60, # mild
  0.05, # moderate
  0.00 # severe
)

simulate_states <- function(
    T_length,
    pi1,
    A
    ) {
  
  K <- length(pi1)
  
  z <- integer(T_length)
  
  z[1] <- sample(1:K,  size = 1, prob = pi1)
  
  for(t in 2:T_length){
    z[t] <- sample(1:K, size = 1, prob = A[z[t-1], ])
  }
  z
}

simulate_states(T_length = 28, pi1 = pi1, A = A_control)
simulate_states(T_length = 28, pi1 = pi1, A = A_active)

# just to check proportion in each state over time by group
simulate_trial <- function(
    N_pt = 300,
    T_length = 28,
    arm = 1
    ) {
  
  out <- vector("list", N_pt)
  
  A <- A_control
  if(arm == 2){
    A <- A_active
  }
  
  i <- 1
  for(i in seq_len(N_pt)) {
    
    out[[i]] <- data.table(
      id = i,
      arm = arm,
      day = seq_len(T_length),
      
      state = simulate_states(
        T_length = T_length,
        pi1 = pi1,
        A = A
      )
    )
  }
  
  do.call(rbind, out)
}

N_pt = 300; T_length = 28; arm = 1
d_0 <- as.data.table(simulate_trial(N_pt, T_length, arm = 1))
N_pt = 300; T_length = 28; arm = 2
d_1 <- as.data.table(simulate_trial(N_pt, T_length, arm = 2))
# All pt
d <- rbind(d_0, d_1)




# Summarise data
d_grid <- CJ(arm = 1:2, day = 1:28, state = 1:4)
d_tbl <- d[, .N, keyby = .(arm, day, state)]
d_tbl <- base::merge(d_grid, d_tbl, all.x = T, by = c("arm", "day", "state"))
d_tbl[is.na(N), N := 0]

d_tbl[, total := sum(N), keyby = .(arm, day)]
d_tbl[, p_obs := N/total]

# observed distribution over states by day
dcast(d_tbl[state == 1 & day %in% c(1, 7, 14, 21, 28)], day ~ state + arm, value.var = "p_obs")






