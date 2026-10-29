# From Damiano 2017 - hmm stan tutorial

library(data.table)
library(ggplot2)
library(patchwork)


# helper function to produce simplex of length T_length
runif_simplex <- function(T_length) {
  # runif produces rv b/w 0 and 1, then -log gives us 
  # something b/w 0 and Inf
  x <- -log(runif(T_length))
  # produce the simplex by making the rvs to sum to one
  # with each element b/w 0 and 1
  x / sum(x)
}


hmm_generate <- function(K, T_length) {
  
  # 1. Parameters
  # initial distribution
  pi1 <- runif_simplex(K)
  # transition matrix (simplex rows)
  # prob of being in given state conditional on current state
  # each row is a simplex
  A <- t(replicate(K, runif_simplex(K)))
  # mean and sd for obs variable conditional on current state
  mu <- sort(rnorm(K, 10 * 1:K, 1))
  sigma <- abs(rnorm(K))
  
  # 2. Hidden path - latent variable progression
  z <- vector("numeric", T_length)
  # hidden state at time 1
  z[1] <- sample(1:K, size = 1, prob = pi1)
  # state at each subsequent timepoint conditional on current state
  # first order markov
  for (t in 2:T_length){
    z[t] <- sample(1:K, size = 1, prob = A[z[t - 1], ])  
  }
    
  # 3. Observations - continuous measure that we actually get to observe
  y <- vector("numeric", T_length)
  for (t in 1:T_length){
    y[t] <- rnorm(1, mu[z[t]], sigma[z[t]])
  }
    
  list(
    y = y, 
    z = z,
    theta = list(
      pi1 = pi1, A = A,
      mu = mu, sigma = sigma)
    )
}

# Parameters

# pi1 gives the initial distribution of latent state and has K params, 
# namely a probability for each state.
# A is the transition matrix for the state transition and has K x K params




# number of states
K <- 3
# number of timepoints
T_length <- 30

l <- hmm_generate(K = 3, T_length = T_length)

hmm_init <- function(K, y) {
  clasif <- kmeans(y, K)
  init.mu <- by(y, clasif$cluster, mean)
  init.sigma <- by(y, clasif$cluster, sd)
  init.order <- order(init.mu)
  list(
    mu = init.mu[init.order],
    sigma = init.sigma[init.order]
  )
}

l_mod <- list()
l_mod$T <- length(l$y)
l_mod$K <- K
l_mod$y <- l$y

m_1 <- cmdstanr::cmdstan_model("stan/hmm-01.stan")

f_1 <- m_1$sample(
  l_mod,
  iter_warmup = 1000, iter_sampling = 1000,
  parallel_chains = 1, chains = 1,
  refresh = 100, show_exceptions = T,
  max_treedepth = 11
)

f_1
f_1$summary(variables = "pi1")
l$theta$pi1
f_1$summary(variables = "A")
l$theta$A
f_1$summary(variables = "mu")
l$theta$mu
f_1$summary(variables = "sigma")
l$theta$sigma

# most probable path
f_1$summary(variables = "zstar")
# 
alpha <- f_1$draws(variables = "alpha", format = "matrix")
alpha_med <- colMeans(alpha)
# 

zstar <- f_1$draws(variables = "zstar", format = "matrix")
zstar_med <- apply(zstar, 2, median)

d_fig <- data.table(
  time = 1:l_mod$T,
  y = l_mod$y,
  zstar_med = zstar_med
)
p_1 <- ggplot(d_fig, aes(x = time, y = y)) +
  geom_point() +
  geom_line() +
  scale_x_continuous("", breaks = 0:l_mod$T)
#
p_2 <- ggplot(d_fig, aes(x = time, y = zstar_med)) +
  geom_point() +
  geom_line() +
  scale_x_continuous("", breaks = 0:l_mod$T)
p_1 /p_2

plot(1:l_mod$T, l_mod$y, type = "l")
plot(1:l_mod$T, zstar_med)
