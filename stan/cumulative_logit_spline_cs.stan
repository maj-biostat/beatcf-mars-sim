// Cumulative logistic (proportional-odds) regression with a flexible
// (spline) time trend, treatment x time interactions, and a per-subject
// random intercept to account for repeated measures.
//
// This is the compound-symmetry special case: it assumes the same
// within-subject correlation between ANY two time points, regardless of
// how far apart they are. Compare against cumulative_logit_spline_ar1.stan
// (which lets correlation decay with lag) via `log_lik` / LOO.

data {
  int<lower=2> K;
  int<lower=0> N;
  int<lower=1> P;
  int<lower=1> N_id;
  matrix[N, P] X;
  array[N] int<lower=1, upper=K> y;
  array[N] int<lower=1, upper=N_id> id_idx;   // subject index for each row
}

parameters {
  vector[P] beta;
  ordered[K - 1] cutpoints;

  vector[N_id] u_raw;         // non-centered subject-level random intercepts
  real<lower=0> sigma_u;      // between-subject SD
}

transformed parameters {
  vector[N_id] u = u_raw * sigma_u;
}

model {
  vector[N] eta;

  beta      ~ normal(0, 2.5);
  cutpoints ~ student_t(3, 0, 5);
  u_raw     ~ std_normal();
  sigma_u   ~ student_t(3, 0, 2.5);

  for (n in 1:N) {
    eta[n] = X[n] * beta + u[id_idx[n]];
  }

  y ~ ordered_logistic(eta, cutpoints);
}

generated quantities {
  vector[N] log_lik;
  array[N] int y_rep;

  {
    vector[N] eta;
    for (n in 1:N) {
      eta[n] = X[n] * beta + u[id_idx[n]];
      log_lik[n] = ordered_logistic_lpmf(y[n] | eta[n], cutpoints);
      y_rep[n]   = ordered_logistic_rng(eta[n], cutpoints);
    }
  }
}
