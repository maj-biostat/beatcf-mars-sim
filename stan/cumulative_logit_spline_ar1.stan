// Cumulative logistic (proportional-odds) regression with a flexible
// (spline) time trend, treatment x time interactions, and an AR(1)
// latent process per subject to account for the repeated-measures
// (longitudinal) structure.
//
// Requires a BALANCED panel: every subject observed at the same T
// consecutive time points (here, day = 0..T-1 for everyone). If your
// panel is unbalanced or has irregular spacing, this discrete-time AR(1)
// is not appropriate as written - see note at the bottom of the file.

data {
  int<lower=2> K;                       // number of ordinal categories
  int<lower=0> N;                       // number of observations (person-days)
  int<lower=1> P;                       // number of fixed-effect columns in X
  int<lower=1> N_id;                    // number of subjects
  int<lower=1> T;                       // number of time points per subject
  matrix[N, P] X;                       // fixed-effects design matrix (no intercept)
  array[N] int<lower=1, upper=K> y;     // ordinal outcome, 1-indexed
  array[N] int<lower=1, upper=N_id> id_idx;   // subject index for each row
  array[N] int<lower=1, upper=T> time_idx;    // time index (1..T) for each row
}

parameters {
  vector[P] beta;
  ordered[K - 1] cutpoints;

  matrix[N_id, T] b_raw;                // non-centered innovations for AR(1)
  real<lower=-1, upper=1> rho;          // AR(1) autocorrelation
  real<lower=0> sigma_b;                // innovation SD of the latent AR(1) process
}

transformed parameters {
  matrix[N_id, T] b;                    // subject x time latent AR(1) process

  b[, 1] = b_raw[, 1] * (sigma_b / sqrt(1 - square(rho)));  // stationary marginal SD
  for (t in 2:T) {
    b[, t] = rho * b[, t - 1] + sigma_b * b_raw[, t];
  }
}

model {
  vector[N] eta;

  beta     ~ normal(0, 2.5);
  cutpoints ~ student_t(3, 0, 5);
  to_vector(b_raw) ~ std_normal();
  sigma_b  ~ student_t(3, 0, 2.5);
  rho      ~ uniform(-1, 1);            // consider beta-ish prior favoring positive
                                          // persistence if that's substantively expected,
                                          // e.g. (rho + 1) / 2 ~ beta(2, 2)

  for (n in 1:N) {
    eta[n] = X[n] * beta + b[id_idx[n], time_idx[n]];
  }

  y ~ ordered_logistic(eta, cutpoints);
}

generated quantities {
  vector[N] log_lik;
  array[N] int y_rep;

  {
    vector[N] eta;
    for (n in 1:N) {
      eta[n] = X[n] * beta + b[id_idx[n], time_idx[n]];
      log_lik[n] = ordered_logistic_lpmf(y[n] | eta[n], cutpoints);
      y_rep[n]   = ordered_logistic_rng(eta[n], cutpoints);
    }
  }
}

// ---------------------------------------------------------------------
// To fall back to a random-intercept / compound-symmetry model instead:
// replace `matrix[N_id, T] b_raw / b`, `rho`, and the transformed
// parameters block with:
//
//   parameters { vector[N_id] u_raw; real<lower=0> sigma_u; ... }
//   transformed parameters { vector[N_id] u = u_raw * sigma_u; }
//   model {
//     u_raw ~ std_normal();
//     sigma_u ~ student_t(3, 0, 2.5);
//     for (n in 1:N) eta[n] = X[n] * beta + u[id_idx[n]];
//     ...
//   }
//
// i.e. drop the `time_idx` dependence entirely - a single scalar per
// subject instead of a per-subject trajectory. See
// cumulative_logit_spline_cs.stan for the complete file.
// ---------------------------------------------------------------------
