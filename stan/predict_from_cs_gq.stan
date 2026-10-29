// Predict-only program for cmdstanr's mod$generate_quantities(). Does NOT
// refit anything - it reads beta / cuts / sigma_u from an already-fitted
// model's posterior draws (matched by name) and, for each retained draw,
// Monte-Carlo integrates over the random-intercept distribution to get
// the population-averaged state probability at each point of a new
// prediction grid. This replaces the R-side re_mat / cut_draws_tiled
// machinery entirely - same computation, done where the parameters
// natively live.

data {
  int<lower=2> K;
  int<lower=1> P;
  int<lower=1> N_grid;
  matrix[N_grid, P] X_grid;   // prediction design matrix (day x trt grid),
                              // built with the SAME saved spline knots
                              // used for the training X - still built in
                              // R, but only once, and only for the grid
  int<lower=1> M;             // inner MC reps to integrate over the
                              // random-intercept distribution
}

parameters {
  // Names/dims must match the fitted model so cmdstanr can bind values
  // from its posterior draws. u_raw / u from the original fit are not
  // needed here since we're integrating over the POPULATION distribution
  // of the random intercept, not using any particular subject's fitted
  // value - so they're simply omitted (cmdstanr only pulls what's
  // declared here).
  vector[P] beta;
  ordered[K - 1] cuts;
  real<lower=0> sigma_u;
}

generated quantities {
  // state_prob[g, k] = population-averaged P(state = k) at grid point g,
  // for this posterior draw.
  matrix[N_grid, K] state_prob;

  {
    vector[N_grid] eta_fixed = X_grid * beta;

    for (g in 1:N_grid) {
      vector[K] acc = rep_vector(0, K);

      for (m in 1:M) {
        real eta_sim = eta_fixed[g] + normal_rng(0, sigma_u);

        vector[K - 1] cum_p;
        for (k in 1:(K - 1)) {
          cum_p[k] = inv_logit(cuts[k] - eta_sim);
        }

        vector[K] p;
        p[1] = cum_p[1];
        for (k in 2:(K - 1)) {
          p[k] = cum_p[k] - cum_p[k - 1];
        }
        p[K] = 1 - cum_p[K - 1];

        acc += p;
      }

      state_prob[g] = to_row_vector(acc / M);
    }
  }
}

// ---------------------------------------------------------------------
// For the AR(1) model instead: replace `sigma_u` with `sigma_b` and
// `rho`, and replace `normal_rng(0, sigma_u)` with
// `normal_rng(0, sigma_b / sqrt(1 - rho^2))` (the AR(1) process's
// stationary marginal SD, as used in predict_category_probs_repeated_
// measures.R) - everything else is identical.
// ---------------------------------------------------------------------
