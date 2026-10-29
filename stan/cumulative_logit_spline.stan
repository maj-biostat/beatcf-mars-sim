// Cumulative logistic (proportional-odds) regression for an ordinal outcome
// with a flexible (spline) time trend and treatment x time interactions.
//
// Design: cutpoints carry the "intercept" for a proportional-odds model, so
// the design matrix X below deliberately has NO intercept column. X contains:
//   - the natural-cubic-spline basis for `day` (main time effect, soc arm)
//   - that same spline basis multiplied by an indicator for arm == "dis"
//   - that same spline basis multiplied by an indicator for arm == "def"
// so the soc arm's time trajectory is the baseline spline, and the dis/def
// coefficients capture the *deviation* of each arm's trajectory from soc,
// flexibly over time (i.e. the treatment x time interaction).

data {
  int<lower=2> K;                      // number of ordinal categories (levels of `state`)
  int<lower=0> N;                      // number of observations (person-days)
  int<lower=1> P;                      // number of predictor columns in X
  matrix[N, P] X;                      // design matrix: [time spline | dis:time spline | def:time spline]
  array[N] int<lower=1, upper=K> y;    // ordinal outcome, 1-indexed (1 = least severe)
}

parameters {
  vector[P] beta;                      // spline / interaction coefficients
  ordered[K - 1] cutpoints;            // K-1 ordered cutpoints (proportional-odds thresholds)
}

model {
  // Weakly informative priors. beta lives on the log-odds scale so a
  // normal(0, 2.5) is fairly diffuse; the cutpoints prior is intentionally
  // a bit wider since it has to span K-1 thresholds. Consider replacing
  // the cutpoints prior with an induced-Dirichlet prior (Betancourt) if
  // prior predictive checks show it's pulling category probabilities in
  // an unintended direction.
  beta ~ normal(0, 2.5);
  cutpoints ~ student_t(3, 0, 5);

  y ~ ordered_logistic(X * beta, cutpoints);
}

generated quantities {
  vector[N] log_lik;     // for loo / model comparison
  array[N] int y_rep;    // posterior predictive draws

  {
    vector[N] eta = X * beta;
    for (n in 1:N) {
      log_lik[n] = ordered_logistic_lpmf(y[n] | eta[n], cutpoints);
      y_rep[n]   = ordered_logistic_rng(eta[n], cutpoints);
    }
  }
}
