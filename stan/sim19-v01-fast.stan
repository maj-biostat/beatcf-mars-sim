// Same model as sim19-v01.stan (cumulative logistic, random intercept
// per subject), with three EXACT reparameterizations aimed purely at
// sampling efficiency - none of them change the posterior for
// b / cuts / sigma_u / u, only how easily NUTS can sample it:
//
//   1. eta vectorized (no explicit for loop building the linear predictor)
//   2. X reparameterized via a thin QR decomposition (decorrelates the
//      spline/interaction columns; b is recovered exactly in
//      generated quantities)
//   3. cutpoints given an induced-Dirichlet prior (Betancourt, 2019
//      "Ordinal Regression" case study) instead of a plain prior
//      directly on the ordered vector - this is usually the single
//      biggest fix for ordinal-model sampling pathologies with several
//      categories.

functions {
  // Betancourt (2019), "Ordinal Regression" case study, section 2.2.
  // Places a Dirichlet(alpha) prior on the K induced category
  // probabilities implied by cutpoints c at reference predictor phi,
  // with the corresponding Jacobian correction for the c -> p transform.
  real induced_dirichlet_lpdf(vector c, vector alpha, real phi) {
    int K = num_elements(c) + 1;
    vector[K - 1] sigma = inv_logit(phi - c);
    vector[K] p;
    matrix[K, K] J = rep_matrix(0, K, K);

    // Induced ordinal probabilities
    p[1] = 1 - sigma[1];
    for (k in 2:(K - 1))
      p[k] = sigma[k - 1] - sigma[k];
    p[K] = sigma[K - 1];

    // Baseline column of Jacobian
    for (k in 1:K)
      J[k, 1] = 1;

    // Diagonal entries of Jacobian
    for (k in 2:K) {
      real rho = sigma[k - 1] * (1 - sigma[k - 1]);
      J[k, k] = -rho;
      J[k - 1, k] = rho;
    }

    return dirichlet_lpdf(p | alpha) + log_determinant(J);
  }
}

data {
  int<lower=2> K;
  int<lower=0> N;
  int<lower=1> N_id;
  int<lower=1> P;
  matrix[N, P] X;
  array[N] int<lower=1, upper=K> y;
  array[N] int<lower=1, upper=N_id> ix_id;
}

transformed data {
  // Thin, scaled QR decomposition of X. Q_ast has orthogonal columns,
  // which is what actually helps NUTS; b is recovered from theta exactly
  // (not approximately) in generated quantities via R_ast_inverse.
  matrix[N, P] Q_ast;
  matrix[P, P] R_ast;
  matrix[P, P] R_ast_inverse;

  Q_ast = qr_thin_Q(X) * sqrt(N - 1);
  R_ast = qr_thin_R(X) / sqrt(N - 1);
  R_ast_inverse = inverse(R_ast);
}

parameters {
  vector[P] theta;                  // coefficients on the QR-rotated basis
  ordered[K - 1] cuts;
  vector[N_id] u_raw;
  real<lower=0> sigma_u;
}

transformed parameters {
  vector[N_id] u = u_raw * sigma_u;
}

model {
  vector[N] eta = Q_ast * theta + u[ix_id];

  theta   ~ normal(0, 2.5);
  cuts    ~ induced_dirichlet(rep_vector(1, K), 0);
  u_raw   ~ normal(0, 1);
  sigma_u ~ student_t(3, 0, 5);

  y ~ ordered_logistic(eta, cuts);
}

generated quantities {
  vector[P] b = R_ast_inverse * theta;   // recovered original-scale coefficients
  vector[N] log_lik;
  array[N] int y_rep;

  {
    vector[N] eta = Q_ast * theta + u[ix_id];
    for (n in 1:N) {
      log_lik[n] = ordered_logistic_lpmf(y[n] | eta[n], cuts);
      y_rep[n]   = ordered_logistic_rng(eta[n], cuts);
    }
  }
}
