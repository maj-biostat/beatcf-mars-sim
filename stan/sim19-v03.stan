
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
  // number of ordinal categories (levels of `state`)
  int<lower=2> K;          
  // number of observations (person-days)
  int<lower=0> N;  
  // num unique ids
  int<lower=1> N_id;
  // number of predictor columns in X
  int<lower=1> P;    
  // design matrix: [time spline | dis:time spline | def:time spline]
  matrix[N, P] X;          
  // ordinal outcome, 1-indexed (1 = least severe)
  array[N] int<lower=1, upper=K> y;    
  // subject index for each row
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
  // spline / interaction coefficients
  vector[P] theta;                      
  // K-1 ordered cutpoints (proportional-odds thresholds)
  ordered[K - 1] cuts;            
  
  // non-centered subject-level random intercepts
  vector[N_id] u_raw;         
  // between-subject SD
  real<lower=0> sigma_u;      
}

transformed parameters {
  vector[N_id] u = u_raw * sigma_u;
}

model {
  
  target += normal_lpdf(theta | 0, 2.5);
  target +=  induced_dirichlet_lpdf(cuts | rep_vector(1, K), 0);
  target += normal_lpdf(u_raw | 0, 1);
  target += student_t_lpdf(sigma_u | 3, 0, 5);

  vector[N] eta = Q_ast * theta + u[ix_id];
  target += ordered_logistic_lpmf(y | eta, cuts);
}

generated quantities {
  
  // recovered original-scale coefficients
  vector[P] b = R_ast_inverse * theta;   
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
