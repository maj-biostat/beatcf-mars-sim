// Same model as sim19-v01-fast.stan, with the likelihood computation
// sharded across threads within each chain via reduce_sum. This is
// genuine parallelism (distributes the N=14000-term log-likelihood sum
// across cores), not an approximation - orthogonal to, and stackable
// with, the vectorization/QR/induced-Dirichlet changes above.
//
// To use:
//   - compile with cpp_options = list(stan_threads = TRUE) in cmdstanr
//   - set options(mc.cores = ...) / threads_per_chain when sampling
//   - set the environment variable STAN_NUM_THREADS or pass
//     threads_per_chain = <n> to mod$sample()
//   - grainsize = 1 lets Stan choose partition sizes automatically;
//     tune upward (e.g. N / (4 * threads_per_chain)) if profiling shows
//     scheduling overhead dominating for your thread count.

functions {

  // Partial sum over a slice [start, end] of observations. y_slice is
  // the automatically-sliced argument; everything else is passed
  // through unchanged to every shard.
  real partial_ll_lpmf(array[] int y_slice, int start, int end,
                        matrix Q_ast, vector theta, vector u,
                        array[] int ix_id, vector cuts) {
                          
    int n_slice = end - start + 1;
    vector[n_slice] eta;
    
    for (i in 1:n_slice) {
      int n = start + i - 1;
      eta[i] = Q_ast[n] * theta + u[ix_id[n]];
    }
    
    return ordered_logistic_lpmf(y_slice | eta, cuts);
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
  int<lower=1> grainsize;  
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
  target += student_t_lpdf(cuts | 3, 0, 5);
  target += normal_lpdf(u_raw | 0, 1);
  target += student_t_lpdf(sigma_u | 3, 0, 5);

  // vector[N] eta = Q_ast * theta + u[ix_id];
  // target += ordered_logistic_lpmf(y | eta, cuts);
  
  target += reduce_sum(partial_ll_lupmf, y, grainsize,
                        Q_ast, theta, u, ix_id, cuts);
                        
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
