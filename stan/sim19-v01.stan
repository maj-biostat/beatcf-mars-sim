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

parameters {
  // spline / interaction coefficients
  vector[P] b;                      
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
  
  
  
  vector[N] eta;
  
  target += normal_lpdf(b | 0, 2.5);
  
  // or induced dirichlet per betancourt if this is problemo.
  target += student_t_lpdf(cuts | 3, 0, 5);
  
  target += normal_lpdf(u_raw | 0, 1);
  target += student_t_lpdf(sigma_u | 3, 0, 5);
  
  
  for (i in 1:N) {
    eta[i] = X[i] * b + u[ix_id[i]];
  }
  
  target += ordered_logistic_lpmf(y | eta, cuts);
  
}

generated quantities {
  vector[N] log_lik;
  array[N] int y_rep;

  {
    vector[N] eta;
    for (n in 1:N) {
      eta[n] = X[n] * b + u[ix_id[n]];
      log_lik[n] = ordered_logistic_lpmf(y[n] | eta[n], cuts);
      y_rep[n]   = ordered_logistic_rng(eta[n], cuts);
    }
  }
}
