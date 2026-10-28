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
  
  // grid for prediction - in order to compute the occupancy probs and from 
  // their the expected time in each state, we need to have the marginal prob 
  // on each day, not just the subset that we observe 
  int<lower=1> N_grid;
  // prediction design matrix (day x trt grid), which nees to be setup the
  // SAME way as X
  matrix[N_grid, P] X_grid;   
  // inner MC reps to integrate over the random-intercept distribution
  // you cannot just set the re to zero or take a single draw, we need to sample
  // from an adequately sized population
  int<lower=1> M;             
                              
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
  
  eta = X * b + u[ix_id];
  target += ordered_logistic_lpmf(y | eta, cuts);
}

generated quantities {
  vector[N] log_lik;
  array[N] int y_rep;

  {
    vector[N] eta = X * b + u[ix_id];
    for (n in 1:N) {
      log_lik[n] = ordered_logistic_lpmf(y[n] | eta[n], cuts);
      y_rep[n]   = ordered_logistic_rng(eta[n], cuts);
    }
  }
  
  
  
  // p_score[g, k] = population-averaged P(state = k) at grid point g,
  // for this posterior draw.
  matrix[N_grid, K] p_score;

  {
    vector[N_grid] eta_fixed = X_grid * b;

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

      p_score[g] = to_row_vector(acc / M);
    }
  }
  
}
