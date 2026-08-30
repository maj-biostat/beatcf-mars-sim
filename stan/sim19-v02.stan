functions {
  // Log-likelihood of the ordinal outcome as a function of the latent
  // subject-level random intercepts theta (theta[i] = u_i for subject i).
  // Everything after theta is data/parameters passed through unchanged;
  // Stan differentiates through beta and cutpoints via the adjoint method
  // even though they sit "outside" the Laplace marginalization.
  real ordinal_re_ll(vector theta, array[] int y, matrix X, vector b,
                      vector cuts, array[] int ix_id) {
    int N = size(y);
    real ll = 0;
    for (i in 1:N) {
      real eta_n = X[i] * b + theta[ix_id[i]];
      ll += ordered_logistic_lpmf(y[i] | eta_n, cuts);
    }
    return ll;
  }

  // Prior covariance of theta: iid N(0, sigma_u^2), i.e. compound
  // symmetry. Diagonal - the Hessian of ordinal_re_ll w.r.t. theta is
  // also exactly diagonal (no two subjects share a latent parameter),
  // so hessian_block_size = 1.
  matrix iid_normal_K(real sigma_u, int N_id) {
    return diag_matrix(rep_vector(square(sigma_u), N_id));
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
  int hessian_block_size = N_id;
}

parameters {
  // spline / interaction coefficients
  vector[P] b;                      
  // K-1 ordered cutpoints (proportional-odds thresholds)
  ordered[K - 1] cuts;            
         
  // between-subject SD
  real<lower=0> sigma_u;      
}

model {
  
  target += normal_lpdf(b | 0, 2.5);
  target += student_t_lpdf(cuts | 3, 0, 5);
  target += student_t_lpdf(sigma_u | 3, 0, 5);
  
  
  // Approximate marginal log-likelihood, integrating theta (the N_id
  // random intercepts) out of the joint density via a Laplace
  // approximation centered at the conditional mode of theta | beta,
  // cutpoints, sigma_u.
  //
  // Arguments (verify order/names against your installed version):
  //   ll_function, (data/params for ll_function),
  //   theta_init (optional - starting guess for the inner Newton solve),
  //   K_function, (args for K_function),
  //   tol, max_steps, hessian_block_size, solver, max_steps_linesearch
  target += laplace_marginal(
    ordinal_re_ll, (y, X, b, cuts, ix_id),
    hessian_block_size,
    iid_normal_K, (sigma_u, N_id)
  );
  
}

generated quantities {
  // Companion RNG to draw theta (the u_i) from its Laplace-approximated
  // conditional posterior, for use in prediction/diagnostics. Exact
  // function name is unconfirmed for your installed version - check the
  // reference manual (search for the laplace_*_rng entry next to
  // laplace_marginal_tol in the docs for your CmdStan version).
  //
  // vector[N_id] u = laplace_latent_rng(
  //   ordinal_re_ll, (y, X, b, cuts, ix_id),
  //   hessian_block_size,
  //   iid_normal_K, (sigma_u, N_id)
  // );
  //
  // For the population-averaged prediction script from before, note you
  // don't actually need per-subject u draws at all: that script only
  // ever uses sigma_u (the marginal SD) to Monte-Carlo-integrate over
  // the random-effect distribution, so
  // predict_category_probs_repeated_measures.R works unchanged against
  // this fit with model_type <- "cs" - just point it at this fit object.
}
