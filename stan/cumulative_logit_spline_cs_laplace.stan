// Cumulative logistic (proportional-odds) regression with a flexible
// (spline) time trend, treatment x time interactions, and a per-subject
// random intercept - marginalized via Stan's embedded Laplace
// approximation instead of sampled directly with NUTS.
//
// REQUIRES CmdStan >= 2.39 (embedded Laplace approximation feature).
// Function names/argument order for this feature are very recently
// stabilized - verify laplace_marginal_tol's exact signature against
// the reference manual for your installed CmdStan version before
// relying on this. Recommend benchmarking against
// cumulative_logit_spline_cs.stan (plain NUTS) on a subsample of ids
// before committing to a full run - see accompanying notes.

functions {
  // Log-likelihood of the ordinal outcome as a function of the latent
  // subject-level random intercepts theta (theta[i] = u_i for subject i).
  // Everything after theta is data/parameters passed through unchanged;
  // Stan differentiates through beta and cutpoints via the adjoint method
  // even though they sit "outside" the Laplace marginalization.
  real ordinal_re_ll(vector theta, array[] int y, matrix X, vector beta,
                      vector cutpoints, array[] int id_idx) {
    int N = size(y);
    real ll = 0;
    for (n in 1:N) {
      real eta_n = X[n] * beta + theta[id_idx[n]];
      ll += ordered_logistic_lpmf(y[n] | eta_n, cutpoints);
    }
    return ll;
  }

  // Prior covariance of theta: iid N(0, sigma_u^2), i.e. compound
  // symmetry. Diagonal - the Hessian of ordinal_re_ll w.r.t. theta is
  // also exactly diagonal (no two subjects share a latent parameter),
  // so hessian_block_size = 1 below is the correct, cheapest setting.
  matrix iid_normal_K(real sigma_u, int N_id) {
    return diag_matrix(rep_vector(square(sigma_u), N_id));
  }
}

data {
  int<lower=2> K;
  int<lower=0> N;
  int<lower=1> P;
  int<lower=1> N_id;
  matrix[N, P] X;
  array[N] int<lower=1, upper=K> y;
  array[N] int<lower=1, upper=N_id> id_idx;
}

parameters {
  vector[P] beta;
  ordered[K - 1] cutpoints;
  real<lower=0> sigma_u;
  // NOTE: no `u` / theta declared here - it is marginalized out by the
  // embedded Laplace approximation rather than sampled by NUTS.
}

model {
  beta      ~ normal(0, 2.5);
  cutpoints ~ student_t(3, 0, 5);
  sigma_u   ~ student_t(3, 0, 2.5);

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
  target += laplace_marginal_tol(
    ordinal_re_ll, (y, X, beta, cutpoints, id_idx),
    rep_vector(0.0, N_id),
    iid_normal_K, (sigma_u, N_id),
    1e-6, 100, 1, 1, 0
  );
}

generated quantities {
  // Companion RNG to draw theta (the u_i) from its Laplace-approximated
  // conditional posterior, for use in prediction/diagnostics. Exact
  // function name is unconfirmed for your installed version - check the
  // reference manual (search for the laplace_*_rng entry next to
  // laplace_marginal_tol in the docs for your CmdStan version).
  //
  // vector[N_id] u = laplace_latent_tol_rng(
  //   ordinal_re_ll, (y, X, beta, cutpoints, id_idx),
  //   rep_vector(0.0, N_id),
  //   iid_normal_K, (sigma_u, N_id),
  //   1e-6, 100, 1, 1, 0
  // );
  //
  // For the population-averaged prediction script from before, note you
  // don't actually need per-subject u draws at all: that script only
  // ever uses sigma_u (the marginal SD) to Monte-Carlo-integrate over
  // the random-effect distribution, so
  // predict_category_probs_repeated_measures.R works unchanged against
  // this fit with model_type <- "cs" - just point it at this fit object.
}
