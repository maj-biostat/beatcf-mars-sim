// sim20-v02-marginal.stan
//
// Ordinal (proportional odds) longitudinal model, same structure and same
// p_score output as sim20-v01.stan, but 
//   1. the patient-level random intercept is integrated out by Gauss-Hermite
//      quadrature (so 23 parameters instead of ~600 + 23), and
//   2. the data are aggregated to a patient x (design cell, level) count matrix, 
//      where a design cell is a unique (arm, day) row of X. The expensive part 
//      of the likelihood is then evaluated once per cell x level x node, not 
//      once per observation. A is mostly zeros, so it is held sparse (CSR).
//
// Build the data with sim20_stan_agg() (not the raw long-format data).
// Q = number of quadrature nodes. Q = 7 is accurate while sigma_u is small
// (<~ 0.3); use Q = 15 or more if sigma_u could be large.
// No log_lik / y_rep / u are produced (there is no u): use v01 if a 
// posterior predictive check is needed.
// As m2, but the patient x (cell, level) count matrix is held sparse (CSR),
// which is the cheap way to do the aggregation.
data {
  int<lower=2> K;
  int<lower=1> N_id;
  // number of predictor columns in X
  int<lower=1> P;
  // number of unique keys in original design matrix
  int<lower=1> C;
  // design matrix composed of unique keys
  matrix[C, P] X_cell;
  // for each pt count of how many times each cell occurs
  matrix[N_id, C * K] A;
  // prediction grid for sop
  int<lower=1> N_grid;
  matrix[N_grid, P] X_grid;
  // nodes
  int<lower=1> Q;
  vector[Q] z;
  // weights
  vector<lower=0>[Q] w;
}
transformed data {
  row_vector[Q] log_w = log(w)';
  row_vector[Q] z_row = z';
  // A is about 95% zeros.
  int nnz = size(csr_extract_v(A));
  // compressed sparse row (CSR) form
  // A_w holds the 6,000 non-zero values
  vector[nnz] A_w = csr_extract_w(A);
  // column indices
  array[nnz] int A_v = csr_extract_v(A);
  // where each row starts
  array[N_id + 1] int A_u = csr_extract_u(A);
}
parameters {
  vector[P] b;
  ordered[K - 1] cuts;
  real<lower=0> sigma_u;
}
model {
  target += normal_lpdf(b | 0, 2.5);
  target += student_t_lpdf(cuts | 3, 0, 5);
  target += student_t_lpdf(sigma_u | 3, 0, 5);
  
  // the linear predictor for cell c if the pts intercept were \sigma·z_q
  matrix[C, Q] E = rep_matrix(X_cell * b, Q) + sigma_u * rep_matrix(z_row, C);
  // likelihood for the ordinal model
  matrix[C * K, Q] LP;
  {
    matrix[C, Q] prev = log_inv_logit(cuts[1] - E);
    LP[1:C] = prev;
    for (k in 2:(K - 1)) {
      matrix[C, Q] cur = log_inv_logit(cuts[k] - E);
      LP[((k - 1) * C + 1):(k * C)] = log_diff_exp(cur, prev);
      prev = cur;
    }
    LP[((K - 1) * C + 1):(K * C)] = log_inv_logit(E - cuts[K - 1]);
  }
  
  // A %*% LP done one node col at a time.
  matrix[N_id, Q] S;
  for (q in 1:Q) {
    // Sparse matrix multiplication
    S[:, q] = csr_matrix_times_vector(N_id, C * K, A_w, A_v, A_u, LP[:, q]);
  }
  
  // for each pt, likelihood over time points
  // S_iq = \sum_t log P(y_it | \eta_c(it) + \sigma·z_q)
  for (i in 1:N_id) target += log_sum_exp(S[i] + log_w);
}
generated quantities {
  matrix[N_grid, K] p_score;
  {
    matrix[N_grid, Q] Eg = rep_matrix(X_grid * b, Q) + sigma_u * rep_matrix(z_row, N_grid);
    matrix[N_grid, Q] prev = inv_logit(cuts[1] - Eg);
    p_score[:, 1] = prev * w;
    for (k in 2:(K - 1)) {
      matrix[N_grid, Q] cur = inv_logit(cuts[k] - Eg);
      p_score[:, k] = (cur - prev) * w;
      prev = cur;
    }
    p_score[:, K] = 1 - prev * w;
  }
}
