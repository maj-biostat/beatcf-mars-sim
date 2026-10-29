
functions {
  vector normalize(vector x) {
    return x / sum(x);
  }
}

data {
  int<lower=1> T;                   // number of observations (length)
  int<lower=1> K;                   // number of hidden states
  int<lower=1> M;                   // number of observed states
  array[T] real y;                  // observations
}

parameters {
  // Discrete state model
  simplex[K] pi1;                   // initial state probabilities
  array[K] simplex[K] A;            // transition probabilities
                                    // A[i][j] = p(z_t = j | z_{t-1} = i)

  // Prob of each observed state given latent state
  array[K] simplex[M] B;
}

transformed parameters {
  
  array[T] vector[K] logalpha;
  
  { // Forward algorithm log p(z_t = j | y_{1:t}) filtering
    array[K] real accumulator;

    // initial time point
    logalpha[1] = log(pi1) + + categorical_lpmf(y[1] | B[1]);

    // for each T there are K*K operations:
    for (t in 2:T) {
      for (j in 1:K) { // j = current (t)
        for (i in 1:K) { // i = previous (t-1)
          // Murphy (2012) p. 609 eq. 17.48
          // belief state + transition prob + local evidence at t
          accumulator[i] = logalpha[t-1, i] + log(A[i, j]) + categorical_lpmf(y[t] | B[j]);
          }
      logalpha[t, j] = log_sum_exp(accumulator);
      }
    }
  } // Forward
}

model {
  
  target += log_sum_exp(logalpha[T]); 
}

