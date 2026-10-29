functions {

  // Log-logistic AFT uses change of variables to make life a lot simpler. 
  // Instead of dealing with f(t) we deal with f(t) via a jacobian adjusted 
  // version of f_epsi(z).
  
  // For log-logistic AFT: 
  // log(T) = mu + sigma * eps, 
  // eps ~ standard logistic
  // <=> T | mu, sigma is log-logistic with log-scale location mu, scale sigma.
  
  // Let z = (log(t) - mu) / sigma.
  // CDF:      F(t) = expit(z) = inv_logit(z)
  // log pdf:  
  //           More directly, using the logistic distribution of eps:
  //           log f(t) = logistic_lpdf(eps | 0, 1) - log(t) - log(sigma)
  //           (Jacobian: eps = (log t - mu)/sigma, d(eps)/dt = 1/(t*sigma))
  
  // log survival:   log S(t) = log1m_inv_logit(z)   [stable complement]
  // log CDF:        log F(t) = log_inv_logit(z)     [stable]

  real loglogistic_lpdf_aft(real t, real mu, real sigma) {
    real eps = (log(t) - mu) / sigma;
    // logistic_lpdf(eps | 0, 1) = -eps - 2*log1p(exp(-eps)), but use Stan's
    // built-in for numerical stability (handles both tails via log1p_exp).
    return logistic_lpdf(eps | 0, 1) - log(t) - log(sigma);
  }

  real loglogistic_lcdf_aft(real t, real mu, real sigma) {
    real eps = (log(t) - mu) / sigma;
    return log_inv_logit(eps);       // stable log F(t)
  }

  real loglogistic_lccdf_aft(real t, real mu, real sigma) {
    real eps = (log(t) - mu) / sigma;
    return log1m_inv_logit(eps);     // stable log S(t) = log(1 - F(t))
  }
  
  // loglogistic_lccdf_aft is not called inside the model block (the
  // likelihood is built entirely from log_F1/log_F2 = log_inv_logit(eps) and
  // their complements taken implicitly via 1-exp(logF) where needed), 
  
  // It is retained here as a general-purpose marginal survival primitive
  // in case we need it for generated quantities.

  // Map log-logistic margin to standard-normal copula scale:
  // w = Phi^{-1}( F(t) ).  
  // We need this from log F(t) (a negative number, possibly very negative in 
  // the lower tails) without ever forming F(t) = exp(logF) when logF is 
  // very negative (which could lead to underflow -> w = -Inf).
  
  // inv_Phi() in Stan accepts a probability in (0,1); but to keep this stable
  // for extreme tail probabilities we clamp the *probability*, not the log
  // probability, to a safe open interval. 
  // inv_Phi(p) for p < ~1e-300 or p > 1 - 1e-16 will return +/-Inf or NaN
  // due to floating point limits, which then frigs the copula density.
  real safe_inv_Phi_from_logp(real log_p) {
    real p = exp(log_p);
    real p_clamped = fmin(fmax(p, 1e-15), 1 - 1e-15);
    return inv_Phi(p_clamped);
  }

  // Gaussian copula density and conditional CDFs
  // Bivariate Gaussian copula density on (w_1, w_2) standard normal scores:
  //   c(u1,u2;rho) = (1/sqrt(1-rho^2)) *
  //                  exp( -(rho^2 (w_1^2+w_2^2) - 2 rho w_1 w_2) /
  //                        (2 (1-rho^2)) )
  // We compute log c directly to avoid forming the (tiny/huge)
  // ratio explicitly until the final exponent.
  real gaussian_copula_log_density(real w_1, real w_2, real rho) {
    real rho2 = square(rho);
    // bounded away from 0 by prior + transform
    real one_m_rho2 = 1 - rho2;          
    real quad = (rho2 * (square(w_1) + square(w_2)) - 2 * rho * w_1 * w_2) / one_m_rho2;
    return -0.5 * log(one_m_rho2) - 0.5 * quad;
  }

  // Urg. Bivariate Gaussian copula CDF C(u1,u2;rho) = Phi_2(w_1, w_2; rho).
  // Stan has no bivariate normal CDF in its standard library; the only thing 
  // resembling it is a *user-defined* function given as a worked example in 
  // the Stan User's Guide ("Custom Probability Functions" chapter, 
  // "Bivariate normal cumulative distribution function" section), built from 
  // `owens_t` function (Owen's T function) and `Phi`. That worked example
  // is what ois used here but converted to take  `real` arguments (z1, z2, rho) 
  // instead of a tuple argument, since tuple-argument signature is a more 
  // recent Stan language feature and plain reals are more portable.
  // additionally change the funciton name so the call constraints requiring
  // | are not enforced.
  //
  // Source: https://mc-stan.org/docs/stan-users-guide/custom-probability.html#bivariate-normal-cumulative-distribution-function
  real binormal_cdf_manual(real z1, real z2, real rho) {
    if (z1 == 0 && z2 == 0) {
      return 0.25 + asin(rho) / (2 * pi());
    }
    real denom = sqrt((1 + rho) * (1 - rho));
    real term1 = z1 == 0
      ? (z2 > 0 ? 0.25 : -0.25)
      : owens_t(z1, (z2 / z1 - rho) / denom);
    real term2 = z2 == 0
      ? (z1 > 0 ? 0.25 : -0.25)
      : owens_t(z2, (z1 / z2 - rho) / denom);
    real z1z2 = z1 * z2;
    real delta = (z1z2 < 0 || (z1z2 == 0 && (z1 + z2) < 0)) ? 1 : 0;
    return 0.5 * (Phi(z1) + Phi(z2) - delta) - term1 - term2;
  }

  // Doubt this will ever happen or be used but addresses the both-censored 
  // branch in case it is needed. 
  // The likelihood contributions never require the joint CDF itself (only its
  // partial derivatives, computed analytically above via normal_lcdf,
  // which remains the numerically preferred route wherever possible). We
  // clamp rho away from +-1 here as a second line of defence beyond the
  // tanh reparameterisation (the manual formula above divides by
  // sqrt((1+rho)(1-rho)), which is exactly the same boundary fragility as
  // everywhere else in this model), and clamp the returned probability
  // before taking logs, since the manual CDF, built from Phi and owens_t,
  // can still return values fractionally outside [0,1] from floating
  // point error at extreme inputs.
  real log_C(real w_1, real w_2, real rho) {
    real rho_safe = fmin(fmax(rho, -0.999), 0.999);
    real cdf_val = binormal_cdf_manual(w_1, w_2, rho_safe);
    return log(fmin(fmax(cdf_val, 1e-300), 1 - 1e-15));
  }

  // d/du2 C(u1,u2;rho) = Phi( (w_1 - rho*w_2) / sqrt(1-rho^2) )
  // returned on the LOG scale via normal_lcdf for stability in the tails.
  real log_dC_du2(real w_1, real w_2, real rho) {
    real denom = sqrt(1 - square(rho));
    real arg = (w_1 - rho * w_2) / denom;
    return normal_lcdf(arg | 0, 1);
  }

  // d/du1 C(u1,u2;rho) = Phi( (w_2 - rho*w_1) / sqrt(1-rho^2) )
  real log_dC_du1(real w_1, real w_2, real rho) {
    real denom = sqrt(1 - square(rho));
    real arg = (w_2 - rho * w_1) / denom;
    return normal_lcdf(arg | 0, 1);
  }
}

data {
  int<lower=1> N;                       // number of subjects

  vector<lower=0>[N] t_1;                // observed time OR censoring time for t_1
  vector<lower=0>[N] t_2;                // observed time OR censoring time for t_2
  array[N] int<lower=0, upper=1> evt_1;    // 1 = t_1 observed (event), 0 = right-censored
  array[N] int<lower=0, upper=1> evt_2;    // 1 = t_2 observed (event), 0 = right-censored

  array[N] int trt;     // randomised at exacerbation onset -- enters BOTH margins

  // Prior hyperparameters, exposed as data so sensitivity analyses do not
  // require recompilation.
  real pri_b_0_sd;
  real pri_b_trt_sd;
  real pri_log_sig_mu;
  real pri_log_sig_sd;
  // sd of the normal(0, .) prior on rho_raw
  // (unconstrained scale; rho = tanh(rho_raw))
  real pri_rho_raw_sd;      
}

transformed data {
}

parameters {
  real b_1_0;              // intercept, log-scale location, t_1 margin
  vector[2] b_1_trt_z; 
    
  real b_2_0;               // intercept, log-scale location, t_2 margin
  vector[2]  b_2_trt_z;

  real sig_1_z;
  real sig_2_z;

  // Correlation parameter for the Gaussian copula, transformed from an
  // unconstrained real via tanh to keep rho in (-1, 1) 
  real rho_raw;
}

transformed parameters {
  real<lower=-1, upper=1> rho = tanh(rho_raw);
  
  real<lower=0> sig_1 = exp(sig_1_z);       // log-logistic scale, t_1
  real<lower=0> sig_2 = exp(sig_2_z);       // log-logistic scale, t_2
  
  vector[3] b_1_trt;   // treatment effect (log acceleration factor), t_1
  b_1_trt[1] = 0.0;
  b_1_trt[2:3] = b_1_trt_z;
  
  vector[3]  b_2_trt;    // treatment effect (log acceleration factor), t_2
  b_2_trt[1] = 0.0;
  b_2_trt[2:3] = b_2_trt_z;
  
}

model {
  
  target += normal_lpdf(b_1_0 | 0, pri_b_0_sd);
  target += normal_lpdf(b_2_0 | 0, pri_b_0_sd);
  target += normal_lpdf(b_1_trt_z | 0, pri_b_trt_sd);
  target += normal_lpdf(b_2_trt_z | 0, pri_b_trt_sd);
  
  target += normal_lpdf(sig_1_z | pri_log_sig_mu, pri_log_sig_sd);
  target += normal_lpdf(sig_2_z | pri_log_sig_mu, pri_log_sig_sd);

  // Prior on rho via the unconstrained rho_raw. A normal(0, prior_rho_raw_sd)
  // prior on rho_raw, pushed through tanh, gives a prior on rho that is
  // approximately symmetric, mildly concentrated toward 0 
  target += normal_lpdf(rho_raw | 0, pri_rho_raw_sd);

  //  Likelihood
  for (n in 1:N) {
    
    real mu_1 = b_1_0 + b_1_trt[trt[n]];
    real mu_2 = b_2_0 + b_2_trt[trt[n]];

    // Marginal log F on each margin, at the recorded time (observed event
    // time if d=1, censoring time if d=0). We only need log F (not log S)
    // explicitly, since S is used only implicitly via 1-F in the
    // both-censored branch below, and the marginal densities for observed
    // events come from loglogistic_lpdf_aft directly.
    real log_F1 = loglogistic_lcdf_aft(t_1[n], mu_1, sig_1);
    real log_F2 = loglogistic_lcdf_aft(t_2[n], mu_2, sig_2);

    if (evt_1[n] == 1 && evt_2[n] == 1) {
      // Both events observed: copula density x marginal densities (chain
      // rule for the joint density of (t_1,t_2) via the copula on (U1,U2)).
      real w_1 = safe_inv_Phi_from_logp(log_F1);
      real w_2 = safe_inv_Phi_from_logp(log_F2);
      target += gaussian_copula_log_density(w_1, w_2, rho)
              + loglogistic_lpdf_aft(t_1[n], mu_1, sig_1)
              + loglogistic_lpdf_aft(t_2[n], mu_2, sig_2);

    } else if (evt_1[n] == 1 && evt_2[n] == 0) {
      // t_1 observed (use its density), t_2 right-censored (use the
      // conditional survival given U1 = F1(t_1)):
      // P(t_1 = t_1, t_2 > t_2) = f1(t_1) * [1 - dC/du1]
      // More precisely: P(t_2 > t_2 | U1=u1) relates to 1 - dC/du1(u1,u2).
      // We need d/du1 C(u1,u2) at the censoring point u2 = F2(t_2), then
      // the *survival* contribution is f1(t_1) * (1 - dC/du1).
      real w_1 = safe_inv_Phi_from_logp(log_F1);
      real w_2 = safe_inv_Phi_from_logp(log_F2);
      real log_dC_du1_val = log_dC_du1(w_1, w_2, rho);
      
      // log(1 - dC/du1): stabilised via log1m_exp on the log scale, well-behaved 
      // provided log_dC_du1_val < 0 (always true since it is a log-probability); 
      // log1m_exp handles the case where the argument is close to 0 
      // (i.e. dC/du1 close to 1) without catastrophic cancellation.
      target += loglogistic_lpdf_aft(t_1[n], mu_1, sig_1)
              + log1m_exp(log_dC_du1_val);

    } else if (evt_1[n] == 0 && evt_2[n] == 1) {
      // not going to happen but, ...
      // t_1 right-censored, t_2 observed: symmetric to the above, using
      // dC/du2 and the marginal density of t_2.
      real w_1 = safe_inv_Phi_from_logp(log_F1);
      real w_2 = safe_inv_Phi_from_logp(log_F2);
      real log_dC_du2_val = log_dC_du2(w_1, w_2, rho);
      target += loglogistic_lpdf_aft(t_2[n], mu_2, sig_2)
              + log1m_exp(log_dC_du2_val);

    } else {
      // Also not going to happen but, ...
      // Both censored: P(t_1 > t_1, t_2 > t_2)
      //   = 1 - F1(t_1) - F2(t_2) + C(F1(t_1), F2(t_2); rho)   [inclusion-exclusion]
      //
      // Each of F1(t_1), F2(t_2), C(u1,u2;rho) is computed with its own
      // log-scale tail guard (log_F1/log_F2 via the stable log_inv_logit
      // transform; log_C via clamped binormal_cdf) before exponentiating,
      // so none of the three individually underflows/overflows. The
      // subtraction itself can in principle suffer cancellation if F1+F2
      // is close to 1+C, but in practice the both-censored case arises
      // from administrative censoring at a finite, moderate follow-up
      // time (subject still at risk at end of study), so all three terms
      // sit at moderate probability levels rather than the extreme tails
      // -- cancellation risk here is low in realistic trial settings. We
      // floor the result at a small positive value as a final guard
      // against residual floating-point round-off taking a true
      // near-zero probability slightly negative.
      real w_1 = safe_inv_Phi_from_logp(log_F1);
      real w_2 = safe_inv_Phi_from_logp(log_F2);
      real F1v = exp(log_F1);
      real F2v = exp(log_F2);
      real Cv  = exp(log_C(w_1, w_2, rho));
      real joint_surv = 1 - F1v - F2v + Cv;
      target += log(fmax(joint_surv, 1e-12));
    }
  }
}

generated quantities {
  // Acceleration factors (exp of treatment coefficient) -- the quantity
  // you flagged as the natural clinician/patient-facing summary.
  
  // multiplicative effect of treatment on median/typical time to recovery
  vector[3] b_af_trt_1 = exp(b_1_trt);   
  // multiplicative effect of treatment on median/typical time to next exacerbation
  vector[3] b_af_trt_2 = exp(b_2_trt);   

  // Posterior predictive draws on the natural scale...
}

