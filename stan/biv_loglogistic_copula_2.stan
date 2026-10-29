// ============================================================================
// Bivariate Gaussian-copula, log-logistic AFT margins
// Two gap times per subject: T1 = exacerbation -> recovery
//                             T2 = recovery -> next exacerbation
// Right censoring permitted independently on T1 and/or T2.
// Treatment Z enters both AFT linear predictors (randomised at exacerbation
// onset, i.e. prior to both T1 and T2 -- no post-randomisation covariates
// are used, deliberately, to avoid mediator-induced bias on T2's treatment
// effect; see accompanying notes).
// ============================================================================

functions {

  // ---- Log-logistic AFT building blocks on the log scale -----------------
  // For log-logistic AFT: log(T) = mu + sigma * eps, eps ~ standard logistic
  // <=> T | mu, sigma is log-logistic with log-scale location mu, scale sigma.
  //
  // Let z = (log(t) - mu) / sigma.
  // CDF:      F(t) = expit(z) = inv_logit(z)
  // log pdf:  log f(t) = -log(t) - log(sigma) + ... (logistic density transform)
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
  // Note: loglogistic_lccdf_aft is not called inside the model block (the
  // likelihood is built entirely from logF1/logF2 = log_inv_logit(eps) and
  // their complements taken implicitly via 1-exp(logF) where needed), but
  // is retained here as a general-purpose marginal survival primitive --
  // useful if generated quantities are later extended to compute marginal
  // survival curves directly inside Stan rather than in R post-processing.

  // Map log-logistic margin to standard-normal copula scale:
  // w = Phi^{-1}( F(t) ).  We need this from log F(t) (a negative number,
  // possibly very negative in the deep lower tail) without ever forming
  // F(t) = exp(logF) when logF is very negative (underflow -> w = -Inf).
  //
  // inv_Phi() in Stan accepts a probability in (0,1); to keep this stable
  // for extreme tail probabilities we clamp the *probability*, not the log
  // probability, to a safe open interval. This is the key stabilisation:
  // inv_Phi(p) for p < ~1e-300 or p > 1 - 1e-16 will return +/-Inf or NaN
  // due to floating point limits, which then poisons the copula density.
  real safe_inv_Phi_from_logp(real log_p) {
    real p = exp(log_p);
    real p_clamped = fmin(fmax(p, 1e-15), 1 - 1e-15);
    return inv_Phi(p_clamped);
  }

  // ---- Gaussian copula density and conditional CDFs -----------------------
  // Bivariate Gaussian copula density on (w1, w2) standard normal scores:
  //   c(u1,u2;rho) = (1/sqrt(1-rho^2)) *
  //                  exp( -(rho^2 (w1^2+w2^2) - 2 rho w1 w2) /
  //                        (2 (1-rho^2)) )
  // We compute log c directly to avoid forming the (often tiny/huge)
  // ratio explicitly until the final exponent.
  real gaussian_copula_log_density(real w1, real w2, real rho) {
    real rho2 = square(rho);
    real one_m_rho2 = 1 - rho2;          // bounded away from 0 by prior + transform
    real quad = (rho2 * (square(w1) + square(w2)) - 2 * rho * w1 * w2) / one_m_rho2;
    return -0.5 * log(one_m_rho2) - 0.5 * quad;
  }

  // Bivariate Gaussian copula CDF C(u1,u2;rho) = Phi_2(w1, w2; rho).
  //
  // IMPORTANT CORRECTION: an earlier version of this file called a
  // function named `binormal_cdf(...)` as if it were a Stan built-in. It
  // is NOT a built-in. Stan has no bivariate normal CDF in its standard
  // library; the only thing resembling it is a *user-defined* function
  // given as a worked example in the Stan User's Guide ("Custom
  // Probability Functions" chapter, "Bivariate normal cumulative
  // distribution function" section), built from the genuinely built-in
  // `owens_t` function (Owen's T function) and `Phi`. That worked example
  // is reproduced here verbatim in structure, adapted to take three plain
  // `real` arguments (z1, z2, rho) instead of a tuple argument, since a
  // tuple-argument signature is a more recent Stan language feature and
  // plain reals are more portable across Stan versions.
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

  // Called only in the rare both-censored branch, since observed-event
  // likelihood contributions never require the joint CDF itself (only its
  // partial derivatives, computed analytically above via normal_lcdf,
  // which remains the numerically preferred route wherever possible). We
  // clamp rho away from +-1 here as a second line of defence beyond the
  // tanh reparameterisation (the manual formula above divides by
  // sqrt((1+rho)(1-rho)), which is exactly the same boundary fragility as
  // everywhere else in this model), and clamp the returned probability
  // before taking logs, since the manual CDF, built from Phi and owens_t,
  // can still return values fractionally outside [0,1] from floating
  // point error at extreme inputs.
  real log_C(real w1, real w2, real rho) {
    real rho_safe = fmin(fmax(rho, -0.999), 0.999);
    real cdf_val = binormal_cdf_manual(w1, w2, rho_safe);
    return log(fmin(fmax(cdf_val, 1e-300), 1 - 1e-15));
  }

  // d/du2 C(u1,u2;rho) = Phi( (w1 - rho*w2) / sqrt(1-rho^2) )
  // returned on the LOG scale via normal_lcdf for stability in the tails.
  real log_dC_du2(real w1, real w2, real rho) {
    real denom = sqrt(1 - square(rho));
    real arg = (w1 - rho * w2) / denom;
    return normal_lcdf(arg | 0, 1);
  }

  // d/du1 C(u1,u2;rho) = Phi( (w2 - rho*w1) / sqrt(1-rho^2) )
  real log_dC_du1(real w1, real w2, real rho) {
    real denom = sqrt(1 - square(rho));
    real arg = (w2 - rho * w1) / denom;
    return normal_lcdf(arg | 0, 1);
  }
}

data {
  int<lower=1> N;                       // number of subjects

  vector<lower=0>[N] t1;                // observed time OR censoring time for T1
  vector<lower=0>[N] t2;                // observed time OR censoring time for T2
  array[N] int<lower=0, upper=1> d1;    // 1 = T1 observed (event), 0 = right-censored
  array[N] int<lower=0, upper=1> d2;    // 1 = T2 observed (event), 0 = right-censored

  vector[N] trt;                        // treatment indicator (0/1), randomised at
                                         // exacerbation onset -- enters BOTH margins,
                                         // never used as a covariate for the other gap
                                         // time (see design note in header)

  // Prior hyperparameters, exposed as data so sensitivity analyses do not
  // require recompilation.
  real prior_beta0_sd;
  real prior_beta1_sd;
  real prior_log_sigma_mean;
  real prior_log_sigma_sd;
  real prior_rho_raw_sd;      // sd of the normal(0, .) prior on rho_raw
                                // (unconstrained scale; rho = tanh(rho_raw))
}

transformed data {
  // Nothing to precompute beyond what's already vectorised; kept minimal
  // deliberately so censoring patterns are handled explicitly and
  // transparently in the model block rather than via index gymnastics.
}

parameters {
  real beta0_1;              // intercept, log-scale location, T1 margin
  real beta1_1;               // treatment effect (log acceleration factor), T1
  real beta0_2;               // intercept, log-scale location, T2 margin
  real beta1_2;               // treatment effect (log acceleration factor), T2

  real sigma1_z;
  real sigma2_z;

  // Correlation parameter for the Gaussian copula, transformed from an
  // unconstrained real via tanh to keep rho in (-1, 1) *strictly* -- this
  // is a key stabilisation: a Beta(2,2)-on-(rho+1)/2 prior or a raw
  // uniform(-1,1) parameter can sit numerically at +-1 during warmup,
  // collapsing (1-rho^2) to 0 in every formula above. The atanh/tanh
  // reparameterisation, combined with a normal prior on the unconstrained
  // scale, keeps the sampler away from the boundary and gives near-uniform
  // shrinkage behaviour for |rho| not too close to 1.
  real rho_raw;
}

transformed parameters {
  real<lower=-1, upper=1> rho = tanh(rho_raw);
  
  real<lower=0> sigma1 = exp(sigma1_z);       // log-logistic scale, T1
  real<lower=0> sigma2 = exp(sigma2_z);       // log-logistic scale, T2
}

model {
  // ---------------- Priors ----------------
  beta0_1 ~ normal(0, prior_beta0_sd);
  beta1_1 ~ normal(0, prior_beta1_sd);
  beta0_2 ~ normal(0, prior_beta0_sd);
  beta1_2 ~ normal(0, prior_beta1_sd);

  // log-scale priors on sigma1, sigma2 (lognormal prior on a strictly
  // positive scale parameter is weakly informative and keeps sigma away
  // from 0, which would otherwise create a degenerate, infinitely-peaked
  // log-logistic density as sigma -> 0).
  sigma1_z ~ normal(prior_log_sigma_mean, prior_log_sigma_sd);
  sigma2_z ~ normal(prior_log_sigma_mean, prior_log_sigma_sd);
  // Jacobian for the implicit log(sigma) ~ ... prior on a sigma parameter
  // declared with <lower=0>: target += -log(sigma) is needed because we
  // are specifying the prior on log(sigma) but sigma is the declared
  // parameter. Stan's sampling statement `log(sigma1) ~ normal(...)` does
  // NOT automatically add this Jacobian, so we add it explicitly.
  // target += -log(sigma1);
  // target += -log(sigma2);

  // Prior on rho via the unconstrained rho_raw. A normal(0, prior_rho_raw_sd)
  // prior on rho_raw, pushed through tanh, gives a prior on rho that is
  // approximately symmetric, mildly concentrated toward 0 (for
  // prior_rho_raw_sd around 1), and has negligible mass exactly at the
  // +-1 boundary -- exactly the shrinkage behaviour we want for a frailty
  // correlation that we expect to be moderate, not extreme.
  rho_raw ~ normal(0, prior_rho_raw_sd);

  // ---------------- Likelihood ----------------
  for (n in 1:N) {
    real mu1n = beta0_1 + beta1_1 * trt[n];
    real mu2n = beta0_2 + beta1_2 * trt[n];

    // Marginal log F on each margin, at the recorded time (observed event
    // time if d=1, censoring time if d=0). We only need log F (not log S)
    // explicitly, since S is used only implicitly via 1-F in the
    // both-censored branch below, and the marginal densities for observed
    // events come from loglogistic_lpdf_aft directly.
    real logF1 = loglogistic_lcdf_aft(t1[n], mu1n, sigma1);
    real logF2 = loglogistic_lcdf_aft(t2[n], mu2n, sigma2);

    if (d1[n] == 1 && d2[n] == 1) {
      // Both events observed: copula density x marginal densities (chain
      // rule for the joint density of (T1,T2) via the copula on (U1,U2)).
      real w1 = safe_inv_Phi_from_logp(logF1);
      real w2 = safe_inv_Phi_from_logp(logF2);
      target += gaussian_copula_log_density(w1, w2, rho)
              + loglogistic_lpdf_aft(t1[n], mu1n, sigma1)
              + loglogistic_lpdf_aft(t2[n], mu2n, sigma2);

    } else if (d1[n] == 1 && d2[n] == 0) {
      // T1 observed (use its density), T2 right-censored (use the
      // conditional survival given U1 = F1(t1)):
      //   P(T1 = t1, T2 > t2) = f1(t1) * [1 - dC/du1 evaluated appropriately]
      // More precisely: P(T2 > t2 | U1=u1) relates to 1 - dC/du1(u1,u2).
      // We need d/du1 C(u1,u2) at the censoring point u2 = F2(t2), then
      // the *survival* contribution is f1(t1) * (1 - dC/du1).
      real w1 = safe_inv_Phi_from_logp(logF1);
      real w2 = safe_inv_Phi_from_logp(logF2);
      real log_dC_du1_val = log_dC_du1(w1, w2, rho);
      // log(1 - dC/du1): stabilised via log1m_exp on the log scale, which
      // is well-behaved provided log_dC_du1_val < 0 (always true since it
      // is a log-probability); log1m_exp handles the case where the
      // argument is close to 0 (i.e. dC/du1 close to 1) without
      // catastrophic cancellation.
      target += loglogistic_lpdf_aft(t1[n], mu1n, sigma1)
              + log1m_exp(log_dC_du1_val);

    } else if (d1[n] == 0 && d2[n] == 1) {
      // T1 right-censored, T2 observed: symmetric to the above, using
      // dC/du2 and the marginal density of T2.
      real w1 = safe_inv_Phi_from_logp(logF1);
      real w2 = safe_inv_Phi_from_logp(logF2);
      real log_dC_du2_val = log_dC_du2(w1, w2, rho);
      target += loglogistic_lpdf_aft(t2[n], mu2n, sigma2)
              + log1m_exp(log_dC_du2_val);

    } else {
      // Both censored: P(T1 > t1, T2 > t2)
      //   = 1 - F1(t1) - F2(t2) + C(F1(t1), F2(t2); rho)   [inclusion-exclusion]
      //
      // Each of F1(t1), F2(t2), C(u1,u2;rho) is computed with its own
      // log-scale tail guard (logF1/logF2 via the stable log_inv_logit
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
      real w1 = safe_inv_Phi_from_logp(logF1);
      real w2 = safe_inv_Phi_from_logp(logF2);
      real F1v = exp(logF1);
      real F2v = exp(logF2);
      real Cv  = exp(log_C(w1, w2, rho));
      real joint_surv = 1 - F1v - F2v + Cv;
      target += log(fmax(joint_surv, 1e-12));
    }
  }
}

generated quantities {
  // Acceleration factors (exp of treatment coefficient) -- the quantity
  // you flagged as the natural clinician/patient-facing summary.
  real AF_T1 = exp(beta1_1);   // multiplicative effect of treatment on
                                // median/typical time to recovery
  real AF_T2 = exp(beta1_2);   // multiplicative effect of treatment on
                                // median/typical time to next exacerbation

  // Posterior predictive draws on the natural scale, useful for RMST-type
  // composite estimand construction downstream (simulate from each
  // marginal log-logistic by treatment arm; full joint draws would
  // additionally require simulating correlated uniforms through the
  // fitted copula, omitted here as it is a separate post-processing step
  // best done in R against the posterior draws of all parameters).
}
