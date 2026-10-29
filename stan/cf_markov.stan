// ============================================================
// CF exacerbation trial: longitudinal ordinal Markov model
//
// States (underlying daily process): 1 = None, 2 = Mild, 3 = Severe
// Proportional-odds transition model, previous-state-specific
// intercepts, treatment effect, smooth (RW1) function of day,
// and treatment x time interaction.
//
// Observation pairs are NOT necessarily 1 day apart (daily to
// day 14, weekly thereafter). The likelihood contribution for
// a gap of length delta is the (s_prev -> s_next) entry of the
// product of delta consecutive *daily* transition matrices, so
// that the day-29 "convergence" of the model exactly matches
// the simulator's daily DGP regardless of visit spacing.
//
// Because we only need endpoint probabilities (not a path sum),
// this is a chain of delta small 3x3 matrix multiplies per
// observed gap -- cheap, no HMM forward-algorithm overhead.
// ============================================================

functions {

  // Proportional-odds row of transition probabilities for a
  // given previous state.
  //
  // alpha   : 2 cutpoints (increasing), shared across previous
  //           states (we let previous-state enter the *linear
  //           predictor* instead -- this is what makes it a
  //           genuine proportional-odds model rather than 3
  //           independent multinomials, and matches the
  //           simulator's r-based parameterisation while
  //           remaining identifiable).
  // eta     : scalar linear predictor for this (prev, trt, day)
  //           combination, *increasing eta = better/lower state*
  //           per standard proportional-odds sign convention
  //           used below (see transition_row()).
  //
  // returns: simplex of length 3, probs of {None, Mild, Severe}
  vector po_probs(real eta, vector alpha) {
    vector[3] p;
    real c1 = inv_logit(alpha[1] - eta);
    real c2 = inv_logit(alpha[2] - eta);
    p[1] = c1;
    p[2] = c2 - c1;
    p[3] = 1 - c2;
    return p;
  }

  // Build the 3x3 daily transition matrix for a given day/trt,
  // i.e. stack po_probs() for each of the 3 possible previous
  // states. Row = previous state, column = next state.
  matrix transition_matrix(
      real day_effect,      // rw_day[day] term (shared across prev state)
      vector b_prev,     // length 3, prev-state intercepts (b_prev[1] fixed to 0)
      real trt_main,        // b_trt[trt]
      real trt_time,        // b_trt_time[trt] * day_effect_scale or similar (passed pre-multiplied)
      vector alpha          // 2 cutpoints
  ) {
    matrix[3, 3] P;
    for (prev in 1:3) {
      real eta = b_prev[prev] + day_effect + trt_main + trt_time;
      P[prev, ] = po_probs(eta, alpha)';
    }
    return P;
  }

}

data {

  int<lower=1> N;                 // number of observation *pairs* (transitions)
  int<lower=1> n_subj;            // number of subjects
  int<lower=1> n_trt;             // number of treatment arms (3: soc, def, discon)
  int<lower=1> max_day;           // 28
  int<lower=1> n_rw;              // number of RW1 knots = max_day (one per day 1..max_day)

  array[N] int<lower=1, upper=3> prev_state;   // state at start of gap (1/2/3)
  array[N] int<lower=1, upper=3> next_state;   // state at end of gap   (1/2/3)
  array[N] int<lower=1, upper=n_rw> day_start; // day index of prev_state (1-indexed day+1, see R prep)
  array[N] int<lower=1, upper=max_day> gap_len; // number of daily steps between obs (>=1)
  array[N] int<lower=1, upper=n_trt> trt;      // treatment arm for this subject
  array[N] int<lower=1, upper=n_subj> subj;    // subject id (unused in likelihood directly;
                                                // kept for potential frailty extension / diagnostics)

  // For generated quantities: which treatment arms to report
  // occupancy / RMST for, and over what day grid.
  int<lower=1> n_report_days;
  array[n_report_days] int<lower=1, upper=max_day> report_days;
}

transformed data {
  // Sum-to-zero-ish identifiability: previous-state intercept
  // for "None" fixed to 0 (only relative differences identified
  // given the cutpoints already absorb a location parameter).
  vector[1] zero1 = rep_vector(0, 1);
}

parameters {

  ordered[2] alpha;                 // proportional-odds cutpoints, increasing

  vector[2] b_prev_raw;          // prev-state effects for Mild, Severe (None = 0 reference)

  vector[n_trt-1] b_trt_raw;       // treatment main effects (1 ref = 0, see model block)

  // RW1 on the "day" effect (shared smooth trajectory, matches
  // the simulator's single recovery-probability curve r(day)).
  vector[n_rw-1] rw_day_raw;    
  // how variable the response is
  real<lower=0> nu; 
  
  // real<lower=0> sigma_rw;
  // vector[n_rw] rw_day_raw;          // non-centred innovations

  // Treatment x time interaction: one slope per (non-reference)
  // treatment arm multiplying a *linear* day term -- keeps the
  // interaction low-dimensional and avoids a second RW per arm,
  // which would be both harder to identify from sparse weekly
  // tail data and unnecessary computational burden for sim use.
  vector[n_trt-1] b_trt_time_raw;

}

transformed parameters {

  vector[3] b_prev = append_row(zero1, b_prev_raw); // [0, mild_eff, severe_eff]
  vector[n_trt] b_trt = append_row(zero1, b_trt_raw); // arm 1 (soc) fixed to 0
  vector[n_trt] b_trt_time = append_row(zero1, b_trt_time_raw);

  // this is the variance scaled for the distance between each x
  // note this is truly a variance and not an sd
  vector[n_rw-1] tau; 
  vector[n_rw] rw_day;    
  // adjust the variance for the distance b/w doses    
  // note that nu is squared to turn it into variance
  for(i in 2:n_rw){
    tau[i-1] = gap_len[i-1]*pow(nu, 2);
    }    
  rw_day[1] = 0.0;  
  // each subsequent observation has a mean equal to the previous one
  // plus some normal deviation with mean zero and variance calibrated for
  // the distance between subsequent observations.
  for(i in 2:n_rw){
    rw_day[i] = rw_day[i-1] + rw_day_raw[i-1] * sqrt(tau[i-1]);
    } 
  
  
  // Non-centred RW1: rw_day[1] ~ N(0, sigma_rw), increments ~ N(0, sigma_rw)
  // vector[n_rw] rw_day;
  // rw_day[1] = sigma_rw * rw_day_raw[1];
  // for (t in 2:n_rw){
  //   rw_day[t] = rw_day[t - 1] + sigma_rw * rw_day_raw[t];
  // }
  //   

}

model {

  // ---- priors ----
  alpha ~ normal(0, 2);
  b_prev_raw ~ normal(0, 2);
  b_trt_raw ~ normal(0, 1);
  b_trt_time_raw ~ normal(0, 0.5);
  nu ~ normal(0, 0.5);
  rw_day_raw ~ std_normal();

  // treatment arm 1 (soc) is the reference: pin to 0 via prior
  // mass effectively centred, but we hard-zero it for identifiability
  // (done by construction in generated quantities / R post-processing
  // is awkward in Stan, so instead constrain directly):
  // b_trt_raw[1] ~ normal(0, 0.001);     // soft-zero reference arm, intercept
  // b_trt_time_raw[1] ~ normal(0, 0.001); // soft-zero reference arm, time slope

  // ---- likelihood ----
  // For each observed transition pair, chain `gap_len` daily
  // transition matrices starting at day_start, then index the
  // (prev_state, next_state) entry.
  for (i in 1:N) {

    matrix[3, 3] Pcum = diag_matrix(rep_vector(1.0, 3));
    int d0 = day_start[i];
    int g  = gap_len[i];
    int k  = trt[i];

    for (s in 0:(g - 1)) {
      int dday = d0 + s;
      // day index can exceed n_rw only if data prep is wrong;
      // clamp defensively to last knot (no extrapolation needed
      // since max_day == n_rw by construction).
      int dclamp = min(dday, n_rw);

      real day_eff   = rw_day[dclamp];
      real trt_eff   = b_trt[k];
      real trt_time  = b_trt_time[k] * dclamp;

      matrix[3, 3] Pday = transition_matrix(
        day_eff, b_prev, trt_eff, trt_time, alpha
      );

      Pcum = Pcum * Pday;
    }

    target += log(Pcum[prev_state[i], next_state[i]]);
  }

}

generated quantities {

  // ----------------------------------------------------------
  // Forward-propagated occupancy probabilities and expected
  // symptom-free days, by treatment arm, on the *daily* latent
  // scale (matching the simulator's "everyone starts Severe").
  //
  // occ[arm, day, state] = P(state at `day` | arm), state in 1:3
  // esfd[arm]            = E[# symptom-free days in 1:max_day]
  // ----------------------------------------------------------

  // array[n_trt, max_day] vector[3] occ;
  // vector[n_trt] esfd;
  // 
  // // Recrudescence summary (see note below on definition used here)
  // vector[n_trt] p_recrudesced_by_28;
  // vector[n_trt] mean_day_recrudescence; // among those who recrudesce; NA-coded -1 handled in R
  // 
  // for (k in 1:n_trt) {
  // 
  //   vector[3] cur = [0, 0, 1]'; // day 0: everyone Severe
  //   real sfd = 0;
  // 
  //   // recrudescence bookkeeping done via simulated sample paths
  //   // below (forward-filter only gives marginals, not the
  //   // "recovered-then-relapsed" *joint* event which depends on
  //   // path history -- so we draw S Monte Carlo daily paths per
  //   // posterior draw from the fitted daily matrices).
  //   int S = 200; // paths per posterior draw; keep small -- this
  //                // runs once per HMC iteration in gq, so cost is
  //                // S * max_day * (cheap 3x3 categorical draws)
  //   int n_recrud = 0;
  //   real sum_day_recrud = 0;
  //   int n_recrud_timed = 0;
  // 
  //   array[S] int state_path_prev; // rolling "previous state" per path
  //   array[S] int recovered_once;
  //   array[S] int recrudesced;
  //   array[S] int recrud_day;
  // 
  //   for (s in 1:S) {
  //     state_path_prev[s] = 3; // start Severe
  //     recovered_once[s] = 0;
  //     recrudesced[s] = 0;
  //     recrud_day[s] = 0;
  //   }
  // 
  //   for (dday in 1:max_day) {
  // 
  //     real day_eff  = rw_day[min(dday, n_rw)];
  //     real trt_eff  = b_trt[k];
  //     real trt_time = b_trt_time[k] * min(dday, n_rw);
  // 
  //     matrix[3, 3] Pday = transition_matrix(
  //       day_eff, b_prev, trt_eff, trt_time, alpha
  //     );
  // 
  //     // marginal occupancy update (exact, no MC needed here)
  //     cur = (cur' * Pday)';
  //     occ[k, dday] = cur;
  //     sfd += cur[1];
  // 
  //     // Monte Carlo sample paths for recrudescence (needs path
  //     // history, not just marginals)
  //     for (s in 1:S) {
  //       if (recrudesced[s] == 0) {
  //         vector[3] row = Pday[state_path_prev[s], ]';
  //         int nxt = categorical_rng(row);
  // 
  //         if (recovered_once[s] == 1 && nxt > 1) {
  //           recrudesced[s] = 1;
  //           recrud_day[s] = dday;
  //         }
  //         if (nxt == 1) {
  //           recovered_once[s] = 1;
  //         }
  //         state_path_prev[s] = nxt;
  //       }
  //     }
  // 
  //   }
  // 
  //   esfd[k] = sfd;
  // 
  //   for (s in 1:S) {
  //     if (recrudesced[s] == 1) {
  //       n_recrud += 1;
  //       sum_day_recrud += recrud_day[s];
  //       n_recrud_timed += 1;
  //     }
  //   }
  // 
  //   p_recrudesced_by_28[k] = n_recrud * 1.0 / S;
  //   mean_day_recrudescence[k] = (n_recrud_timed > 0) ? sum_day_recrud / n_recrud_timed : -1;
  // 
  // }

}
