// Probabilistic Reversal Learning -- fictitious-update model with FOUR
// valence-split learning rates plus an inverse temperature.
//
// Identifiability reparameterization: the two counterfactual (non-chosen)
// learning rates are NOT free. They are tied to the two factual (chosen) rates
// as valence-specific fractions kappa in [0, 1]:
//     alpha_fic_gain = kappa_gain * alpha_gain
//     alpha_fic_loss = kappa_loss * alpha_loss
// This anchors the weakly-identified counterfactual rates to the well-identified
// factual rates. Free parameters per subject (5):
//   alpha_gain, alpha_loss, kappa_gain, kappa_loss, beta.
//
// Each option carries an expected value (ev), initialised at 0. Choice
// probability is a softmax over the two evs scaled by beta. The chosen option
// updates toward the reward received; the non-chosen option updates toward the
// counterfactual (1 - reward), each with its valence-specific rate.
data {
  int<lower=1> N;                              // subjects
  int<lower=1> T;                              // max trials across subjects
  array[N] int<lower=1, upper=T> Tsubj;        // trials per subject
  array[N, T] int<lower=-1, upper=2> choice;   // 1 / 2 (padding: -1)
  array[N, T] real outcome;                    // 1 reward / 0 no reward (padding: 0)
}
transformed data {
  vector[2] initV = rep_vector(0.0, 2);
}
parameters {
  // Group-level (hyper) means and SDs on the unconstrained scale.
  vector[5] mu_pr;
  vector<lower=0>[5] sigma;
  // Subject-level raw parameters (Matt trick).
  vector[N] alpha_gain_pr;
  vector[N] alpha_loss_pr;
  vector[N] kappa_gain_pr;
  vector[N] kappa_loss_pr;
  vector[N] beta_pr;
}
transformed parameters {
  vector<lower=0, upper=1>[N]  alpha_gain;
  vector<lower=0, upper=1>[N]  alpha_loss;
  vector<lower=0, upper=1>[N]  kappa_gain;
  vector<lower=0, upper=1>[N]  kappa_loss;
  vector<lower=0, upper=10>[N] beta;
  vector<lower=0, upper=1>[N]  alpha_fic_gain;   // derived: kappa_gain * alpha_gain
  vector<lower=0, upper=1>[N]  alpha_fic_loss;   // derived: kappa_loss * alpha_loss
  for (i in 1:N) {
    alpha_gain[i] = Phi_approx(mu_pr[1] + sigma[1] * alpha_gain_pr[i]);
    alpha_loss[i] = Phi_approx(mu_pr[2] + sigma[2] * alpha_loss_pr[i]);
    kappa_gain[i] = Phi_approx(mu_pr[3] + sigma[3] * kappa_gain_pr[i]);
    kappa_loss[i] = Phi_approx(mu_pr[4] + sigma[4] * kappa_loss_pr[i]);
    beta[i]       = Phi_approx(mu_pr[5] + sigma[5] * beta_pr[i]) * 10;
    alpha_fic_gain[i] = kappa_gain[i] * alpha_gain[i];
    alpha_fic_loss[i] = kappa_loss[i] * alpha_loss[i];
  }
}
model {
  // Priors
  mu_pr  ~ normal(0, 1);
  sigma  ~ normal(0, 0.2);
  alpha_gain_pr ~ normal(0, 1);
  alpha_loss_pr ~ normal(0, 1);
  kappa_gain_pr ~ normal(0, 1);
  kappa_loss_pr ~ normal(0, 1);
  beta_pr       ~ normal(0, 1);

  for (i in 1:N) {
    vector[2] ev = initV;
    for (t in 1:Tsubj[i]) {
      int  c  = choice[i, t];
      int  nc = 3 - c;                 // the other option (1<->2)
      real r  = outcome[i, t];
      choice[i, t] ~ categorical_logit(beta[i] * ev);
      ev[c]  += (r == 1 ? alpha_gain[i]     : alpha_loss[i])     * (r       - ev[c]);
      ev[nc] += (r == 1 ? alpha_fic_gain[i] : alpha_fic_loss[i]) * ((1 - r) - ev[nc]);
    }
  }
}
generated quantities {
  // Group-level means on the natural scale.
  real<lower=0, upper=1>  mu_alpha_gain = Phi_approx(mu_pr[1]);
  real<lower=0, upper=1>  mu_alpha_loss = Phi_approx(mu_pr[2]);
  real<lower=0, upper=1>  mu_kappa_gain = Phi_approx(mu_pr[3]);
  real<lower=0, upper=1>  mu_kappa_loss = Phi_approx(mu_pr[4]);
  real<lower=0, upper=10> mu_beta       = Phi_approx(mu_pr[5]) * 10;
  real<lower=0, upper=1>  mu_alpha_fic_gain = mu_kappa_gain * mu_alpha_gain;
  real<lower=0, upper=1>  mu_alpha_fic_loss = mu_kappa_loss * mu_alpha_loss;
  // Per-subject log-likelihood for LOO / model comparison.
  array[N] real log_lik;
  for (i in 1:N) {
    vector[2] ev = initV;
    log_lik[i] = 0;
    for (t in 1:Tsubj[i]) {
      int  c  = choice[i, t];
      int  nc = 3 - c;
      real r  = outcome[i, t];
      log_lik[i] += categorical_logit_lpmf(choice[i, t] | beta[i] * ev);
      ev[c]  += (r == 1 ? alpha_gain[i]     : alpha_loss[i])     * (r       - ev[c]);
      ev[nc] += (r == 1 ? alpha_fic_gain[i] : alpha_fic_loss[i]) * ((1 - r) - ev[nc]);
    }
  }
}
