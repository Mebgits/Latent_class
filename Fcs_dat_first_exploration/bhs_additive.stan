
data {
  int<lower=1> N_obs;
  int<lower=2> K;
  int<lower=0> D;
  matrix[N_obs, K] lpd;
  matrix[N_obs, D] F;
  real<lower=0> tau_mu;
  real<lower=0> tau_sigma;
}
parameters {
  vector[K - 1] mu;
  vector<lower=0>[D > 0 ? K - 1 : 0] sigma_alpha;
  matrix[D, K - 1] alpha_raw;
}
transformed parameters {
  matrix[D, K - 1] alpha;
  matrix[N_obs, K] w_star;

  if (D > 0) {
    for (k in 1:(K - 1)) {
      alpha[, k] = sigma_alpha[k] * alpha_raw[, k];
    }
  }

  w_star[, K] = rep_vector(0.0, N_obs);
  for (k in 1:(K - 1)) {
    if (D > 0) {
      w_star[, k] = rep_vector(mu[k], N_obs) + F * alpha[, k];
    } else {
      w_star[, k] = rep_vector(mu[k], N_obs);
    }
  }
}
model {
  // Yao et al. (2021) standard priors: tau_mu = 1, tau_sigma = 1
  mu ~ normal(0, tau_mu);
  if (D > 0) {
    sigma_alpha ~ normal(0, tau_sigma);
    to_vector(alpha_raw) ~ std_normal();
  }

  for (n in 1:N_obs) {
    vector[K] log_w = log_softmax(w_star[n]');
    target += log_sum_exp(log_w + lpd[n]');
  }
}

