
data {
  int<lower=1> N;
  int<lower=1> T;
  int<lower=1> P;
  matrix[T, N] Y;
  array[N] matrix[T, P] X;
  matrix[T, 2] Z;
}
parameters {
  vector[P] beta;
  vector<lower=0>[2] sigma_b;
  cholesky_factor_corr[2] L_corr;
  real<lower=0> sigma_e;
}
transformed parameters {
  matrix[2, 2] L_b = diag_pre_multiply(sigma_b, L_corr);
  matrix[2, 2] G = multiply_lower_tri_self_transpose(L_b);
  matrix[T, T] V = Z * G * Z' + diag_matrix(rep_vector(square(sigma_e), T));
}
model {
  // Weakly informative priors
  beta[1] ~ normal(0, 20);
  if (P > 1) beta[2:P] ~ normal(0, 5);
  sigma_b ~ normal(0, 5);
  L_corr ~ lkj_corr_cholesky(2);
  sigma_e ~ normal(0, 5);

  for (i in 1:N) {
    Y[, i] ~ multi_normal(X[i] * beta, V);
  }
}

