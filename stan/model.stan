data {
  int<lower=1> N_tips;                        // number of tips
  int<lower=1> N_tree;                        // number of trees
  int<lower=1> N_seg;                         // number of tree segments
  array[N_tree, N_seg] int<lower=1> node_seq; // index of tree nodes
  array[N_tree, N_seg] int<lower=0> parent;   // index of parent nodes
  array[N_tree, N_seg] real ts;               // time since parent
  array[N_tree, N_seg] vector[3] coord;       // spatial coordinates
  array[N_tips] int y;                        // observed data
}
parameters {
  vector[N_tree] eta_anc;           // ancestral states
  ordered[2] cuts;                  // cut points
  real<lower=0> alpha;              // selection rate
  real theta_bar;                   // global optimum value
  real<lower=0> sigma;              // drift rate
  array[N_tree, N_seg] real z;      // drift z-scores
  real<lower=0> sd_gp;              // sd for gaussian process
  real<lower=0> rho_gp;             // rho for gaussian process
  array[N_tree] vector[N_seg] z_gp; // gaussian process z-scores
}
transformed parameters {
  // gaussian process
  array[N_tree] vector[N_seg] theta_gp;
  {
    for (t in 1:N_tree) {
      matrix[N_seg, N_seg] K = gp_exp_quad_cov(coord[t, ], sd_gp, rho_gp);
      for (i in 1:N_seg) {
        K[i, i] = K[i, i] + 1e-06; // diagonals
      }
      theta_gp[t] = cholesky_decompose(K) * z_gp[t];
    }
  }
  
  // iterate over tree segments
  array[N_tree, N_seg] real eta;
  array[N_tree] vector[N_seg] theta;
  for (t in 1:N_tree) {
    eta[t, node_seq[t, 1]] = eta_anc[t]; // root
    theta[t] = theta_bar + theta_gp[t];  // optimum values
    for (i in 2:N_seg) {
      // ornstein-uhlenbeck model
      eta[t, node_seq[t, i]] = 
        eta[t, parent[t, i]] + 
        // selection
        (alpha * (theta[t][i] - eta[t, parent[t, i]]) * ts[t, i]) +
        // drift
        (sigma * sqrt(ts[t, i]) * z[t, i]);
    }
  }
}
model {
  // priors
  eta_anc ~ normal(0, 1);
  cuts ~ normal(0, 3);
  alpha ~ exponential(1);
  theta_bar ~ normal(0, 1);
  sigma ~ exponential(1);
  sd_gp ~ exponential(1);
  rho_gp ~ exponential(5);
  for (t in 1:N_tree) {
    z_gp[t] ~ normal(0, 1);
    for (i in 1:N_seg) {
      z[t, i] ~ normal(0, 1);
    }
  }
  
  // likelihood
  for (i in 1:N_tips) {
    vector[N_tree] lp = rep_vector(0.0, N_tree);
    for (t in 1:N_tree) {
      lp[t] += ordered_logistic_lpmf(y[i] | eta[t, i], cuts);
    }
    target += log_sum_exp(lp);
  }
}
generated quantities {
  array[N_tree, N_tips] int yrep; // predictive checks
  for (i in 1:N_tips) {
    for (t in 1:N_tree) {
      yrep[t, i] = ordered_logistic_rng(eta[t, i], cuts);
    }
  }
}
