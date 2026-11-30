data {
  int<lower=1> N_tips;                        // number of tips
  int<lower=1> N_tree;                        // number of trees
  int<lower=1> N_seg;                         // number of tree segments
  array[N_tree, N_seg] int<lower=1> node_seq; // index of tree nodes
  array[N_tree, N_seg] int<lower=0> parent;   // index of parent nodes
  array[N_tree, N_seg] real ts;               // time since parent
  array[N_tips] int y;                        // observed data
}
parameters {
  vector[N_tree] eta_anc;      // ancestral states
  ordered[2] cuts;             // cut points
  real<lower=0> alpha;         // selection rate
  real theta;                  // optimum value
  real<lower=0> sigma;         // drift rate
  array[N_tree, N_seg] real z; // drift z-scores
}
transformed parameters {
  array[N_tree, N_seg] real eta;
  for (t in 1:N_tree) {
    eta[t, node_seq[t, 1]] = eta_anc[t];
    for (i in 2:N_seg) {
      eta[t, node_seq[t, i]] = 
        eta[t, parent[t, i]] + 
        (alpha * (theta - eta[t, parent[t, i]]) * ts[t, i]) + // selection
        (sigma * sqrt(ts[t, i]) * z[t, i]);                   // drift
    }
  }
}
model {
  // prior
  eta_anc ~ normal(0, 1);
  cuts ~ normal(0, 3);
  alpha ~ exponential(1);
  theta ~ normal(0, 1);
  sigma ~ exponential(1);
  for (t in 1:N_tree) {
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
  array[N_tree, N_tips] real yrep; // predictive checks
  for (i in 1:N_tips) {
    for (t in 1:N_tree) {
      yrep[t, i] = ordered_logistic_rng(eta[t, i], cuts);
    }
  }
}
