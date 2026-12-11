# =====================================================================
# 00_functions.R
# Helper functions used by all analysis scripts.
# Inference follows the matrix formulas from the course notes and labs:
#   b    = (X'X)^{-1} X'y
#   V_CR = c * (X'X)^{-1} [ sum_g X_g' u_g u_g' X_g ] (X'X)^{-1}
# with the Stata-style small-sample factor c = G/(G-1) * (N-1)/(N-K).
# =====================================================================

# --- OLS with standard errors clustered by family ----------------------
# formula : an explicit lm() formula
# data    : data frame
# cluster : name of the cluster variable (family identifier)
ols_cluster = function(formula, data, cluster){
  fit = lm(formula, data = data, x = TRUE);
  X   = fit$x;                         # design matrix actually used
  u   = residuals(fit);                # OLS residuals
  g   = data[[cluster]][match(rownames(X), rownames(data))];  # cluster of each row used
  stopifnot(!anyNA(g));

  # drop columns lm() could not estimate (perfect collinearity)
  keep = !is.na(coef(fit));
  X = X[, keep, drop = FALSE];
  b = coef(fit)[keep];

  N = nrow(X);
  K = ncol(X);
  G = length(unique(g));

  XX_inv = solve(crossprod(X));                       # (X'X)^{-1}
  score  = rowsum(X * u, group = g, reorder = FALSE); # X_g'u_g, one row per family
  meat   = crossprod(score);                          # sum_g X_g'u_g u_g'X_g
  c_adj  = (G / (G - 1)) * ((N - 1) / (N - K));       # CR1 small-sample factor
  V      = c_adj * XX_inv %*% meat %*% XX_inv;
  dimnames(V) = list(names(b), names(b));

  output = list();
  output$b    = b;          # coefficient estimates
  output$V    = V;          # cluster-robust covariance matrix
  output$se   = sqrt(diag(V));
  output$X    = X;          # design matrix (needed for linear combinations)
  output$N    = N;
  output$K    = K;
  output$G    = G;
  output$yvar = all.vars(formula)[1];
  return(output);
}

# --- Linear combination a'b and its standard error ---------------------
lincom = function(model, a){
  est = sum(a * model$b);
  se  = sqrt(drop(t(a) %*% model$V %*% a));
  return(c(estimate = est, se = se));
}

# --- Selection vector that picks named coefficients --------------------
# weights: named numeric vector, e.g. c(cs_low = 1, cs_high = -1)
pick = function(model, weights){
  a = rep(0, length(model$b));
  names(a) = names(model$b);
  stopifnot(all(names(weights) %in% names(a)));
  a[names(weights)] = weights;
  return(a);
}

# --- Cluster-robust Wald test of R b = 0 -------------------------------
# R is a q x K matrix. The statistic is W/q compared with F(q, G-1),
# the convention used by Stata's "test" after clustered regressions.
wald_test = function(model, R){
  Rb = R %*% model$b;
  W  = drop(t(Rb) %*% solve(R %*% model$V %*% t(R)) %*% Rb);
  q  = nrow(R);
  F_stat = W / q;
  p  = pf(F_stat, df1 = q, df2 = model$G - 1, lower.tail = FALSE);
  return(c(F = F_stat, df1 = q, df2 = model$G - 1, p = p));
}

# --- Build R from a list of selection vectors ----------------------------
restriction_matrix = function(model, list_of_weights){
  R = NULL;
  for (w in list_of_weights){
    R = rbind(R, pick(model, w));
  }
  return(R);
}

# --- Formatting helpers for LaTeX tables ---------------------------------
fmt = function(x, digits){
  out = formatC(x, format = "f", digits = digits, big.mark = ",");
  return(sub("^-", "$-$", out));   # typographic minus sign in LaTeX
}
fmt_se = function(x, digits){
  paste0("(", formatC(x, format = "f", digits = digits, big.mark = ","), ")");
}
fmt_p = function(p){
  ifelse(p < 0.001, "$<$0.001", formatC(p, format = "f", digits = 3));
}
stars = function(est, se){
  z = abs(est / se);
  ifelse(z > 2.576, "$^{***}$", ifelse(z > 1.960, "$^{**}$", ifelse(z > 1.645, "$^{*}$", "")));
}
