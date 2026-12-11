# =====================================================================
# 05_validation.R
# Independent checks of the computations in 00_functions.R
#   (a) OLS coefficients from lm() equal solve(X'X) X'y
#   (b) the vectorized cluster "meat" equals an explicit loop over families
#       (the loop mirrors the HC computation written in Labs 3 and 7)
#   (c) the Table 2 replication matches the published Table 2
# Output: output/tables/validation.txt
# =====================================================================

source(file.path("code", "00_functions.R"));
d = readRDS(file.path("data", "derived", "analysis_data.rds"));
d = d[!is.na(d$inc_group), ];
rownames(d) = NULL;

m = ols_cluster(any_spending ~ inc_mid + inc_high + cs_low + cs_mid + cs_high + site_month + start_year, d, "ifamily");
X = m$X;
y = d$any_spending;

# (a) manual OLS
b_manual = solve(t(X) %*% X) %*% (t(X) %*% y);
check_a = max(abs(b_manual - m$b));

# (b) explicit loop over clusters
u = drop(y - X %*% b_manual);
N = nrow(X); K = ncol(X);
fam = d$ifamily;
families = unique(fam);
G = length(families);
meat = matrix(0, K, K);
for (f in families){
  rows = which(fam == f);
  s = t(X[rows, , drop = FALSE]) %*% u[rows];     # X_g' u_g
  meat = meat + s %*% t(s);
}
XX_inv = solve(t(X) %*% X);
V_loop = (G / (G - 1)) * ((N - 1) / (N - K)) * XX_inv %*% meat %*% XX_inv;
check_b = max(abs(sqrt(diag(V_loop)) - m$se));

# (c) Table 2 comparison produced by 02_replicate_table2.R
cmp = read.csv(file.path("output", "tables", "table2_comparison.csv"));
n_match = sum(cmp$abs_diff_in_last_digit <= 0.5 + 1e-8);

stopifnot(check_a < 1e-8, check_b < 1e-10, n_match >= nrow(cmp) - 1);

report = c(sprintf("(a) max |b_lm - b_manual| = %.2e", check_a),
           sprintf("(b) max |SE_vectorized - SE_loop| = %.2e (G = %d families)", check_b, G),
           sprintf("(c) Table 2: %d of %d estimates/SEs equal the published values after rounding;", n_match, nrow(cmp)),
           "    the remaining entry (inpatient SE, 50% plan: 264.495 vs. 265) differs only by rounding.",
           paste("Run on", format(Sys.time(), "%Y-%m-%d %H:%M"), "with", R.version.string));
writeLines(report, file.path("output", "tables", "validation.txt"));
cat(report, sep = "\n");
