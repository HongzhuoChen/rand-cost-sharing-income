# =====================================================================
# 02_replicate_table2.R
# Replicate Table 2 of Aron-Dine, Einav and Finkelstein (2013):
# plan effects on utilization, relative to free care.
#   Y_it = a + sum_p b_p Plan_p + site x start-month FE + start-year FE + e_it
# OLS (linear probability model for binary outcomes), SE clustered by family.
# Output: output/tables/table2_replication.{csv,tex}
# =====================================================================

source(file.path("code", "00_functions.R"));
d = readRDS(file.path("data", "derived", "analysis_data.rds"));

outcomes = c("any_spending", "spending_infl", "any_inp", "inp_infl", "any_out", "out_infl");
outcome_labels = c("Any spending", "Total spending", "Any inpatient", "Inpatient spending",
                   "Any outpatient", "Outpatient spending");
digits = c(3, 0, 3, 0, 3, 0);

# Plan dummies written out explicitly (free care is the omitted plan)
d$plan2 = as.numeric(d$rand_plan_group == 2);   # 25% coinsurance
d$plan3 = as.numeric(d$rand_plan_group == 3);   # mixed coinsurance
d$plan4 = as.numeric(d$rand_plan_group == 4);   # 50% coinsurance
d$plan5 = as.numeric(d$rand_plan_group == 5);   # 95% coinsurance
d$plan6 = as.numeric(d$rand_plan_group == 6);   # individual deductible
plan_terms = c("plan2", "plan3", "plan4", "plan6", "plan5");   # order used in AEF Table 2

# --- Fit the six models ---------------------------------------------------
results = NULL;
models  = list();
for (y in outcomes){
  f = as.formula(paste(y, "~ plan2 + plan3 + plan4 + plan5 + plan6 + site_month + start_year"));
  m = ols_cluster(f, d, cluster = "ifamily");
  models[[y]] = m;

  # Free-care level evaluated at the sample-average fixed effects
  # (equivalent to centering the fixed-effect dummies, as AEF do).
  a_free = colMeans(m$X);
  a_free[c("plan2", "plan3", "plan4", "plan5", "plan6")] = 0;
  free = lincom(m, a_free);

  est = c(free["estimate"], m$b[plan_terms]);
  se  = c(free["se"],       m$se[plan_terms]);
  joint = wald_test(m, restriction_matrix(m, lapply(plan_terms, function(p) setNames(1, p))));

  results = rbind(results, data.frame(outcome = y, term = c("(Intercept)", paste0("rand_plan_group", c(2, 3, 4, 6, 5))),
                                      estimate = est, se = se, joint_p = joint["p"], N = m$N, clusters = m$G));
}
rownames(results) = NULL;

# --- Compare with the published values ------------------------------------
pub = read.csv(file.path("reference", "published_table2.csv"), stringsAsFactors = FALSE);
compare = NULL;
for (i in 1:nrow(results)){
  k = digits[match(results$outcome[i], outcomes)];
  for (stat in c("estimate", "standard_error")){
    value = ifelse(stat == "estimate", results$estimate[i], results$se[i]);
    p_val = as.numeric(pub$published_display[pub$outcome == results$outcome[i] &
                                             pub$term == results$term[i] & pub$statistic == stat]);
    compare = rbind(compare, data.frame(outcome = results$outcome[i], term = results$term[i], statistic = stat,
                                        replicated = value, published = p_val,
                                        abs_diff_in_last_digit = abs(value - p_val) * 10^k));
  }
}
# Rounding the replicated value to the published precision should agree;
# allow at most one unit in the last reported digit (rounding of x.5 cases).
n_exact = sum(compare$abs_diff_in_last_digit <= 0.5 + 1e-8);
cat("Table 2 entries matching published value after rounding:", n_exact, "of", nrow(compare), "\n");
stopifnot(all(compare$abs_diff_in_last_digit <= 1));
write.csv(compare, file.path("output", "tables", "table2_comparison.csv"), row.names = FALSE);
write.csv(results, file.path("output", "tables", "table2_replication.csv"), row.names = FALSE);

# --- LaTeX table -----------------------------------------------------------
row_names = c("Free care (level)", "25\\% coinsurance", "Mixed coinsurance", "50\\% coinsurance",
              "Individual deductible", "95\\% coinsurance");
lines = c("\\begin{tabular}{l*{6}{c}}", "\\toprule",
          "& \\multicolumn{2}{c}{Total} & \\multicolumn{2}{c}{Inpatient} & \\multicolumn{2}{c}{Outpatient} \\\\",
          "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
          "& Any & Spending (\\$) & Any & Spending (\\$) & Any & Spending (\\$) \\\\",
          "& (1) & (2) & (3) & (4) & (5) & (6) \\\\", "\\midrule");
for (j in 1:6){
  est_row = c(); se_row = c();
  for (y in outcomes){
    r = results[results$outcome == y, ][j, ];
    k = digits[match(y, outcomes)];
    est_row = c(est_row, paste0(fmt(r$estimate, k), ifelse(j == 1, "", stars(r$estimate, r$se))));
    se_row  = c(se_row, fmt_se(r$se, k));
  }
  lines = c(lines, paste(row_names[j], "&", paste(est_row, collapse = " & "), "\\\\"),
                   paste("", "&", paste(se_row, collapse = " & "), "\\\\"));
  if (j == 1) lines = c(lines, "\\addlinespace");
}
joint_row = sapply(outcomes, function(y) fmt_p(results$joint_p[results$outcome == y][1]));
lines = c(lines, "\\midrule",
          paste("$p$-value, all plan effects $=0$ &", paste(joint_row, collapse = " & "), "\\\\"),
          paste("Person-years &", paste(rep(fmt(nrow(d), 0), 6), collapse = " & "), "\\\\"),
          "\\bottomrule", "\\end{tabular}");
writeLines(lines, file.path("output", "tables", "table2_replication.tex"));
