# =====================================================================
# 03_income_heterogeneity.R
# Do responses to cost sharing differ by baseline family income?
#
# Pooled model (main specification):
#   Y_it = a_M Mid_f + a_H High_f
#        + d_L (CS_f x Low_f) + d_M (CS_f x Mid_f) + d_H (CS_f x High_f)
#        + site x start-month FE + start-year FE + e_it
# CS_f = 1 for any cost-sharing plan. d_L, d_M, d_H are the effects of
# cost sharing within each site-specific income tercile.
#
# Plan-specific model: each of the five cost-sharing plans interacted
# with the three income terciles (15 effects).
# Output: output/tables/table1_descriptives.tex, table3_pooled.tex,
#         output/figures/fig1_plan_by_income.pdf, csv versions.
# =====================================================================

source(file.path("code", "00_functions.R"));
d_all = readRDS(file.path("data", "derived", "analysis_data.rds"));
d = d_all[!is.na(d_all$inc_group), ];
rownames(d) = NULL;
cat("Heterogeneity sample:", nrow(d), "person-years,", length(unique(d$ifamily)), "families\n");

groups = c("Low", "Middle", "High");
outcomes = c("any_spending", "spending_infl", "any_inp", "inp_infl", "any_out", "out_infl");
digits = c(3, 0, 3, 0, 3, 0);

# =====================================================================
# 1. Descriptive statistics and balance by income tercile
# =====================================================================
desc = NULL;
for (g in groups){
  s  = d[d$inc_group == g, ];
  fc = s[s$cs == 0, ];
  fam_s = s[!duplicated(s$ifamily), ];
  desc = rbind(desc, data.frame(
    group            = g,
    families         = nrow(fam_s),
    person_years     = nrow(s),
    income_median    = median(fam_s$fam_income_base),
    share_cs         = mean(s$cs),
    fc_spending      = mean(fc$spending_infl),
    fc_any           = mean(fc$any_spending),
    fc_out           = mean(fc$out_infl),
    fc_inp           = mean(fc$inp_infl),
    mde_median       = median(s$mde[s$mde_plan == 1]),
    mde_share_median = median(s$mde_share[s$mde_plan == 1], na.rm = TRUE),
    mde_zero         = mean(s$mde_zero[s$mde_plan == 1]),
    hit_mde          = mean(s$hit_mde[s$mde_plan == 1])
  ));
}
write.csv(desc, file.path("output", "tables", "table1_descriptives.csv"), row.names = FALSE);

# Balance: is cost-sharing assignment related to income tercile,
# given the site x start-month and start-year strata?
m_bal = ols_cluster(cs ~ inc_mid + inc_high + site_month + start_year, d, "ifamily");
bal   = wald_test(m_bal, restriction_matrix(m_bal, list(c(inc_mid = 1), c(inc_high = 1))));
cat("Balance test p-value (CS on income terciles):", bal["p"], "\n");

tab1 = c("\\begin{tabular}{lccc}", "\\toprule",
         "& Low income & Middle income & High income \\\\", "\\midrule",
         paste("Families &", paste(fmt(desc$families, 0), collapse = " & "), "\\\\"),
         paste("Person-years &", paste(fmt(desc$person_years, 0), collapse = " & "), "\\\\"),
         paste("Median baseline family income (nominal \\$) &", paste(fmt(desc$income_median, 0), collapse = " & "), "\\\\"),
         paste("Share in a cost-sharing plan &", paste(fmt(desc$share_cs, 3), collapse = " & "), "\\\\"),
         "\\addlinespace", "\\multicolumn{4}{l}{\\textit{Free-care plan, annual means (2011 \\$)}} \\\\",
         paste("\\quad Any spending &", paste(fmt(desc$fc_any, 3), collapse = " & "), "\\\\"),
         paste("\\quad Total spending &", paste(fmt(desc$fc_spending, 0), collapse = " & "), "\\\\"),
         paste("\\quad Outpatient spending &", paste(fmt(desc$fc_out, 0), collapse = " & "), "\\\\"),
         paste("\\quad Inpatient spending &", paste(fmt(desc$fc_inp, 0), collapse = " & "), "\\\\"),
         "\\addlinespace", "\\multicolumn{4}{l}{\\textit{Coinsurance plans (25\\%, mixed, 50\\%, 95\\%)}} \\\\",
         paste("\\quad Median MDE (nominal \\$) &", paste(fmt(desc$mde_median, 0), collapse = " & "), "\\\\"),
         paste("\\quad Median MDE / family income &", paste(fmt(desc$mde_share_median, 3), collapse = " & "), "\\\\"),
         paste("\\quad Share of person-years with MDE $= 0$ &", paste(fmt(desc$mde_zero, 3), collapse = " & "), "\\\\"),
         paste("\\quad Share of person-years in families reaching MDE &", paste(fmt(desc$hit_mde, 3), collapse = " & "), "\\\\"),
         "\\bottomrule", "\\end{tabular}");
writeLines(tab1, file.path("output", "tables", "table1_descriptives.tex"));
saveRDS(list(desc = desc, balance = bal), file.path("output", "tables", "table1_objects.rds"));

# =====================================================================
# 2. Pooled model: any cost sharing x income tercile
# =====================================================================
pooled = NULL;
pooled_models = list();
for (y in outcomes){
  f = as.formula(paste(y, "~ inc_mid + inc_high + cs_low + cs_mid + cs_high + site_month + start_year"));
  m = ols_cluster(f, d, cluster = "ifamily");
  pooled_models[[y]] = m;

  diff_LH = lincom(m, pick(m, c(cs_low = 1, cs_high = -1)));
  eq_test = wald_test(m, restriction_matrix(m, list(c(cs_low = 1, cs_mid = -1), c(cs_low = 1, cs_high = -1))));
  fc_mean = tapply(d[[y]][d$cs == 0], d$inc_group[d$cs == 0], mean)[groups];

  pooled = rbind(pooled, data.frame(
    outcome = y,
    group   = c(groups, "Low - High"),
    estimate = c(m$b[c("cs_low", "cs_mid", "cs_high")], diff_LH["estimate"]),
    se       = c(m$se[c("cs_low", "cs_mid", "cs_high")], diff_LH["se"]),
    free_care_mean = c(fc_mean, NA),
    pct_of_free_care = c(100 * m$b[c("cs_low", "cs_mid", "cs_high")] / fc_mean, NA),
    p_equal = eq_test["p"],
    N = m$N, clusters = m$G));
}
rownames(pooled) = NULL;
write.csv(pooled, file.path("output", "tables", "table3_pooled.csv"), row.names = FALSE);

# LaTeX version of the pooled table
get = function(y, g, col){ pooled[pooled$outcome == y & pooled$group == g, col]; }
row_lab = c(Low = "Cost sharing $\\times$ Low income", Middle = "Cost sharing $\\times$ Middle income",
            High = "Cost sharing $\\times$ High income", "Low - High" = "Difference: Low $-$ High");
tab3 = c("\\begin{tabular}{l*{6}{c}}", "\\toprule",
         "& \\multicolumn{2}{c}{Total} & \\multicolumn{2}{c}{Inpatient} & \\multicolumn{2}{c}{Outpatient} \\\\",
         "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}",
         "& Any & Spending (\\$) & Any & Spending (\\$) & Any & Spending (\\$) \\\\",
         "& (1) & (2) & (3) & (4) & (5) & (6) \\\\", "\\midrule");
for (g in c(groups, "Low - High")){
  if (g == "Low - High") tab3 = c(tab3, "\\addlinespace");
  e = sapply(seq_along(outcomes), function(j){ y = outcomes[j];
        paste0(fmt(get(y, g, "estimate"), digits[j]), stars(get(y, g, "estimate"), get(y, g, "se"))); });
  s = sapply(seq_along(outcomes), function(j){ fmt_se(get(outcomes[j], g, "se"), digits[j]); });
  tab3 = c(tab3, paste(row_lab[g], "&", paste(e, collapse = " & "), "\\\\"),
                 paste("&", paste(s, collapse = " & "), "\\\\"));
}
p_row = sapply(outcomes, function(y) fmt_p(get(y, "Low", "p_equal")));
tab3 = c(tab3, "\\midrule",
         paste("$p$-value, equal effects across terciles &", paste(p_row, collapse = " & "), "\\\\"),
         "\\addlinespace", "\\multicolumn{7}{l}{\\textit{Effect as \\% of the tercile's free-care mean}} \\\\");
for (g in groups){
  pc = sapply(outcomes, function(y) fmt(get(y, g, "pct_of_free_care"), 1));
  tab3 = c(tab3, paste("\\quad", g, "income &", paste(pc, collapse = " & "), "\\\\"));
}
tab3 = c(tab3, "\\midrule",
         paste("Person-years &", paste(rep(fmt(nrow(d), 0), 6), collapse = " & "), "\\\\"),
         paste("Families (clusters) &", paste(rep(fmt(length(unique(d$ifamily)), 0), 6), collapse = " & "), "\\\\"),
         "\\bottomrule", "\\end{tabular}");
writeLines(tab3, file.path("output", "tables", "table3_pooled.tex"));

# =====================================================================
# 3. Plan-specific model: each plan x income tercile
# =====================================================================
plans = c(2, 3, 4, 6, 5);   # AEF order: 25%, mixed, 50%, indiv. deductible, 95%
plan_names = c("25%", "Mixed", "50%", "Indiv. ded.", "95%");
inter_terms = c();
for (p in plans){
  for (g in groups){
    v = paste0("p", p, "_", g);
    d[[v]] = as.numeric(d$rand_plan_group == p & d$inc_group == g);
    inter_terms = c(inter_terms, v);
  }
}

by_plan = NULL;
plan_tests = NULL;
for (y in c("spending_infl", "any_spending")){
  f = as.formula(paste(y, "~ inc_mid + inc_high +", paste(inter_terms, collapse = " + "), "+ site_month + start_year"));
  m = ols_cluster(f, d, cluster = "ifamily");
  for (j in seq_along(plans)){
    for (g in groups){
      v = paste0("p", plans[j], "_", g);
      by_plan = rbind(by_plan, data.frame(outcome = y, plan = plan_names[j], group = g,
                                          estimate = m$b[v], se = m$se[v]));
    }
  }
  # H0: within every plan, the effect is the same in all three terciles (10 restrictions)
  w = list();
  for (p in plans){
    w[[length(w) + 1]] = setNames(c(1, -1), paste0("p", p, c("_Low", "_Middle")));
    w[[length(w) + 1]] = setNames(c(1, -1), paste0("p", p, c("_Low", "_High")));
  }
  plan_tests = rbind(plan_tests, data.frame(outcome = y, t(wald_test(m, restriction_matrix(m, w)))));
}
rownames(by_plan) = NULL;
write.csv(by_plan, file.path("output", "tables", "plan_by_income.csv"), row.names = FALSE);
write.csv(plan_tests, file.path("output", "tables", "plan_by_income_tests.csv"), row.names = FALSE);
print(plan_tests);

# --- Figure 1: grouped bars by plan and income tercile -----------------
# Style follows the figures4papers house style (scientific-figure-making skill),
# set in Times:
# one blue at three lightness steps for the ordered terciles, top and right
# spines removed, no grid, frameless legend in its own panel, bold panel letters.
blue_main = "#0F4D92";
tint = function(hex, a){ rgb(t(col2rgb(hex) * a + 255 * (1 - a)), maxColorValue = 255); };
cols = c(Low = tint(blue_main, 1), Middle = tint(blue_main, 0.6), High = tint(blue_main, 0.3));
fig_groups = c("All plans", plan_names);
centers = c(1, 2.3, 3.3, 4.3, 5.3, 6.3);   # gap after the pooled group
bar_w = 0.27;
fig_panels = list(
  any_spending  = list(title = "Any spending",   ylab = "Effect (percentage points)", scale = 100),
  spending_infl = list(title = "Total spending", ylab = "Effect (2011 dollars)",      scale = 1));

pdf(file.path("output", "figures", "fig1_plan_by_income.pdf"), width = 7.5, height = 3.4,
    family = "Times", pointsize = 10.5);
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, 0.12));
par(mar = c(2.8, 4.8, 2.4, 0.8), mgp = c(3.4, 0.6, 0), las = 1, tcl = -0.3);
for (k in seq_along(fig_panels)){
  y = names(fig_panels)[k];
  sp = fig_panels[[y]];
  s_pool = pooled[pooled$outcome == y & pooled$group %in% groups, c("group", "estimate", "se")];
  s = rbind(data.frame(plan = "All plans", s_pool), by_plan[by_plan$outcome == y, c("plan", "group", "estimate", "se")]);
  est = s$estimate * sp$scale;
  lo = est - 1.96 * s$se * sp$scale;
  hi = est + 1.96 * s$se * sp$scale;
  ticks = pretty(c(lo, hi, 0), n = 6);
  plot(NA, xlim = c(0.5, 6.75), ylim = range(ticks), axes = FALSE, xlab = "", ylab = sp$ylab);
  axis(2, at = ticks, labels = formatC(ticks, format = "d", big.mark = ","), lwd = 1.5);
  x = centers[match(s$plan, fig_groups)] + (match(s$group, groups) - 2) * bar_w;
  rect(x - bar_w / 2, pmin(0, est), x + bar_w / 2, pmax(0, est), col = cols[s$group], border = NA);
  segments(0.5, 0, 6.75, 0, lwd = 1.5);   # zero line
  arrows(x, lo, x, hi, angle = 90, code = 3, length = 0.022, lwd = 0.9);
  mtext(c("All\nplans", "25%", "Mixed", "50%", "Indiv.\nded.", "95%"), side = 1, at = centers,
        line = 0.4, padj = 1, cex = 0.85, font = c(2, rep(1, 5)));
  mtext(sp$title, side = 3, line = 0.8, font = 2);
  mtext(letters[k], side = 3, line = 0.8, at = -0.9, font = 2, cex = 1.5);
}
par(mar = c(0, 0, 0, 0));
plot.new();
legend("center", legend = paste(groups, "income"), fill = cols, border = NA, horiz = TRUE,
       bty = "n", x.intersp = 0.5, text.width = 0.12);
dev.off();

print(pooled[, c("outcome", "group", "estimate", "se", "pct_of_free_care", "p_equal")]);
