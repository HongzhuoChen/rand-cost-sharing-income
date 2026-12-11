# =====================================================================
# 04_robustness.R
# Robustness of the pooled income-heterogeneity results (03) and
# differential refusal/attrition by plan and income.
#
# Specifications (outcomes: any spending, total spending):
#   (1) Baseline (03)
#   (2) Total spending winsorized at the 99th percentile
#   (3) + pre-randomization covariates
#   (4) + covariates and CS x covariate interactions (age, sex, race, health)
#   (5) Drop coinsurance families whose MDE is $0 (no cost sharing in practice)
#   (6) Drop the individual-deductible plan
#   (7) Two income groups: below / above the site median
# Output: output/tables/table4_robustness.{csv,tex}, table5_attrition.{csv,tex}
# =====================================================================

source(file.path("code", "00_functions.R"));
d_all = readRDS(file.path("data", "derived", "analysis_data.rds"));
d = d_all[!is.na(d_all$inc_group), ];
rownames(d) = NULL;

covariates = c("female", "age_0to5", "age_6to17", "age_45plus", "age_missing",
               "white", "white_missing", "hs_grad", "more_than_hs", "educ_missing",
               "good_health", "bad_health", "health_status_missing");
het_vars = c("female", "age_0to5", "age_6to17", "age_45plus", "white", "bad_health");
for (v in het_vars){ d[[paste0("cs_x_", v)]] = d$cs * d[[v]]; }

base_rhs = "inc_mid + inc_high + cs_low + cs_mid + cs_high";
fe_rhs   = "site_month + start_year";

# Run one specification and return the three tercile effects,
# the Low - High difference and the equality p-value.
run_spec = function(spec, y, data, extra_rhs = ""){
  rhs = paste(base_rhs, extra_rhs, fe_rhs, sep = " + ");
  rhs = gsub("\\+  \\+", "+", rhs);
  m = ols_cluster(as.formula(paste(y, "~", rhs)), data, "ifamily");
  dLH = lincom(m, pick(m, c(cs_low = 1, cs_high = -1)));
  eq  = wald_test(m, restriction_matrix(m, list(c(cs_low = 1, cs_mid = -1), c(cs_low = 1, cs_high = -1))));
  data.frame(spec = spec, outcome = y,
             low = m$b["cs_low"], low_se = m$se["cs_low"],
             mid = m$b["cs_mid"], mid_se = m$se["cs_mid"],
             high = m$b["cs_high"], high_se = m$se["cs_high"],
             diff = dLH["estimate"], diff_se = dLH["se"], p_equal = eq["p"], N = m$N);
}

# Two-group version (below / above site median)
run_two_groups = function(spec, y, data){
  data$cs_below = data$cs * data$inc_below_median;
  data$cs_above = data$cs * (1 - data$inc_below_median);
  m = ols_cluster(as.formula(paste(y, "~ inc_below_median + cs_below + cs_above +", fe_rhs)), data, "ifamily");
  dLH = lincom(m, pick(m, c(cs_below = 1, cs_above = -1)));
  data.frame(spec = spec, outcome = y,
             low = m$b["cs_below"], low_se = m$se["cs_below"], mid = NA, mid_se = NA,
             high = m$b["cs_above"], high_se = m$se["cs_above"],
             diff = dLH["estimate"], diff_se = dLH["se"], p_equal = 2 * pnorm(-abs(dLH["estimate"] / dLH["se"])),
             N = m$N);
}

specs = c("(1) Baseline", "(2) Spending winsorized at p99", "(3) + Baseline covariates",
          "(4) + Covariates and CS $\\times$ covariates", "(5) Drop families with MDE $=$ \\$0",
          "(6) Drop individual deductible plan", "(7) Two groups: below/above site median",
          "(8) Terciles of income / $\\sqrt{\\text{family size}}$");

# Data set for (8): rebuild the tercile regressors from equivalized income
d_eq = d_all[!is.na(d_all$inc_group_eq), ];
rownames(d_eq) = NULL;
d_eq$inc_mid  = as.numeric(d_eq$inc_group_eq == "Middle");
d_eq$inc_high = as.numeric(d_eq$inc_group_eq == "High");
d_eq$cs_low   = d_eq$cs * as.numeric(d_eq$inc_group_eq == "Low");
d_eq$cs_mid   = d_eq$cs * d_eq$inc_mid;
d_eq$cs_high  = d_eq$cs * d_eq$inc_high;

rob = NULL;
for (y in c("any_spending", "spending_infl")){
  rob = rbind(rob, run_spec(specs[1], y, d));
  if (y == "spending_infl"){   # winsorizing only matters for the dollar outcome
    r2 = run_spec(specs[2], "spending_w99", d);
    r2$outcome = "spending_infl";
    rob = rbind(rob, r2);
  }
  rob = rbind(rob,
    run_spec(specs[3], y, d, paste(covariates, collapse = " + ")),
    run_spec(specs[4], y, d, paste(c(covariates, paste0("cs_x_", het_vars)), collapse = " + ")),
    run_spec(specs[5], y, d[d$mde_zero == 0, ]),
    run_spec(specs[6], y, d[d$rand_plan_group != 6, ]),
    run_two_groups(specs[7], y, d),
    run_spec(specs[8], y, d_eq));
}
rownames(rob) = NULL;
write.csv(rob, file.path("output", "tables", "table4_robustness.csv"), row.names = FALSE);

# --- LaTeX: two panels ------------------------------------------------------
cell = function(e, s, k){ ifelse(is.na(e), "", paste0(fmt(e, k), stars(e, s), " ", fmt_se(s, k))); }
tab4 = c("\\begin{tabular}{lccccc}", "\\toprule",
         "Specification & Low & Middle & High & Low $-$ High & $p$ (equal) \\\\", "\\midrule");
panels = c(any_spending = "Panel A. Any spending (probability)", spending_infl = "Panel B. Total spending (2011 \\$)");
for (y in names(panels)){
  k = ifelse(y == "any_spending", 3, 0);
  tab4 = c(tab4, paste0("\\multicolumn{6}{l}{\\textit{", panels[y], "}} \\\\"));
  s = rob[rob$outcome == y, ];
  for (i in 1:nrow(s)){
    tab4 = c(tab4, paste(s$spec[i], "&", cell(s$low[i], s$low_se[i], k), "&", cell(s$mid[i], s$mid_se[i], k), "&",
                         cell(s$high[i], s$high_se[i], k), "&", cell(s$diff[i], s$diff_se[i], k), "&",
                         fmt_p(s$p_equal[i]), "\\\\"));
  }
  if (y == "any_spending") tab4 = c(tab4, "\\addlinespace");
}
tab4 = c(tab4, "\\bottomrule", "\\end{tabular}");
writeLines(tab4, file.path("output", "tables", "table4_robustness.tex"));

# =====================================================================
# Refusal and attrition by plan and income (initial enrollment sample)
# =====================================================================
init = readRDS(file.path("data", "derived", "initial_sample.rds"));
init = init[!is.na(init$inc_group), ];
rownames(init) = NULL;
init$inc_mid  = as.numeric(init$inc_group == "Middle");
init$inc_high = as.numeric(init$inc_group == "High");
init$cs_low   = init$cs * as.numeric(init$inc_group == "Low");
init$cs_mid   = init$cs * init$inc_mid;
init$cs_high  = init$cs * init$inc_high;

m_att = ols_cluster(refused_or_left ~ inc_mid + inc_high + cs_low + cs_mid + cs_high + site_contact,
                    init, "fam_identifier");
att_diff = lincom(m_att, pick(m_att, c(cs_low = 1, cs_high = -1)));
att_eq   = wald_test(m_att, restriction_matrix(m_att, list(c(cs_low = 1, cs_mid = -1), c(cs_low = 1, cs_high = -1))));
fc_rate  = tapply(init$refused_or_left[init$cs == 0], init$inc_group[init$cs == 0], mean)[c("Low", "Middle", "High")];
n_grp    = table(init$inc_group)[c("Low", "Middle", "High")];

att = data.frame(group = c("Low", "Middle", "High", "Low - High"),
                 free_care_rate = c(fc_rate, NA),
                 cs_effect = c(m_att$b[c("cs_low", "cs_mid", "cs_high")], att_diff["estimate"]),
                 se = c(m_att$se[c("cs_low", "cs_mid", "cs_high")], att_diff["se"]),
                 persons = c(n_grp, NA), p_equal = att_eq["p"]);
rownames(att) = NULL;
write.csv(att, file.path("output", "tables", "table5_attrition.csv"), row.names = FALSE);
print(att);

tab5 = c("\\begin{tabular}{lcccc}", "\\toprule",
         "& Low & Middle & High & Low $-$ High \\\\", "\\midrule",
         paste("Refused or left, free care (mean) &", paste(fmt(fc_rate, 3), collapse = " & "), "& \\\\"),
         paste("Cost sharing $-$ free care &",
               paste(sapply(1:4, function(i) paste0(fmt(att$cs_effect[i], 3), stars(att$cs_effect[i], att$se[i]))), collapse = " & "), "\\\\"),
         paste("&", paste(fmt_se(att$se, 3), collapse = " & "), "\\\\"),
         paste("Persons offered enrollment &", paste(fmt(as.numeric(n_grp), 0), collapse = " & "), "& \\\\"),
         paste("$p$-value, equal effects across terciles & \\multicolumn{4}{c}{", fmt_p(att_eq["p"]), "} \\\\"),
         "\\bottomrule", "\\end{tabular}");
writeLines(tab5, file.path("output", "tables", "table5_attrition.tex"));

print(rob[, c("spec", "outcome", "low", "mid", "high", "diff", "diff_se", "p_equal", "N")]);
