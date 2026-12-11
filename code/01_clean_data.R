# =====================================================================
# 01_clean_data.R
# Read the Aron-Dine, Einav and Finkelstein (2013) analysis files,
# check them, and build the variables used in the project:
#   * plan factor (free care = reference) and "any cost sharing" dummy
#   * site-by-start-month and enrollment-year fixed-effect factors
#   * baseline family income terciles, defined within each site
#   * family-year out-of-pocket spending relative to the MDE
# Output: data/derived/analysis_data.rds, data/derived/initial_sample.rds
# =====================================================================

library(foreign);

# --- Read the person-year file -----------------------------------------
d = read.dta(file.path("data", "raw", "person_years.dta"), convert.factors = FALSE);
rownames(d) = NULL;

# --- Checks against AEF (2013), Table 2 ---------------------------------
plan_counts = as.vector(table(d$rand_plan_group));
stopifnot(nrow(d) == 20203,                      # person-years
          length(unique(d$person)) == 5915,      # individuals
          length(unique(d$ifamily)) == 3209,     # families (clusters)
          all(plan_counts == c(6840, 2361, 1702, 1401, 3724, 4175)),
          !anyDuplicated(d[c("person", "year")]));

# --- Plans -------------------------------------------------------------
# rand_plan_group: 1 free care, 2 25% coinsurance, 3 mixed coinsurance,
# 4 50% coinsurance, 5 95% coinsurance, 6 individual deductible.
plan_labels = c("Free care", "25% coins.", "Mixed coins.", "50% coins.",
                "95% coins.", "Indiv. deductible");
d$plan = factor(d$rand_plan_group, levels = 1:6, labels = plan_labels);
d$cs   = as.numeric(d$rand_plan_group != 1);     # any cost sharing

# --- Fixed effects used by AEF: site x start month, enrollment year -----
d$site_month = factor(paste(d$site, d$fam_start_month, sep = "_"));
d$start_year = factor(d$fam_start_year);

# --- Binary outcomes (as in AEF Table 2) --------------------------------
d$any_spending = as.numeric(d$spending > 0);
d$any_inp      = as.numeric(d$inp > 0);
d$any_out      = as.numeric(d$out > 0);

# --- Baseline family income --------------------------------------------
# fam_income is measured at enrollment (nominal 1970s dollars) and is
# constant within family except for 4 families; use the first value.
fam = d[order(d$ifamily, d$year), c("ifamily", "fam_identifier", "site", "fam_income", "rand_plan_group")];
fam = fam[!duplicated(fam$ifamily), ];
cat("Families with missing baseline income:", sum(is.na(fam$fam_income)), "of", nrow(fam), "\n");

# Site-specific tercile cutoffs. Sites entered the experiment in
# different years and have different price/income levels, so ranking
# families within site avoids comparing nominal incomes across sites.
cutoffs = data.frame(site = sort(unique(fam$site)), q1 = NA, q2 = NA);
for (s in cutoffs$site){
  inc_s = fam$fam_income[fam$site == s & !is.na(fam$fam_income)];
  cutoffs[cutoffs$site == s, c("q1", "q2")] = quantile(inc_s, probs = c(1/3, 2/3), type = 7);
}

assign_tercile = function(income, site){
  q1 = cutoffs$q1[match(site, cutoffs$site)];
  q2 = cutoffs$q2[match(site, cutoffs$site)];
  group = ifelse(income <= q1, "Low", ifelse(income <= q2, "Middle", "High"));
  return(factor(group, levels = c("Low", "Middle", "High")));
}

fam$inc_group = assign_tercile(fam$fam_income, fam$site);
fam$fam_income_base = fam$fam_income;

# Equivalized income (robustness): family income / sqrt(baseline family size),
# with its own site-specific tercile cutoffs.
fam_size = d[order(d$ifamily, d$year), c("ifamily", "baseline_fam_size")];
fam_size = fam_size[!duplicated(fam_size$ifamily), ];
fam$fam_income_eq = fam$fam_income / sqrt(fam_size$baseline_fam_size[match(fam$ifamily, fam_size$ifamily)]);
fam$inc_group_eq = factor(NA, levels = c("Low", "Middle", "High"));
for (s in unique(fam$site)){
  k  = fam$site == s & !is.na(fam$fam_income_eq);
  qs = quantile(fam$fam_income_eq[k], probs = c(1/3, 2/3), type = 7);
  fam$inc_group_eq[k] = ifelse(fam$fam_income_eq[k] <= qs[1], "Low", ifelse(fam$fam_income_eq[k] <= qs[2], "Middle", "High"));
}

d = merge(d, fam[c("ifamily", "inc_group", "fam_income_base", "inc_group_eq")], by = "ifamily", all.x = TRUE, sort = FALSE);
d = d[order(d$ifamily, d$person, d$year), ];
rownames(d) = NULL;

# Below / above the site median (used in a robustness check)
med = tapply(fam$fam_income, fam$site, median, na.rm = TRUE);
d$inc_below_median = as.numeric(d$fam_income_base <= med[as.character(d$site)]);

# Interaction regressors, written out explicitly
d$inc_mid  = as.numeric(d$inc_group == "Middle");
d$inc_high = as.numeric(d$inc_group == "High");
d$cs_low   = d$cs * as.numeric(d$inc_group == "Low");
d$cs_mid   = d$cs * d$inc_mid;
d$cs_high  = d$cs * d$inc_high;

# --- Maximum dollar expenditure (MDE) ----------------------------------
# In the RAND coinsurance plans the family's annual out-of-pocket
# spending was capped at 5, 10 or 15 percent of income, up to $1,000.
# The individual deductible plan has a separate $150-per-person cap and
# mde = 0 in the data, so the MDE variables refer to plans 2-5 only.
fam_year_oop = aggregate(out_of_pocket ~ ifamily + year, data = d, FUN = sum);
names(fam_year_oop)[3] = "fam_oop";
d = merge(d, fam_year_oop, by = c("ifamily", "year"), all.x = TRUE, sort = FALSE);
d = d[order(d$ifamily, d$person, d$year), ];
rownames(d) = NULL;

d$mde_plan  = as.numeric(d$rand_plan_group %in% 2:5);
d$mde_zero  = as.numeric(d$mde_plan == 1 & d$mde == 0);              # cap of $0: no cost sharing in practice
d$hit_mde   = as.numeric(d$mde_plan == 1 & d$mde > 0 & d$fam_oop >= d$mde - 1);  # $1 tolerance
d$mde_share = ifelse(d$mde_plan == 1 & d$fam_income_base > 0, d$mde / d$fam_income_base, NA);

# --- Winsorized total spending (robustness) -----------------------------
p99 = quantile(d$spending_infl, 0.99);
d$spending_w99 = pmin(d$spending_infl, p99);

# --- Baseline covariates (pre-randomization, from AEF) ------------------
covariates = c("female", "age_0to5", "age_6to17", "age_45plus", "age_missing",
               "white", "white_missing", "hs_grad", "more_than_hs", "educ_missing",
               "good_health", "bad_health", "health_status_missing");
for (v in covariates){
  if (anyNA(d[[v]])) { d[[v]][is.na(d[[v]])] = 0; }   # missing flags are already included
}

# --- Initial (pre-enrollment) sample for refusal / attrition ------------
init = read.dta(file.path("data", "raw", "rand_initial_sample.dta"), convert.factors = FALSE);
init$cs        = as.numeric(init$rand_plan_group != 1);
init$inc_group = assign_tercile(init$fam_income, init$site);
init$refused_or_left = as.numeric(init$refused == 1 | (!is.na(init$ever_atrit) & init$ever_atrit == 1));
init$site_contact = factor(init$contact_month_site);
rownames(init) = NULL;

# --- Save ---------------------------------------------------------------
stopifnot(nrow(d) == 20203);
saveRDS(d,    file.path("data", "derived", "analysis_data.rds"));
saveRDS(init, file.path("data", "derived", "initial_sample.rds"));
saveRDS(cutoffs, file.path("data", "derived", "tercile_cutoffs.rds"));
write.csv(cutoffs, file.path("output", "tables", "tercile_cutoffs.csv"), row.names = FALSE);

cat("Person-years with income tercile:", sum(!is.na(d$inc_group)), "\n");
print(table(d$inc_group, d$plan, useNA = "ifany"));
cat("Initial sample:", nrow(init), "persons; refused =", sum(init$refused == 1), "\n");
