# =====================================================================
# run_all.R
# Reproduce every table and figure of the project.
# Set the working directory to this folder (the one containing run_all.R),
# then run:   source("run_all.R")   or, in a terminal,   Rscript run_all.R
# Required package: foreign (ships with R). No other add-on packages.
# =====================================================================

stopifnot(file.exists(file.path("data", "raw", "person_years.dta")));
dir.create(file.path("data", "derived"),  showWarnings = FALSE, recursive = TRUE);
dir.create(file.path("output", "tables"),  showWarnings = FALSE, recursive = TRUE);
dir.create(file.path("output", "figures"), showWarnings = FALSE, recursive = TRUE);

scripts = c("01_clean_data.R",          # variables, income terciles, MDE
            "02_replicate_table2.R",    # AEF (2013) Table 2
            "03_income_heterogeneity.R",# main results, Table 1, Table 3, Figure 1
            "04_robustness.R",          # Table 4 robustness, Table 5 attrition
            "05_validation.R");         # independent numerical checks

for (s in scripts){
  cat("\n==========", s, "==========\n");
  source(file.path("code", s), echo = FALSE);
}

writeLines(capture.output(sessionInfo()), file.path("output", "sessionInfo.txt"));

# Copy the tables and figure used by the manuscript into paper/, so that
# paper/ compiles on its own (it is synced to a separate manuscript repository).
dir.create(file.path("paper", "tables"),  showWarnings = FALSE, recursive = TRUE);
dir.create(file.path("paper", "figures"), showWarnings = FALSE, recursive = TRUE);
paper_tables = c("table1_descriptives.tex", "table2_replication.tex", "table3_pooled.tex",
                 "table4_robustness.tex", "table5_attrition.tex");
file.copy(file.path("output", "tables", paper_tables), file.path("paper", "tables"), overwrite = TRUE);
file.copy(file.path("output", "figures", "fig1_plan_by_income.pdf"), file.path("paper", "figures"), overwrite = TRUE);
cat("\nDone. Tables in output/tables, figures in output/figures.\n");
