# Income and the Response to Cost Sharing in the RAND Health Insurance Experiment

STAT 5200 (Applied Econometrics I), Fall 2026 — Final Project, Hongzhuo Chen.

**Question.** Does the effect of health insurance cost sharing on medical care use differ by baseline family income, and does any difference show up in *whether* care is used or in *how much* is spent?

**Answer in one line.** Cost sharing lowers the probability of any medical use by 18.1 percentage points in the lowest site-specific income tercile versus 6.7 points in the highest (difference −0.114, clustered s.e. 0.023), but low-income families do not cut dollar spending more. That pattern is consistent with the experiment's income-related out-of-pocket cap (MDE).

The report is submitted separately. `run_all.R` also copies the tables and the figure into `paper/`, where the manuscript is kept in its own repository.

## Data

The data files are not included in this repository. Download the two analysis files distributed with the replication package of

> Aron-Dine, A., L. Einav, and A. Finkelstein (2013). "The RAND Health Insurance Experiment, Three Decades Later." *Journal of Economic Perspectives* 27(1): 197–222.

| File | Content |
| --- | --- |
| `person_years.dta` | 20,203 person-years, 5,915 individuals, 3,209 family units (AEF Table 2 sample) |
| `rand_initial_sample.dta` | 6,682 individuals offered enrollment, including refusers (used for attrition) |

Sources: the [AEA/openICPSR archive](https://doi.org/10.3886/E113919V1) and the [authors' ZIP file](https://economics.mit.edu/sites/default/files/2022-08/2701_RAND_data%281%29.zip) (folder `AnalysisData/`), and place them, unmodified, in `data/raw/`. The copy used for the report has MD5 `a1a59087ab8980a4d202ed64df5f6e43` for `person_years.dta`.

## How to reproduce

Requirements: R (tested with 4.6.1) and the `foreign` package, which ships with R. No other packages are used.

```sh
# from this folder
Rscript run_all.R
```

or, in R/RStudio with the working directory set to this folder, `source("run_all.R")`. The run takes a few seconds.

## Code

All scripts use relative paths and must be run from the project folder. They follow the style of the course labs: explicit `lm()` formulas, `=` assignment, and matrix formulas for inference written out and commented.

| Script | What it does | Output |
| --- | --- | --- |
| `code/00_functions.R` | OLS with family-clustered (CR1) covariance computed as (X'X)⁻¹ [Σ X_g'u_g u_g'X_g] (X'X)⁻¹, linear combinations, cluster-robust Wald/F tests, table formatting | — |
| `code/01_clean_data.R` | Sample checks against AEF; plan and fixed-effect factors; site-specific income terciles; family-year out-of-pocket spending vs. MDE; covariates | `data/derived/*.rds`, `output/tables/tercile_cutoffs.csv` |
| `code/02_replicate_table2.R` | Replicates AEF Table 2 and compares all 72 estimates/SEs with the published values | Table 2, `table2_comparison.csv` |
| `code/03_income_heterogeneity.R` | Descriptives and balance by tercile; pooled cost sharing × tercile model; plan × tercile model and figure | Table 1, Table 3, Figure 1 |
| `code/04_robustness.R` | Seven alternative specifications; refusal/attrition by plan and income | Table 4, Table 5 |
| `code/05_validation.R` | Checks `lm()` against solve(X'X)X'y, the vectorized cluster covariance against an explicit loop over families, and the Table 2 match | `output/tables/validation.txt` |
| `run_all.R` | Runs 01–05 in order and saves `output/sessionInfo.txt` | — |

## Main specification

For person *i* in family *f* and year *t*:

Y_it = γ_M Mid_f + γ_H High_f + δ_L (CS_f × Low_f) + δ_M (CS_f × Mid_f) + δ_H (CS_f × High_f) + site×start-month FE + enrollment-year FE + ε_it

CS_f = 1 for any cost-sharing plan (free care is the reference). Income terciles are defined within site from baseline family income. Standard errors are clustered by family unit (`ifamily`, AEF's clustering variable). Binary outcomes are linear probability models.

## Checks

- Table 2: 71 of 72 estimates and standard errors equal the published values after rounding; the remaining entry (inpatient SE, 50% plan) is 264.495 vs. 265, a rounding difference. All six joint p-values match.
- Clustered standard errors: the vectorized formula agrees with an explicit loop over families to 1e-14.
- Balance: cost-sharing assignment is unrelated to income tercile given the design fixed effects (p = 0.63).

## Folder layout

```
code/            analysis scripts (00–05)
data/raw/        AEF analysis files (not in the repository; see Data)
data/derived/    cleaned data written by 01 (re-created by run_all.R)
output/tables/   .tex tables used by the paper, plus .csv versions
output/figures/  Figure 1
paper/           tables and figure copied for the manuscript (separate repository)
reference/       published AEF Table 2 values used for the comparison
```
