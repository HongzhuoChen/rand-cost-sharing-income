# Income and the Response to Cost Sharing in the RAND Health Insurance Experiment

Code for the STAT 5200 (Applied Econometrics I) final project, Fall 2026, by Hongzhuo Chen. The scripts replicate Table 2 of Aron-Dine, Einav and Finkelstein (2013) and estimate the effect of cost sharing by baseline family income tercile.

## Data

The data files are not in this repository. They come from the replication package of Aron-Dine, A., L. Einav, and A. Finkelstein (2013), "The RAND Health Insurance Experiment, Three Decades Later," *Journal of Economic Perspectives* 27(1): 197–222. The package is on [openICPSR](https://doi.org/10.3886/E113919V1) and in the [authors' ZIP file](https://economics.mit.edu/sites/default/files/2022-08/2701_RAND_data%281%29.zip), folder `AnalysisData/`.

Copy two files, unmodified, into `data/raw/`:

- `person_years.dta`: 20,203 person-years, the main sample.
- `rand_initial_sample.dta`: 6,682 individuals offered enrollment, used for the attrition table.

## Run

R 4.6.1 was used. The only package is `foreign`, which ships with R. From this folder, run

```sh
Rscript run_all.R
```

The run takes a few seconds. Results are written to `output/tables/` and `output/figures/`. The tables and figure used in the report are also copied to `paper/`.

## Scripts

| Script | Produces |
| --- | --- |
| `code/00_functions.R` | Functions used by the other scripts: OLS, family-clustered standard errors, Wald tests |
| `code/01_clean_data.R` | Cleaned data in `data/derived/` and the income tercile cutoffs |
| `code/02_replicate_table2.R` | Table 2 and its comparison with the published values |
| `code/03_income_heterogeneity.R` | Tables 1 and 3 and Figure 1 |
| `code/04_robustness.R` | Tables 4 and 5 |
| `code/05_validation.R` | Checks of the OLS and clustered standard error computations and of the Table 2 match |

Table and figure numbers follow the report. `reference/published_table2.csv` holds the published values that `02_replicate_table2.R` compares against.
