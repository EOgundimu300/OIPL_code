# Penalized binomial regression

R code and data for the article

Ogundimu, E. O. and Nadhrah, D. A. Finiteness, moments and bias in penalized binomial regression.

Table, figure, theorem and section numbers below refer to the article and its Supplementary Material.

## Files

| File | Contents |
| --- | --- |
| `run_all.R` | Repeats the enumerations and data analysis, reads the simulation summaries and writes all tables and figures |
| `test_interface.R` | Checks the model-fitting and prediction methods independently of the saved results |
| `obsinfo_core.R` | Likelihoods, penalties and adjusted scores, model fitting, separation checks and profile sets |
| `intro.R` | Table 1 and the unequal allocation in Section 5.2 |
| `logistic_moments.R`, `logistic_checks.R` | Table 2 and the lower bounds in Section 5.1 |
| `doses.R`, `augmented.R` | Table 3 |
| `enumeration.R` | Tables S1 and S2 and the intercept-only example in Section 1 |
| `clinical.R`, `profile_check.R` | Endometrial cancer analysis (Table S5) and the example of competing maxima |
| `make_figures.R` | Figures 1 and S1 |
| `software_checks.R` | Comparison with the R packages logistf and brglm2 in Section 1 |
| `obsinfo_simulation.R` | Simulation study: expected and observed information penalties and adjusted score |
| `combined_fit.R`, `replay_*.R`, `restart_*.R` | Fits of all five estimators to the simulated samples (Tables S3 and S4) |
| `design.R` | First-order terms and separation probabilities for the simulation settings (Table S4) |
| `article_tables.R`, `check_results.R` | Layout of the tables and checks of the results |
| `Endometrial.dat` | Endometrial cancer data |
| `archive/` | Replication counts and rounded summaries of the original simulation run, used for comparison |
| `results/` | Unrounded results |
| `tables/` | Tables 1 to 3 and S1 to S5 |
| `dose_profile.pdf`, `endometrial_profiles.pdf` | Figures 1 and S1 |

## Requirements

The code uses only packages included with R. The exception is `software_checks.R`, which needs logistf and brglm2 (versions 1.26.1 and 1.1.1 were used). If Rmpfr is installed, `profile_check.R` repeats its evaluations in high precision. The figures require an R installation with Cairo support. Run all commands from the directory that contains the R files and `Endometrial.dat`.

This release was tested with R 4.5.0 under Linux. The original simulation study used R 4.4.0.

## Data

`Endometrial.dat` contains the 79 endometrial cancer cases analysed by Heinze and Schemper (2002), as distributed with Agresti (2015), *Foundations of Linear and Generalized Linear Models*, at https://www.alanagresti.com/glm/data/Endometrial.dat. The columns are NV (neovascularization, 0 or 1), PI (pulsatility index), EH (endometrial height) and HG (histology grade, 1 for high grade). The same data are available as `endometrial` in the R package brglm2.

## Fitting a model

```r
source("obsinfo_core.R")
dat <- read.table("Endometrial.dat", header = TRUE)
fit <- obsinfo_fit(HG ~ NV + PI + EH, data = dat, link = "probit",
                   method = "C", lambda = 1 / nrow(dat)^2)
summary(fit)
```

This fits criterion (9) with λ = 1/N², where N is the total number of trials. For grouped data use `cbind(successes, failures)` and count trials across both columns of the rows used for fitting. The extra term affects the log-likelihood alone. The two information matrices use the original counts. Formula offsets are unsupported.

| `method` | Estimator |
| --- | --- |
| `"C"` | Combined penalty P\*, with λL added if `lambda` is positive |
| `"E"` | Penalty with half the log-determinant of expected information |
| `"O"` | Penalty with half the log-determinant of observed information (the default) |
| `"A"` | Adjusted score |
| `"ML"` | Maximum likelihood |

The links are logit, probit, cloglog, loglog and cauchit. The combined penalty is not available for cauchit, for which its criterion is unbounded (Section 2.3). A positive `lambda` can be used with every method except `"A"`.

With methods E, O and C, `a` is positive and defaults to one half. The fitting routine selects the highest local maximum found. When two rows of the model matrix are close, the search can miss a higher maximum with large coefficients. For method A the routine selects the root nearest the expected-information fit when available. It measures distances on the working scale. Use `scale = FALSE` for distances on the original scale. The individual attempts are recorded in `fit$fit$history`.

The example in Table 1(a) illustrates how to supply a further starting value on the original scale.

```r
source("obsinfo_core.R")
doses <- data.frame(x = c(0, 0.01, 1), y = c(4, 12, 16))
summary(obsinfo_fit(cbind(y, 16 - y) ~ x, data = doses, link = "logit",
                    method = "E", starts = c(-1, 200)))
```

The summary lists both maxima, with slopes 3.60 and 204.33. With `lambda = 1 / 48^2` the estimate is 3.59.

`confint(fit)` computes profile sets for likelihood methods. When the set is disconnected the printed limits give its hull. For `ci <- confint(fit)`, inspect `attr(ci, "components")` for the separate intervals and `attr(ci, "status")` for unresolved profiles. Use `confint(fit, type = "wald")` for Wald intervals, including those for the adjusted score. Run `Rscript test_interface.R` to check the fitting routines.

## Tables and figures

```sh
Rscript run_all.R
```

This takes about two minutes. It writes the tables to `tables/`, the unrounded results to `results/` and the figures to the two PDF files. It stops if one of its internal checks fails; these compare selected results with the article and the separate programs with one another. Four larger files with the fits to every possible sample are also written to `results/`. The simulation results in Tables S3 and S4 are read from `results/` and are not recomputed. In RStudio, use `source("run_all.R", chdir = TRUE)`.

Starting values that do not converge within the iteration limit are discarded. The columns `failed_starts` in `results/` give their number. In the logistic model, raising the limit from 90 to 5000 iterations changes no entry of Table 2.

```sh
Rscript make_figures.R
Rscript software_checks.R
```

The first command redraws the figures from the stored results. The second fits all 4913 samples of Section 1 with logistf and brglm2. It takes less than a minute and must follow `run_all.R`.

## Simulation study (Appendix S3)

To refit all five estimators, run the following commands from a fresh copy. The programs regenerate the same 892,000 samples across 16 scenarios using the original random number streams and the replication counts in `archive/simulation_summary.csv`. The first two programs use faster searches than the original production run. For the three original estimators, the tabulated coefficient biases and root mean squared errors are checked against the rounded summaries in `archive/`.

```sh
Rscript replay_information.R 4
Rscript replay_adjusted.R 4
Rscript replay_combined.R 4
Rscript replay_added.R 4
Rscript restart_check.R 4
Rscript restart_added.R 4
Rscript run_all.R
```

The first four commands fit the two half log-determinant penalties, the adjusted score, the combined penalty and the combined penalty with λL added for λ = 1/n². With two workers each takes a few minutes. The next two try ten further starting values on every hundredth sample. The argument is the number of parallel workers; on Windows only one is used. Completed scenarios are kept in `information_runs/`, `combined_runs/` and `added_runs/` and reused, so delete these folders for a fresh run. The last command rebuilds the tables.

To repeat the more extensive search for the expected and observed information penalties and the adjusted score, use the separate workflow below. It includes the precision pilot and 40 further starting values on every hundredth production sample. Its output is separate from the files read by `run_all.R`.

```sh
Rscript obsinfo_simulation.R pilot
Rscript obsinfo_simulation.R production
Rscript obsinfo_simulation.R summary
```

Run the stages in this order; `Rscript obsinfo_simulation.R --help` lists the options. This is computationally intensive and best run in parallel. A second argument selects scenarios, for example `production 1:8`. Scenarios 1 to 8 use the probit link and 9 to 16 the complementary log-log link; within each link they run through n = 25, 50, 100 and 200 for setting S1 and then S2. The number of cores, the output directory and the random-number seed are set in `cfg` at the top of the script. Results are written to `sim_out/summary/`, where `simulation_summary.csv` has the main columns of `archive/simulation_summary.csv` without rounding.

## Labels in the output

| Label | Estimator |
| --- | --- |
| `E`, `O` | Penalties with half the log-determinant of expected and observed information |
| `C` | Combined penalty |
| `C2`, `C15` | Combined penalty with λL added, for λ = 1/n² and λ = 1/n^(3/2) |
| `F` | Adjusted score (`A` in `obsinfo_core.R` and `obsinfo_simulation.R`) |
| `Rn`, `Rs` | Empirical bias reduction with N = n and N = n^(1/2) |

Here n is the total number of trials.

## Citation

If you use this code, please cite the article above.
