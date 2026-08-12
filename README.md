# CONSTAB — code supplement

**Influence of continuous predictor modelling methods on prediction stability in clinical prediction model development: an empirical comparison using real clinical data**

Four things, and nothing else:

1. code that simulates a cohort resembling the study cohort without being it,
2. the seven modelling strategies the study compares,
3. the batch that draws development samples, bootstraps inside each one, and scores every fit,
4. the step that turns those results into the data frames the study's tables and figures are built from.

No patient data is here, and neither is anything derived from it. The study cohort was collected under an approval from the Faculty of Medicine, Chiang Mai University that does not permit redistribution; it is available from the corresponding author on reasonable request.

> **Status.** The study is under peer review. An earlier version, in which each sample size scenario was evaluated in a single development sample, is available as a preprint: [arXiv:2606.07052](https://arxiv.org/abs/2606.07052). This repository will be updated when the reviewed version is settled.

---

## Run it now

Nothing to download, nothing to configure.

```bash
Rscript R/simulate_cohort.R                              # writes data.RData
N_SIZES=2 N_REPS=2 N_BOOT=15 Rscript run_all_tasks.R     # 28 tasks, minutes
Rscript collect_results.R                                # the data frames
```

The full grid is `N_SIZES=5 N_REPS=100 N_BOOT=200`: 3,500 development models and 700,000 bootstrap models, a few hundred core-hours. Put a real cohort in place of the simulated one and the same three commands run it.

---

## What the study does

Seven ways of representing six continuous predictors are compared at five development sample sizes:

| | |
|---|---|
| **DIC** | dichotomisation at the median |
| **TER** | tertile categorisation |
| **LIN** | linear terms |
| **QUA** | linear and quadratic terms |
| **RCS** | restricted cubic splines |
| **MFP** | multivariable fractional polynomials |
| **XGB** | extreme gradient boosting |

At each sample size, 100 development samples are drawn independently from the cohort. All seven strategies are fitted to the **same** development sample, so the comparison between them is paired. Within each development sample the whole modelling process is then repeated on 200 bootstrap resamples drawn with replacement, refitting from scratch each time rather than merely re-scoring.

```
cohort
  └── 5 sample sizes            437 · 874 · 1,748 · 3,496 · 8,739
        └── 100 development samples drawn independently at each size
              └── 7 strategies, all fitted to the same sample
                    └── 200 bootstrap resamples, model refitted in each
```

For every individual in a development sample, **MAPE** is the mean over the 200 resamples of the absolute difference between the bootstrap model's predicted probability and the development model's. A development sample meets the stability criterion when at least 90 per cent of its individuals have MAPE of 5 percentage points or less. Discrimination and calibration are scored alongside, under four internal-validation estimators.

Every reported number is a summary over the 100 development samples, carrying its Monte Carlo standard error.

---

## Files

```
R/simulate_cohort.R        builds an example cohort from summary statistics
R/strategies.R             DIC, TER, LIN, QUA, MFP, XGB, the shared data
                           preparation, and the metrics: MAPE, AUC,
                           calibration slope, CITL
R/strategies_rcs.R         RCS, with the fallback for samples too coarse to
                           place knots
R/strategies_xgb.R         the boosting arm used for the reported results
R/strategies_xgb_tuned.R   a tuned boosting variant the batch also fits; its
                           results are not reported

config.R                   paths, the grid, the seeds, the package check
run_one_task.R             one (size, sample, strategy): draw, fit, bootstrap,
                           score. This is the file that produced the numbers
run_all_tasks.R            runs every task in sequence
collect_results.R          gathers the task files into data frames
```

---

## What you get

`collect_results.R` writes three files into `results/`.

**`task_results.csv`** — one row per fitted model, so up to `N_SIZES × N_REPS × 7` rows, and 3,500 for the full grid.

| column | meaning |
|---|---|
| `n`, `replicate`, `method` | which cell of the grid this row is |
| `prop_mape_le5` | proportion of individuals with MAPE ≤ 5 percentage points |
| `median_mape` | median MAPE across individuals in this sample |
| `auc_apparent` | AUC in the sample the model was fitted on |
| `corrected_auc_mean` | AUC after bootstrap optimism correction |
| `auc_632plus`, `auc_oob` | the .632+ and out-of-bag estimators |
| `corrected_slope_mean`, `slope_oob` | calibration slope, two estimators |
| `R_overfit` | Efron's relative overfitting rate |
| `n_failed`, `secs_per_fit` | fits that did not converge, and timing |

**`summary_by_cell.csv`** — one row per (sample size, strategy), so 35 rows for the full grid. Each measure carries its mean across development samples, its 2.5th and 97.5th percentiles, and its Monte Carlo standard error, plus the count of samples meeting the stability criterion. This is the file the tables and figures are drawn from.

**`measure_dictionary.csv`** — what each measure is, in words.

---

## Supplying a cohort

`data.RData` goes in the repository root and holds a data frame called `data` with the outcome **first**:

| column | type | description |
|---|---|---|
| `admit` | 0/1 | hospital admission at triage. Must be the first column, and must carry this name. |
| `age` | numeric | years |
| `map` | numeric | mean arterial pressure, mmHg |
| `pr` | numeric | pulse rate, beats per minute |
| `rr` | numeric | respiratory rate, breaths per minute |
| `spo2` | numeric | peripheral oxygen saturation, per cent |
| `temp` | numeric | body temperature, degrees Celsius |

`run_one_task.R` asserts the shape before it does anything:

```r
stopifnot(nrow(data) == 19418, names(data)[1] == "admit")
```

The row count is written into that file rather than read from the data, so a cohort of another size needs that line changed. It is left as it is because it is the line that produced the reported results.

### The simulated cohort

`R/simulate_cohort.R` needs no input at all. It builds a cohort from summary statistics that describe the study cohort: its size, the outcome prevalence, and the mean, standard deviation and range of each predictor. Those are the ordinary contents of a baseline characteristics table.

```
rows               19418
outcome prevalence 0.406   (study cohort 0.403)
oracle AUC         0.710   (the sample size calculation assumed 0.70)
```

The correlation structure and the outcome model are invented, and are written out in the open inside the script. It records each predictor at the resolution the real one is recorded at, because several strategies place cut-points or knots at quantiles, and a cohort that was too smooth would not exercise those paths.

It tells you whether the code works. It does not reproduce the study, and is not meant to.

---

## Reproducibility

Seeds are fixed in `config.R` and are derived from the tuple (size, repetition, strategy, bootstrap index) rather than from position in the run. A shortened run therefore returns exactly the same numbers for the tasks it does cover, and tasks can be run in any order, on any number of machines.

`run_all_tasks.R` runs them in sequence, each in its own R process. On a cluster, call `run_one_task.R` directly with `TASK` set to the array index; the environment variables it reads are listed at the top of `run_all_tasks.R`.

---

## Requirements

R 4.4 or later. The code never installs anything:

```r
install.packages(c("MASS", "splines", "mfp", "xgboost", "caret",
                   "CalibrationCurves", "dplyr"))
```

`config.R` checks the list before anything runs and names whatever is missing.

---

## Licence

The code is released under the MIT licence; see [LICENSE](LICENSE).

That licence covers the code only. It does not cover the individual patient data behind the study, which are not distributed here and are not the authors' to license: they were collected under an ethics approval held by the Faculty of Medicine, Chiang Mai University, which does not permit redistribution. Any cohort written by `R/simulate_cohort.R` contains no patient records and is released under the same terms as the code.

## Citation

If you use this code, please cite the preprint; a machine-readable record is in [CITATION.cff](CITATION.cff).

Questions about the code, and requests for the study cohort, should be addressed to the corresponding author.
