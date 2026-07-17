# MCCP for cross-ancestry polygenic risk prediction

Code accompanying the manuscript *"Improving the Reliability of Polygenic Risk
Score-Based Prediction for Cardiovascular and Renal Complications Across
Ancestries in Type 2 Diabetes Using Mondrian Cross-Conformal Prediction."*

The pipeline applies **Mondrian Cross-Conformal Prediction (MCCP)** to a
multi-PRS risk model and compares it against a **Logistic Regression–based
Stratification by Predicted probabilities (LR-SP)** baseline. MCCP and LR-SP are
two selection rules applied to the same underlying model; both are evaluated on
matched-coverage subsets so that any difference reflects the selection rule
rather than the model.

> **Note.** This repository ships with **synthetic example data only**
> (`data_example/`). It reproduces the analysis workflow, not the results of the
> paper. The exact SNP composition and weights of the 10 component PRS are part
> of a patented framework and are not distributed here; the construction
> methodology is described in the manuscript and its references.

## Requirements

- R (>= 4.3)
- R packages: `glmnet`, `caret`, `pROC`, `rms`, `foreach`, `data.table`,
  `readr`, `dplyr`, `tidyr`, `ggplot2`, `patchwork`, `scales`, `stringr`,
  `tibble`

Install everything with:

```r
install.packages(c(
  "glmnet", "caret", "pROC", "rms", "foreach", "data.table",
  "readr", "dplyr", "tidyr", "ggplot2", "patchwork", "scales",
  "stringr", "tibble"
))
```

## Input format

Training and test files are **tab-delimited** and must contain:

| Column | Description |
|--------|-------------|
| `id` | individual identifier (test file) |
| `PRS1` … `PRS10` | the 10 weighted polygenic risk scores |
| `sex` | coded 0 / 1 |
| `age_diag` | age at type 2 diabetes diagnosis |
| `diab_year` | diabetes duration (years) |
| `PC1` … `PC4` | genetic ancestry principal components |
| *outcome* | binary outcome column (0 = control, 1 = case), e.g. `stroke` |

Example files are in `data_example/` (`train_example.txt`, `test_example.txt`).

## Pipeline

Run the scripts in order. Script `01` produces a per-individual output file
(conformal p-values, LR-SP probability, and the predictors); scripts `02`–`06`
read that file. Replace paths and the outcome name as needed.

**1. MCCP and LR-SP** — per-individual conformal p-values and LR-SP probabilities

```bash
Rscript 01_mccp_lr_sp.R <workdir> train_example.txt test_example.txt stroke output_example.txt
```

**2. Performance** — AUROC, PPV, NPV, recall at matched coverage (a logistic
model is refitted symmetrically within each selected subset)

```bash
Rscript 02_performance.R <workdir> output_example.txt \
  "PRS1,PRS2,PRS3,PRS4,PRS5,PRS6,PRS7,PRS8,PRS9,PRS10" \
  "sex,age_diag,diab_year,PC1,PC2,PC3,PC4" stroke
```

Writes `output_example_AUCs.csv`, `_PPVs.csv`, `_NPVs.csv`, `_Recalls.csv`.

**3. Performance figure** — 2×2 panel (AUROC, PPV, NPV, recall)

```bash
Rscript 03_performance_plots.R output_example fig_performance.tif "Stroke - example"
```

**4. Calibration** — expected vs observed error (MCCP miscoverage; LR-SP uses the
out-of-sample probability)

```bash
Rscript 04_calibration.R output_example.txt calib_example "Stroke - example"
```

**5. Brier / miscoverage** — MCCP miscoverage and LR-SP Brier score at a fixed
error level (default alpha = 0.05), with bootstrap CIs. The two metrics quantify
different properties and are reported separately, not as a direct comparison.

```bash
Rscript 05_brier_miscoverage.R output_example.txt brier_example 0.05 500 "Stroke - example"
```

**6. NRI** — Net Reclassification Improvement between MCCP and LR-SP, computed
symmetrically (subset refit + Youden-optimal threshold), with bootstrap CIs

```bash
Rscript 06_nri.R output_example.txt \
  "PRS1,PRS2,PRS3,PRS4,PRS5,PRS6,PRS7,PRS8,PRS9,PRS10" \
  "sex,age_diag,diab_year,PC1,PC2,PC3,PC4" nri_example 500 "Stroke - example"
```

**7. Downsampling** — stratified downsampling of a source cohort to a reference
cohort size (preserving outcome × sex strata), with covariate-balance tests and
a density figure

```bash
Rscript 07_downsampling.R train_example.txt test_example.txt stroke downsample_example
```

## Method summary

- **MCCP** issues a confident (singleton) prediction only when the conformal
  p-values support it, and otherwise withholds a prediction. For a fixed error
  level alpha, its guarantee on the retained subset is verified empirically
  (miscoverage).
- **LR-SP** selects the symmetric tails of the predicted-probability
  distribution, with thresholds recomputed at each alpha so that its coverage
  matches that of MCCP.
- **Symmetric evaluation.** For discrimination and reclassification, a logistic
  model is refitted within each selected subset and applied identically to both
  arms, so the comparison isolates the selection rule from the model.

## License

Released for academic and non-commercial use in support of the associated
publication.
