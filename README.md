# Code for "A New Class of Mark-Specific Proportional Hazards Models for Recurrent Events: Application to Opioid Refills Among Post-Surgical Patients"

Eileen Yang, Donglin Zeng, Mark Bicket and Yi Li. *Annals of Applied Statistics* (AOAS2309).

This repository contains the R code that produces the tables and figures in the manuscript and Supplementary Materials. All code is written in R (developed under R 4.3); the full simulation study was run on a computing cluster.

## Contents

```
Functions/
  msr_estimation.R    Proposed estimator: data processing, kernel/subject weights, Newton-Raphson,
                      sandwich variance, uniform-optimal bandwidth selection, non-mark-specific model
  msr_datagen.R       Simulation data generation (Section 4)
  msr_simulation.R    Simulation drivers, MWCR comparison (Section 4.4), summaries and plot helpers
Simulations/
  sim_setup.R         All simulation settings in one place (seeds, parameters, bandwidths)
  01_generate_data.R  Generate the datasets of one setting for one cluster task
  02_fit_models.R     Fit one method to the datasets of one cluster task
  03_tables_1_2_sfigs_1_2.R, 04_figure_2.R, 05_sfigs_3_5.R, 06_mwcr_section_4_4.R
                      Summaries: produce the tables and figures listed below
  run_all_slurm.sh    Submits the whole simulation study on a SLURM cluster
RealDataAnalysis/
  realdata_setup.R    Data-application settings (dosages, marks, bandwidths, labels, paths)
  00_make_synthetic_data.R, data/opioid_synthetic.rds
                      Synthetic data set in the format of the (non-shareable) study data
  01_prepare_data.R ... 04_stable3_figures_3_4.R
                      Analysis of the MSQC/MAPS opioid refill data (Section 5)
  covariate_map.csv   Coding of the dummy covariates (levels and reference levels of Supplementary Table 1)
```

## Using the method on your own data

```r
source("Functions/msr_estimation.R")
# data: one row per gap time with columns id, episode, Xij (gap time), Deltaij (1 = observed),
# Vij (mark rescaled to [0, 1]), NumObsi (number of observed events of the subject),
# Si = max(NumObsi, 1), and covariates
fit <- fit_ms_recurrent(data, covars = c("Z1", "Z2"), marks = c(0.3, 0.5), h = c(0.05, 0.08))
fit$results    # beta(v), sandwich SE, 95% CI and hazard ratios at each mark
```

`h` may be chosen manually (enough observed events within the bandwidth; see `n_events_in_window()`) or with the
uniform optimal bandwidth `select_uniform_bandwidth()` (Section 3.4; currently implemented for one covariate).
The non-mark-specific comparison model is `fit_nonms_recurrent()`.

## Reproducing the simulation study (Section 4, Supplementary Figures 1-5)

Each cluster task `t` sets `set.seed(12345 + t)`. Datasets are generated once (`01_generate_data.R`) and shared by
all methods (`02_fit_models.R`). Run from `Simulations/`:

```bash
Rscript 01_generate_data.R <batch> <task>      # batches are listed in sim_setup.R
Rscript 02_fit_models.R <analysis> <task>      # analyses are listed in sim_setup.R
bash run_all_slurm.sh                          # or: submit everything on a SLURM cluster
Rscript 03_tables_1_2_sfigs_1_2.R              # then build the tables and figures in results/
Rscript 04_figure_2.R
Rscript 05_sfigs_3_5.R
Rscript 06_mwcr_section_4_4.R
```

| Output | Settings (`analyses` in `sim_setup.R`) | Tasks x replications | Summary script |
|---|---|---|---|
| Table 1, Table 2 | `linear_b2_0.5`, `linear_b2_-1.5`, `quad_b2_0.5`, `quad_b2_-1.5` (`__ms`, `__nonms`) | 100 x 10 (linear), 200 x 5 (quadratic) | `03_tables_1_2_sfigs_1_2.R` |
| Supplementary Figure 1 | linear settings, marks 0.1-0.9 | as above | `03_tables_1_2_sfigs_1_2.R` |
| Supplementary Figure 2 | quadratic settings, marks 0.1-0.9 | as above | `03_tables_1_2_sfigs_1_2.R` |
| Figure 2 | `multicov30__ms`, `multicov30__nonms` (n = 10,000, 30 covariates) | 100 x 1 | `04_figure_2.R` |
| Supplementary Figure 3 | `cens_tau_{10000,3,1.5,0.75}` | 100 x 10 | `05_sfigs_3_5.R` |
| Supplementary Figure 4 | `gapdep_vg_{0,0.25,0.5,0.75,1}` | 100 x 10 | `05_sfigs_3_5.R` |
| Supplementary Figure 5 | `markdep_vm_{0,0.25,0.5,0.75,1}` | 100 x 10 | `05_sfigs_3_5.R` |
| Section 4.4 (MWCR) | `linear_b2_0.5__mwcr` (1000 resamples, v = 0.5, h = 0.1) | 100 x 10 | `06_mwcr_section_4_4.R` |

Figure 1 is a schematic and involves no computation.

## Data application (Section 5, Figures 3-4, Supplementary Tables 1-3, Supplementary Figures 6-7)

**Synthetic data** 

The MSQC/MAPS data contain protected health information and cannot be shared. We provide the code used for the real data analysis, along with a synthetic dataset (`RealDataAnalysis/data/opioid_synthetic.rds`, created by from `RealDataAnalysis/00_make_synthetic_data.R`). Since this dataset is synthetic, it will not reproduce the paper's reported results, but we provide it for illustrative purposes. 
In this synthetic dataset, covariates are drawn independently from the published marginal distributions in Supplementary Table 1, and refill gap times and dosages are simulated from a mark-specific proportional hazards model calibrated to the summary statistics in Section 2. 

The complete pipeline (with synthetic data) is:

```bash
cd RealDataAnalysis
Rscript 01_prepare_data.R
Rscript 02_fit_models.R
Rscript 03_descriptives.R
Rscript 04_stable3_figures_3_4.R
```
Note that 02_fit_models.R takes about 1–3 hours on one CPU.
Also, note again that numbers this pipeline produces are illustrative and do not reproduce the paper's results. Outputs are written to `output_synthetic/` and
`results_synthetic/`.

| Output | Script | File in `results_synthetic/` |
|---|---|---|
| Summary statistics in Section 2 | `03_descriptives.R` | `section2_summary_statistics.csv` |
| Supplementary Table 1 | `03_descriptives.R` | `stable1_descriptives.csv` |
| Supplementary Table 2 | `03_descriptives.R` | `stable2_bandwidths.csv` |
| Supplementary Figures 6, 7 | `03_descriptives.R` | `sfig6_dosage_histogram.png`, `sfig7_mark_histogram.png` |
| Supplementary Table 3 | `04_stable3_figures_3_4.R` | `stable3_hazard_ratios.csv` |
| Figures 3, 4 | `04_stable3_figures_3_4.R` | `figure3_patient_characteristics.jpg`, `figure4_clinical_characteristics.jpg` |

Marks used for this analysis are sqrt(dose / 21,600) for the dosages 50, 100, 150, 300 and 450 OMEs, with bandwidths 0.01, 0.01, 0.01,
0.03 and 0.05 (manual, mark-specific bandwidths; Section 5.1). 

## Software

R packages used: `survival`, `rootSolve`, `dplyr`, `ggplot2`, `ggpubr`, `gtsummary`