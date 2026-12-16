# Spatial clustering of SARS-CoV-2 prevalence in England using Dirichlet processes

This repository contains the R code accompanying the paper:

> **Evolution of the spatial scales of transmission of SARS-CoV-2 in England**  
> Sumali Bajaj, Ioana Bouros, Katherine M. Shepherd, Anne Cori, Moritz U.G. Kraemer, Richard Creswell\*, Ben Lambert\*  *(in preparation)*
> \*Equal contribution

## Overview

We apply a Bayesian nonparametric framework — specifically Dirichlet Process Mixture Models (DPMMs) — to cluster lower-tier local authorities (LTLAs) in England by their weekly SARS-CoV-2 prevalence trends, without pre-specifying the number of clusters. Clustering is performed independently for each month from October 2020 to February 2022. We then use linear regression to quantify how mobility, spatial proximity, and demographic factors predict which pairs of LTLAs co-cluster. As a sensitivity analysis, we compare this with more flexible models (a GAM and a random forest), which are evaluated out of sample.

## Repository structure

```
spatialprevalence_dp_share/
├── data/
│   ├── raw/                   # Input data (prevalence, covariates, shapefiles)
│   └── processed/             # MCMC outputs and derived datasets
├── outputs/                   # Figures (maps, trends, PPC, epidemiological analysis)
└── src/R/
    ├── functions/             # Core functions (DP Gibbs sampler, plotting, etc.)
    ├── run_clustertrends.R    # Main script: run clustering for all months
    ├── create_clustertrends.R # Creates cluster assignments via MCMC
    ├── run_coclustering_chain.R       # One MCMC chain for one month (run on GitHub Actions)
    ├── combine_coclustering_chains.R  # Combines chains into co-clustering probabilities
    ├── create_select_processed_data.R  # Processes raw covariate data
    ├── do_epianalysis.R       # Linear regression analysis of co-clustering drivers
    ├── run_and_plot_epianalysis.R
    ├── plot_all_data.R        # National prevalence + mobility + covariate plots
    ├── plot_cluster_characteristics.R
    ├── plot_maps_trends.R     # Monthly cluster maps and trend plots
    ├── plot_prev_ppc.R        # Posterior predictive checks
    ├── run_plot_R2.R
    ├── sensitivity_alpha.R    # Sensitivity to concentration parameter α
    ├── sensitivity_sigma.R    # Sensitivity to likelihood covariance σ
    ├── sensitivity_all_chains.R
    ├── sensitivity_ml.R       # GAM and random forest sensitivity analysis of co-clustering drivers
    └── plot_sensitivity_ml.R  # Figures for the ML sensitivity analysis
```

## Data

**Prevalence estimates** (`data/raw/ltla_in_region_debiased_prev.csv`): Weekly LTLA-specific SARS-CoV-2 prevalence for England.

**Mobility** (`data/processed/covariates/ltla_monthly_mobility_processed_between.csv` and `data/processed/covariates/ltla_monthly_mobility_processed_within.csv`): (synthetic) Aggregated monthly mobility within and between LTLAs. The mobility dataset included in this repository is synthetic and provided for reproducibility purposes. Real mobility data are not publicly available due to licensing restrictions.

**Covariates**: Index of Multiple Deprivation (IMD 2019), population density, age structure (proportion over 64), and LTLA boundary shapefiles — all from ONS and included in `data/raw/`.

## Running the analysis

All scripts should be run from the project root (open `spatialprevalence_dp_share.Rproj` in RStudio).

### 1. Process covariates
```r
source("src/R/create_select_processed_data.R")
```

### 2. Run clustering (all months)
```r
source("src/R/run_clustertrends.R")
```
This runs the Gibbs sampler with 4 chains × 2000 iterations per month, saves MCMC outputs to `data/processed/`, and saves cluster map and trend plots to `outputs/`.

#### Co-clustering probabilities for the regression analyses (GitHub Actions)

The co-clustering probabilities used in the regression and machine learning analyses (steps 4 and 6) are generated with 4 chains × 10,000 iterations per month, as described in the paper. These runs take a few hours per chain, so they run in parallel on GitHub Actions, using only the public prevalence data:

- `.github/workflows/coclustering.yml` runs one job per month and chain for the seven months analysed (October 2020 – January 2021 and December 2021 – February 2022). Each job calls `src/R/run_coclustering_chain.R`. The workflow runs whenever that file, the sampler or the workflow changes, and it can also be started by hand from the Actions tab.
- A final job combines the chains with `src/R/combine_coclustering_chains.R`. It pools the second half of each chain and writes `prob_clustertrend_assignment_<m-yyyy>.rds` and `all_chains_all_clustertrend_assignment_<m-yyyy>.rds` for each month.

To use the results, download the `coclustering-probabilities` artifact from the workflow run into `data/processed/`:

```bash
gh run download <run-id> -n coclustering-probabilities -D data/processed
```

Each chain's seed depends only on its month and chain number, so any chain can be rerun on its own, e.g. `Rscript src/R/run_coclustering_chain.R 2020-12 1 10000 chains`. Chain 1 starts with every LTLA in its own cluster, and chains 2–4 start from a random number of clusters, as in `create_clustertrends.R`.

### 3. Posterior predictive checks
```r
source("src/R/plot_prev_ppc.R")
```

### 4. Epidemiological analysis (co-clustering regression)
```r
source("src/R/run_and_plot_epianalysis.R")
```

### 5. Sensitivity analyses
```r
src/R/sensitivity_alpha.R"   # varying α ∈ {1, 2, 5}
src/R/sensitivity_sigma.R   # varying σ ∈ {1e-4, 1e-5, 1e-6}
src/R/sensitivity_all_chains.R   # number of clusters across MCMC chains for all months
```

### 6. Random forest analysis of co-clustering drivers (Figs. 4 and 5)

This step produces Figs. 4 and 5 of the paper and the related appendix figures. For each month with at least four clusters (October 2020 – February 2022), it models the probability that two LTLAs are in the same cluster with three models, all using the same covariates and LTLA pairs:

- **Linear regression**: as in step 4
- **GAM**: `mgcv::bam` with a quasibinomial logit link, which handles exact 0s and 1s, with smooth terms for each covariate and a distance × between-LTLA mobility interaction. This is used only in the comparison of predictive performance.
- **Random forest**: `ranger`, with `min.node.size` (10, 100, 500 or 2000) and `mtry` (2 or 4) tuned for each month by node-blocked cross-validation, on a fold assignment not used for evaluation

```r
source("src/R/sensitivity_ml.R")       # fits the models, writes CSVs, then makes the figures
source("src/R/plot_sensitivity_ml.R")  # regenerates the figures from the saved CSVs only
```

**Cross-validation.** Each LTLA appears in ~308 pairs, so splitting pairs at random leaks LTLA identity into the test set and inflates R². The results therefore use *node-blocked* cross-validation: LTLAs are split into 5 folds, the test set holds pairs with both LTLAs in the held-out fold, and training uses pairs with neither. This is repeated over 10 fold assignments, and each month has its own seed. Random-pair CV is also reported, only to show how much leakage inflates R².

We also tried holding out contiguous spatial blocks of LTLAs, but decided not to use it. Held-out regions differ in their average co-clustering, which depends on which LTLAs share the dominant cluster that month, and no pairwise covariate can predict that. The spatial-block error therefore mostly measured these regional level shifts rather than whether the covariate effects generalise.

**Importance and effects.** Covariate importance is *drop-column* importance: the decrease in out-of-sample R² when a covariate is removed and the model refitted on the same folds (random forest and linear regression). The direction and shape of each covariate's association are shown with accumulated local effects (ALE) for the random forest and the linear regression.

**Inputs.** The script reads the following:
- `prob_clustertrend_assignment_<month>.rds` from the co-clustering workflow (see step 2), in `data/processed/` by default; set `PROB_DIR` to read them from elsewhere
- `data/processed/distance_between_ltlas.rds` and `data/processed/is_neighbours_ltlas.rds`, created by `create_distance_between_ltlas()` in `src/R/functions/function_create_distance_between_ltlas_and_neighbours.R`
- the covariates used in step 4, and processed mobility data from `MOBILITY_DIR` (default `data/processed/covariates`, the synthetic data)

**Outputs** (in `OUT_DIR`, default `outputs/ml/`):

| File | Contents |
|------|----------|
| `fig4_rf_importance.{png,pdf}` | Fig. 4: random forest drop-column importance by month |
| `fig5_effects_<month>.{png,pdf}` | Fig. 5: random forest and linear ALE in one month (`FIG5_MONTH`, default `12-2021`) |
| `figS_r2_models.{png,pdf}` | Appendix: out-of-sample R² of the three models |
| `figS_ale_<covariate>.{png,pdf}` | Appendix: random forest and linear ALE for one covariate in every month |
| `ml_model_fit.csv`, `ml_model_fit_summary.csv` | In-sample and cross-validated R² for each month, model and CV scheme |
| `ml_dropcolumn_importance.csv`, `ml_dropcolumn_importance_summary.csv` | Drop-column importance for the random forest and linear regression |
| `ml_ale.csv`, `ml_effect_direction.csv` | ALE curves, and whether the random forest's effect has the same sign as the linear coefficient |
| `ml_rf_tuning.csv` | Random forest tuning grid and its cross-validated R² |

With the synthetic mobility data in this repository, every figure carries a red "PRELIMINARY - DO NOT USE" banner, because mobility effects are meaningless and the other results may change.

**Running with the real mobility data.** The real O2 data are licensed and gitignored. Process them into a separate, gitignored folder, then run with `MOBILITY_SYNTHETIC=FALSE`, which removes the banner:

```bash
Rscript -e 'library(tidyverse); library(lubridate); library(readxl);
  source("src/R/functions/function_create_monthly_mobility.R");
  create_monthly_mobility("data/raw/covariates/mobility_lad_weekly.csv", out_dir = "data/processed/covariates_real")'
MOBILITY_DIR=data/processed/covariates_real OUT_DIR=outputs/ml_real MOBILITY_SYNTHETIC=FALSE \
  Rscript src/R/sensitivity_ml.R
```

`create_monthly_mobility()` adds LTLA pairs with no recorded trips as zero trips. The Isles of Scilly (E06000053) has no mobility data and is excluded wherever mobility is used. The full run takes about an hour on a laptop.

## Key model settings

| Parameter | Value | Description |
|-----------|-------|-------------|
| `alpha` | 2 | DP concentration parameter (prior expectation ≈ 10 clusters) |
| `sigma_mult_factor` | 1/100000 (i.e. σ = 1×10⁻⁵) | Diagonal of likelihood covariance matrix |
| `maxIters` | 2000 | MCMC iterations per chain |
| Chains | 4 | Independent chains with diverse initialisations |
| Burn-in | 50% | First half of iterations discarded |

## Dependencies

R packages: `tidyverse`, `lubridate`, `sf`, `ggplot2`, `reshape2`, `MASS`. Install with:

```r
install.packages(c("tidyverse", "lubridate", "sf", "ggplot2", "reshape2", "MASS"))
```

The machine learning sensitivity analysis (step 6) also needs `mgcv`, `ranger` and `readxl`:

```r
install.packages(c("mgcv", "ranger", "readxl"))
```

## Citation

If you use this code, please cite:

> Bajaj S, Bouros I, Shepherd KM, Cori A, Kraemer MUG, Creswell R\*, Lambert B\*. Evolution of the spatial scales of transmission of SARS-CoV-2 in England. *(in preparation)*

The Gibbs sampling implementation is adapted from [Li (2019)](https://www.sciencedirect.com/science/article/abs/pii/S0022249618301068).

## License

See [LICENSE](LICENSE).
