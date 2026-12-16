# Sensitivity analysis: flexible models for the factors associated with the
# probability of co-clustering (S_ij).
# Compares the linear model used in the paper (Fig. 4, Fig. A.11) with
#   - a GAM (quasibinomial, logit link: handles exact 0s and 1s in S_ij)
#   - a random forest (ranger)
# using the same covariates, months and LTLA pairs.
#
# Model fit is compared out of sample with cross-validation over LTLAs:
#   - node-blocked: LTLAs are split into folds at random; a test set holds the
#     pairs with BOTH LTLAs in the held-out fold, and training uses pairs with
#     NEITHER LTLA in it
#   - random pairs: a random split over pairs, which leaks LTLA identity (each
#     LTLA appears in ~308 pairs); reported only to show how much that inflates R squared
# Each scheme is repeated with different fold assignments. The random forest's
# hyperparameters are chosen by node-blocked CV on a separate fold assignment.
library(tidyverse)
library(lubridate)
library(readxl)
library(mgcv)
library(ranger)
source("src/R/functions/function_create_pop_ltla_agegroups.R")
source("src/R/functions/function_create_pop_density_ltla.R")
source("src/R/functions/function_create_imd_ltla.R")

# Directory holding prob_clustertrend_assignment_<mmyy>.rds (from create_clustertrends.R)
prob_dir <- Sys.getenv("PROB_DIR", "data/processed")
# Directory holding ltla_monthly_mobility_processed_{within,between}.rds; the default
# is the synthetic data shipped with the repository
mobility_dir <- Sys.getenv("MOBILITY_DIR", "data/processed/covariates")
out_dir <- Sys.getenv("OUT_DIR", "outputs/ml")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Months used in the paper's regression analysis (at least four clusters)
months <- c("10-2020", "11-2020", "12-2020", "1-2021", "12-2021", "1-2022", "2-2022")
n_folds <- 5
n_repeats <- 3
rf_grid <- expand_grid(min.node.size = c(10, 100, 500, 2000), mtry = c(2, 4))
n_threads <- max(1, parallel::detectCores() - 1)
set.seed(2024)

covariates <- c("mob_per_pop_within_diff", "mob_per_pop_between", "imd_per10_diff",
                "pop_density_per1000_diff", "prop_diff", "distance_km_per100", "is_neighbour")
# Distance, shared boundary and between-LTLA mobility are strongly correlated
# (Tables A.1-A.7), so they are also permuted together
importance_groups <- c(as.list(setNames(covariates, covariates)),
                       list(spatial_and_mobility_between = c("distance_km_per100", "is_neighbour",
                                                             "mob_per_pop_between")))

# ------------------------------------------------------------------------------
# DATA: one row per LTLA pair, built as in run_plot_R2.R
# ------------------------------------------------------------------------------
pop_agegroups <- create_pop_ltla_agegroups("data/raw/covariates/ukpopestimatesmid2020on2021geography.xls") %>%
  mutate(age_group_new = ifelse(age_group %in% c("65-74", "75+"), "65+", "0-64")) %>%
  group_by(location_fine, age_group_new) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop") %>%
  group_by(location_fine) %>%
  mutate(prop = pop/sum(pop)) %>%
  ungroup() %>%
  filter(age_group_new == "65+") %>%
  select(location_fine, prop)
pop_density <- create_pop_density_ltla("data/raw/covariates/ukpopestimatesmid2020on2021geography.xls")
imd <- create_imd_ltla("data/raw/covariates/File_10_-_IoD2019_Local_Authority_District_Summaries__lower-tier__.xlsx")
dist <- readRDS("data/processed/distance_between_ltlas.rds")
is_neighbour <- readRDS("data/processed/is_neighbours_ltlas.rds")
mob_within_all <- readRDS(file.path(mobility_dir, "ltla_monthly_mobility_processed_within.rds"))
mob_between_all <- readRDS(file.path(mobility_dir, "ltla_monthly_mobility_processed_between.rds"))

build_pair_data <- function(mmyy_input){
  prob <- readRDS(file.path(prob_dir, paste0("prob_clustertrend_assignment_", mmyy_input, ".rds"))) %>%
    mutate(pair_lad = paste(pmin(location_fine1, location_fine2), pmax(location_fine1, location_fine2), sep = "_"))
  mob_within <- mob_within_all %>%
    filter(mmyy == mmyy_input) %>%
    mutate(location_fine = sub("\\_.*", "", pair_lad)) %>%
    select(location_fine, mob_per_pop)
  mob_between <- mob_between_all %>%
    filter(mmyy == mmyy_input) %>%
    select(pair_lad, mob_per_pop)
  ltla <- imd %>%
    full_join(pop_density, by = "location_fine") %>%
    full_join(pop_agegroups, by = "location_fine") %>%
    full_join(mob_within, by = "location_fine")

  dat <- prob %>%
    left_join(ltla %>% rename_with(~ paste0(.x, "1"), -location_fine), by = c("location_fine1" = "location_fine")) %>%
    left_join(ltla %>% rename_with(~ paste0(.x, "2"), -location_fine), by = c("location_fine2" = "location_fine")) %>%
    left_join(mob_between %>% rename(mob_per_pop_between = mob_per_pop), by = "pair_lad") %>%
    left_join(dist, by = c("location_fine1", "location_fine2")) %>%
    left_join(is_neighbour, by = c("location_fine1", "location_fine2")) %>%
    transmute(location_fine1, location_fine2, prob,
              mob_per_pop_within_diff = abs(mob_per_pop1 - mob_per_pop2),
              mob_per_pop_between,
              imd_per10_diff = abs(imd1/10 - imd2/10),
              pop_density_per1000_diff = abs(pop_density1/1000 - pop_density2/1000),
              prop_diff = log(abs(prop1 - prop2)),
              distance_km_per100 = distance_m/1000/100,
              is_neighbour)
  stopifnot(nrow(dat) == nrow(prob))

  complete <- complete.cases(dat) & is.finite(dat$prop_diff)
  message(mmyy_input, ": ", sum(!complete), " of ", nrow(dat), " pairs dropped for missing covariates")
  dat[complete, ]
}

# ------------------------------------------------------------------------------
# MODELS: each takes training data and returns a function predicting S_ij
# ------------------------------------------------------------------------------
fit_lm <- function(dat){
  m <- lm(reformulate(covariates, "prob"), data = dat)
  function(newdata) as.numeric(predict(m, newdata))
}

gam_formula <- prob ~ s(mob_per_pop_within_diff) + s(mob_per_pop_between) + s(imd_per10_diff) +
  s(pop_density_per1000_diff) + s(prop_diff) + s(distance_km_per100) + is_neighbour +
  ti(distance_km_per100, mob_per_pop_between)
fit_gam <- function(dat){
  m <- bam(gam_formula, family = quasibinomial(), data = dat,
           method = "fREML", discrete = TRUE, nthreads = n_threads)
  function(newdata) as.numeric(predict(m, newdata, type = "response"))
}

make_fit_rf <- function(min.node.size, mtry, num.trees = 500){
  function(dat){
    m <- ranger(reformulate(covariates, "prob"), data = dat, num.trees = num.trees,
                min.node.size = min.node.size, mtry = mtry, num.threads = n_threads, seed = 1)
    function(newdata) predict(m, newdata, num.threads = n_threads)$predictions
  }
}

r_squared <- function(y, y_hat) 1 - sum((y - y_hat)^2)/sum((y - mean(y))^2)

# ------------------------------------------------------------------------------
# CROSS-VALIDATION AND PERMUTATION IMPORTANCE
# ------------------------------------------------------------------------------
make_splits <- function(dat, scheme){
  if(scheme == "node"){
    # Pairs with both LTLAs in fold k are tested; pairs with neither are used for training
    ltlas <- unique(c(dat$location_fine1, dat$location_fine2))
    fold_of <- setNames(sample(rep_len(1:n_folds, length(ltlas))), ltlas)
    f1 <- fold_of[dat$location_fine1]
    f2 <- fold_of[dat$location_fine2]
    lapply(1:n_folds, function(k) list(train = which(f1 != k & f2 != k),
                                       test = which(f1 == k & f2 == k)))
  } else {
    fold <- sample(rep_len(1:n_folds, nrow(dat)))
    lapply(1:n_folds, function(k) list(train = which(fold != k), test = which(fold == k)))
  }
}

# Out-of-fold R squared, plus the drop in out-of-fold R squared when a covariate
# (or group of covariates) is permuted in the test pairs
cross_validate <- function(dat, splits, fit, do_importance = FALSE){
  y <- c()
  y_hat <- c()
  y_perm <- setNames(vector("list", length(importance_groups)), names(importance_groups))
  for(s in splits){
    predict_fn <- fit(dat[s$train, ])
    test <- dat[s$test, ]
    y <- c(y, test$prob)
    y_hat <- c(y_hat, predict_fn(test))
    if(do_importance){
      for(g in names(importance_groups)){
        permuted <- test
        idx <- sample(nrow(test))
        permuted[importance_groups[[g]]] <- test[idx, importance_groups[[g]]]
        y_perm[[g]] <- c(y_perm[[g]], predict_fn(permuted))
      }
    }
  }
  r2 <- r_squared(y, y_hat)
  importance <- if(do_importance){
    tibble(covariate = names(importance_groups),
           r2_drop = r2 - sapply(y_perm, r_squared, y = y))
  } else NULL
  list(r2 = r2, importance = importance)
}

# ------------------------------------------------------------------------------
# ACCUMULATED LOCAL EFFECTS (response scale); robust to correlated covariates
# ------------------------------------------------------------------------------
ale <- function(predict_fn, dat, x, n_bins = 20){
  if(is.logical(dat[[x]])){
    lo <- dat
    hi <- dat
    lo[[x]] <- FALSE
    hi[[x]] <- TRUE
    return(tibble(value = c(0, 1), effect = c(0, mean(predict_fn(hi) - predict_fn(lo)))))
  }
  edges <- unique(quantile(dat[[x]], seq(0, 1, length.out = n_bins + 1)))
  bin <- cut(dat[[x]], edges, include.lowest = TRUE, labels = FALSE)
  lo <- dat
  hi <- dat
  lo[[x]] <- edges[bin]
  hi[[x]] <- edges[bin + 1]
  local_effect <- tapply(predict_fn(hi) - predict_fn(lo), bin, mean)
  accumulated <- c(0, cumsum(local_effect))
  # centre so that the average effect over the data is zero
  bin_counts <- tabulate(bin, nbins = length(edges) - 1)
  centre <- sum(bin_counts * (head(accumulated, -1) + tail(accumulated, -1))/2)/nrow(dat)
  tibble(value = edges, effect = accumulated - centre)
}

# ------------------------------------------------------------------------------
# RUN
# ------------------------------------------------------------------------------
cv_schemes <- c("node", "random")

fit_results <- list()
tuning_results <- list()
importance_results <- list()
ale_results <- list()
lm_coefficients <- list()
for(mmyy_input in months){
  message("Month: ", mmyy_input)
  dat <- build_pair_data(mmyy_input)
  lm_coefficients[[mmyy_input]] <- tibble(month = mmyy_input, covariate = covariates,
                                          lm_coefficient = coef(lm(reformulate(covariates, "prob"), data = dat))[-1])

  # Tune the random forest by node-blocked CV, on folds not used for evaluation
  tuning_splits <- make_splits(dat, "node")
  tuning <- rf_grid %>%
    mutate(r2_cv_node = map2_dbl(min.node.size, mtry, ~ cross_validate(
      dat, tuning_splits, make_fit_rf(.x, .y, num.trees = 300))$r2),
      month = mmyy_input)
  tuning_results[[mmyy_input]] <- tuning
  best <- slice_max(tuning, r2_cv_node, n = 1, with_ties = FALSE)
  message("  RF tuned: min.node.size = ", best$min.node.size, ", mtry = ", best$mtry)
  models <- list(Linear = fit_lm, GAM = fit_gam, RF = make_fit_rf(best$min.node.size, best$mtry))

  # The same fold assignments are used for every model
  splits <- list()
  for(scheme in cv_schemes){
    for(r in seq_len(if(scheme == "random") 1 else n_repeats)){
      splits[[length(splits) + 1]] <- list(scheme = scheme, repeat_id = r, splits = make_splits(dat, scheme))
    }
  }

  for(model_name in names(models)){
    fit <- models[[model_name]]
    predict_fn <- fit(dat)
    fit_results[[length(fit_results) + 1]] <- tibble(
      month = mmyy_input, model = model_name, scheme = "in_sample", repeat_id = 1,
      n_pairs = nrow(dat), r2 = r_squared(dat$prob, predict_fn(dat)))
    for(s in splits){
      cv <- cross_validate(dat, s$splits, fit, do_importance = s$scheme != "random")
      fit_results[[length(fit_results) + 1]] <- tibble(
        month = mmyy_input, model = model_name, scheme = s$scheme, repeat_id = s$repeat_id,
        n_pairs = nrow(dat), r2 = cv$r2)
      if(!is.null(cv$importance)){
        importance_results[[length(importance_results) + 1]] <- cv$importance %>%
          mutate(month = mmyy_input, model = model_name, scheme = s$scheme, repeat_id = s$repeat_id)
      }
    }
    for(x in covariates){
      ale_results[[length(ale_results) + 1]] <- ale(predict_fn, dat, x) %>%
        mutate(month = mmyy_input, model = model_name, covariate = x)
    }
  }
}

fit_df <- bind_rows(fit_results)
tuning_df <- bind_rows(tuning_results)
importance_df <- bind_rows(importance_results)
ale_df <- bind_rows(ale_results)
lm_coefficients_df <- bind_rows(lm_coefficients)

fit_summary <- fit_df %>%
  group_by(month, model, scheme) %>%
  summarise(r2_mean = mean(r2), r2_sd = sd(r2), n_repeats = n(), .groups = "drop")
importance_summary <- importance_df %>%
  group_by(month, model, scheme, covariate) %>%
  summarise(r2_drop_mean = mean(r2_drop), r2_drop_sd = sd(r2_drop), .groups = "drop")
# Does each flexible model agree with the sign of the linear coefficient?
# Direction = sign of the ALE change between the 10th and 90th percentile of the covariate
direction_df <- ale_df %>%
  group_by(month, model, covariate) %>%
  summarise(ale_change = if(n() == 2) diff(effect) else
              approx(value, effect, quantile(value, 0.9))$y - approx(value, effect, quantile(value, 0.1))$y,
            .groups = "drop") %>%
  left_join(lm_coefficients_df, by = c("month", "covariate")) %>%
  mutate(same_direction_as_lm = sign(ale_change) == sign(lm_coefficient))

write_csv(fit_df, file.path(out_dir, "ml_model_fit.csv"))
write_csv(fit_summary, file.path(out_dir, "ml_model_fit_summary.csv"))
write_csv(tuning_df, file.path(out_dir, "ml_rf_tuning.csv"))
write_csv(importance_df, file.path(out_dir, "ml_permutation_importance.csv"))
write_csv(importance_summary, file.path(out_dir, "ml_permutation_importance_summary.csv"))
write_csv(ale_df, file.path(out_dir, "ml_ale.csv"))
write_csv(direction_df, file.path(out_dir, "ml_effect_direction.csv"))

# Plots (marked as preliminary unless MOBILITY_SYNTHETIC=FALSE)
source("src/R/plot_sensitivity_ml.R")

print(fit_summary, n = Inf)
print(direction_df %>% count(model, same_direction_as_lm))
