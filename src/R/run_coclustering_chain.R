# Run one MCMC chain of the Dirichlet process clustering for one month, so that
# chains can be run in parallel (see .github/workflows/coclustering.yml).
# Settings and initialisation follow create_clustertrends.R.
#
# Usage: Rscript src/R/run_coclustering_chain.R <yyyy-mm> <chain> <maxIters> <out_dir>
# e.g.   Rscript src/R/run_coclustering_chain.R 2020-12 1 10000 chains
library(dplyr)
library(tidyr)
source("src/R/functions/function_dp_gibbs_multivariate.R")
source("src/R/functions/function_utility.R")

args <- commandArgs(trailingOnly = TRUE)
monthyear <- args[1]
chain <- as.integer(args[2])
maxIters <- as.integer(args[3])
out_dir <- args[4]

alpha <- 2
sigma_mult_factor <- 1/100000

dat_og <- read.csv("data/raw/ltla_in_region_debiased_prev.csv")
weeks <- unique(dat_og$week_date)
weeks <- weeks[format(as.Date(weeks), "%Y-%m") == monthyear]
data <- dat_og %>%
  filter(week_date %in% weeks) %>%
  dplyr::select(location_fine, week_date, mean_prev)
# Remove LTLAs with missing prevalence information for one or more weeks
data <- reshape(data, idvar = "location_fine", timevar = "week_date", direction = "wide") %>%
  na.omit()
data_location_fine <- data$location_fine
data <- as.matrix(data[, -1])
n_weeks <- ncol(data)

# The seed depends only on the month and chain, so any chain can be rerun on its own
set.seed(as.integer(gsub("-", "", monthyear)) * 10 + chain)

# Chain 1 starts with every LTLA in its own cluster; the other chains start with
# LTLAs spread evenly over a random number of clusters
c_init <- if(chain == 1) seq_len(nrow(data)) else create_c_init(sample(1:nrow(data), 1), data)

result <- dp_gibbs(data = data, alpha = alpha,
                   mu0 = matrix(rep(0, n_weeks), ncol = n_weeks),
                   sigma0 = diag(n_weeks),
                   sigma = diag(n_weeks) * sigma_mult_factor,
                   c_init = c_init, maxIters = maxIters)
storage.mode(result) <- "integer"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
saveRDS(list(monthyear = monthyear, chain = chain, maxIters = maxIters,
             location_fine = data_location_fine, assignments = result),
        file = file.path(out_dir, paste0("chain_", monthyear, "_", chain, ".rds")))
