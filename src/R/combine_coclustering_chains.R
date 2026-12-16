# Combine the chains from run_coclustering_chain.R into, for each month:
#   - prob_clustertrend_assignment_<m-yyyy>.rds: the probability that each pair of
#     LTLAs is in the same cluster (second half of every chain, chains pooled),
#     in the same format as create_prob_clustering()
#   - all_chains_all_clustertrend_assignment_<m-yyyy>.rds: the list of chains, as
#     saved by create_clustertrends.R
#
# Usage: Rscript src/R/combine_coclustering_chains.R <chains_dir> <out_dir>
library(dplyr)
library(tidyr)
library(tibble)

args <- commandArgs(trailingOnly = TRUE)
chains_dir <- args[1]
out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

chain_files <- list.files(chains_dir, pattern = "^chain_.*\\.rds$", full.names = TRUE, recursive = TRUE)
chains <- lapply(chain_files, readRDS)
monthyears <- unique(sapply(chains, `[[`, "monthyear"))

for(monthyear in monthyears){
  month_chains <- Filter(function(x) x$monthyear == monthyear, chains)
  month_chains <- month_chains[order(sapply(month_chains, `[[`, "chain"))]
  location_fine <- month_chains[[1]]$location_fine
  stopifnot(all(sapply(month_chains, function(x) identical(x$location_fine, location_fine))))
  message(monthyear, ": ", length(month_chains), " chains of ", month_chains[[1]]$maxIters, " iterations")

  # Count how often each pair is in the same cluster over the second half of each chain
  n <- length(location_fine)
  co_matrix <- matrix(0, n, n)
  n_kept <- 0
  for(x in month_chains){
    for(iter in ((x$maxIters %/% 2) + 1):x$maxIters){
      assignment <- x$assignments[, iter]
      co_matrix <- co_matrix + outer(assignment, assignment, "==")
      n_kept <- n_kept + 1
    }
  }
  similarity_matrix <- co_matrix / n_kept
  similarity_matrix[lower.tri(similarity_matrix, diag = TRUE)] <- NA
  dimnames(similarity_matrix) <- list(location_fine, location_fine)

  df_long <- similarity_matrix %>%
    as.data.frame() %>%
    rownames_to_column(var = "location_fine1") %>%
    pivot_longer(cols = -location_fine1, names_to = "location_fine2",
                 values_to = "prob", values_drop_na = TRUE)

  month_date <- as.Date(paste0(monthyear, "-01"))
  mmyy <- paste0(as.integer(format(month_date, "%m")), "-", format(month_date, "%Y"))
  saveRDS(df_long, file = file.path(out_dir, paste0("prob_clustertrend_assignment_", mmyy, ".rds")))
  saveRDS(lapply(month_chains, `[[`, "assignments"),
          file = file.path(out_dir, paste0("all_chains_all_clustertrend_assignment_", mmyy, ".rds")))
}
