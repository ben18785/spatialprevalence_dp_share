# Plot the results of the ML sensitivity analysis (sensitivity_ml.R) from the
# CSVs it writes to outputs/ml.
#
# The mobility data in this repository is synthetic, so by default every figure
# is marked as preliminary. Only set MOBILITY_SYNTHETIC=FALSE when the analysis
# has been run with the real O2 mobility data.
library(tidyverse)

out_dir <- Sys.getenv("OUT_DIR", "outputs/ml")
mobility_synthetic <- as.logical(Sys.getenv("MOBILITY_SYNTHETIC", "TRUE"))

synthetic_warning <- if(mobility_synthetic){
  paste0("PRELIMINARY - DO NOT USE: fitted with SYNTHETIC mobility data.\n",
         "Mobility effects are meaningless and other results may change; ",
         "re-run with the real O2 mobility data before including in the paper.")
} else NULL
warning_theme <- theme(plot.subtitle = element_text(colour = "red3", face = "bold", size = 11))

model_colours <- c(Linear = "#7f7f7f", GAM = "#1b9e77", RF = "#d95f02")
scheme_labels <- c(in_sample = "In sample", node = "Node-blocked CV",
                   random = "Random pair CV (leaky)")
covariate_labels <- c(mob_per_pop_within_diff = "Diff. in within-LTLA mobility per capita",
                      mob_per_pop_between = "Between-LTLA mobility per capita",
                      imd_per10_diff = "Diff. in IMD (/10)",
                      pop_density_per1000_diff = "Diff. in pop. density (1000/km2)",
                      prop_diff = "log diff. in proportion over 64",
                      distance_km_per100 = "Distance (100 km)",
                      is_neighbour = "Shared boundary",
                      spatial_and_mobility_between = "Distance + boundary + between mobility (grouped)")

# Months are stored as "m-yyyy"; order them chronologically and label as "Oct 20"
relabel_month <- function(df){
  month_date <- as.Date(paste0("1-", df$month), "%d-%m-%Y")
  df %>% mutate(month = fct_reorder(format(month_date, "%b %y"), month_date))
}

fit_summary <- read_csv(file.path(out_dir, "ml_model_fit_summary.csv"), show_col_types = FALSE)
importance_summary <- read_csv(file.path(out_dir, "ml_permutation_importance_summary.csv"), show_col_types = FALSE)
ale_df <- read_csv(file.path(out_dir, "ml_ale.csv"), show_col_types = FALSE)

p_fit <- fit_summary %>%
  mutate(scheme = factor(scheme_labels[scheme], levels = scheme_labels)) %>%
  relabel_month() %>%
  ggplot(aes(x = month, y = r2_mean, colour = model, group = model)) +
  geom_line() +
  geom_pointrange(aes(ymin = r2_mean - r2_sd, ymax = r2_mean + r2_sd), size = 0.2, na.rm = TRUE) +
  facet_wrap(~ scheme, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = model_colours) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x = "Month", y = "R squared (mean ± SD over fold assignments)", colour = NULL,
       subtitle = synthetic_warning) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  warning_theme
ggsave(p_fit, file = file.path(out_dir, "ml_r2.png"), width = 15, height = 4.5)

# Variable importance, styled after Fig. 4 (run_and_plot_epianalysis.R): same
# strip titles and panel order, with colour showing the model instead of the covariate
fig4_strip_labels <- c(
  mob_per_pop_within_diff = "Absolute difference in monthly within-LTLA mobility per capita (monthly trips per capita)",
  mob_per_pop_between = "Average mobility per capita between the LTLAs (monthly trips per capita)",
  imd_per10_diff = "Absolute difference in IMD levels (scaled by 10)",
  pop_density_per1000_diff = "Absolute difference in population density (1000 people per square kilometer)",
  prop_diff = "Logged absolute difference in the proportion of people over 64 years",
  distance_km_per100 = "Distance between the centroids of the LTLAs (100 km)",
  is_neighbour = "Shared boundary indicator (1:Yes)",
  spatial_and_mobility_between = "Distance, shared boundary and average mobility between the LTLAs (permuted together)")
fig4_model_colours <- c(Linear = "black", GAM = "#028090", RF = "#d45113")

importance_node <- importance_summary %>%
  filter(scheme == "node") %>%
  mutate(covariate = factor(fig4_strip_labels[covariate], levels = fig4_strip_labels),
         model = factor(model, levels = names(fig4_model_colours))) %>%
  relabel_month()
# Mark the gap between Jan 21 and the next month analysed, as in Fig. 4
break_pos <- which(levels(importance_node$month) == "Jan 21") + 0.5

p_importance <- ggplot(importance_node, aes(x = month, y = r2_drop_mean, colour = model)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(position = position_dodge(width = 0.6), alpha = 0.7) +
  geom_errorbar(aes(ymin = r2_drop_mean - r2_drop_sd, ymax = r2_drop_mean + r2_drop_sd),
                position = position_dodge(width = 0.6), width = 0.2) +
  scale_colour_manual(values = fig4_model_colours) +
  scale_y_continuous(labels = function(x) x*100) +
  labs(x = "Date", y = "Drop in out-of-sample R squared when permuted (percentage points)",
       title = "Permutation importance (node-blocked CV, mean ± SD over fold assignments)",
       subtitle = synthetic_warning) +
  facet_wrap(~ covariate, scales = "free", ncol = 2, labeller = label_wrap_gen(width = 60)) +
  annotate("text", x = break_pos, y = -Inf, label = "//", vjust = 0.4, size = 6, colour = "black") +
  coord_cartesian(clip = "off") +
  theme_bw() +
  theme(legend.title = element_blank(),
        legend.position = "bottom",
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        legend.text = element_text(size = 14),
        strip.text.x = element_text(size = 13),
        strip.background = element_rect(fill = "#f5ebe0")) +
  warning_theme
ggsave(p_importance, file = file.path(out_dir, "ml_importance_node.png"), width = 13, height = 13)

for(x in setdiff(unique(ale_df$covariate), "is_neighbour")){
  p_ale <- ale_df %>%
    filter(covariate == x) %>%
    relabel_month() %>%
    ggplot(aes(x = value, y = effect, colour = model)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_line() +
    facet_wrap(~ month, nrow = 2) +
    scale_colour_manual(values = model_colours) +
    labs(x = covariate_labels[[x]], y = "Accumulated local effect on P(co-cluster)",
         subtitle = synthetic_warning, colour = NULL) +
    theme_bw() +
    warning_theme
  ggsave(p_ale, file = file.path(out_dir, paste0("ml_ale_", x, ".png")), width = 12, height = 6)
}
