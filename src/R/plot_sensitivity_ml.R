# Figures for the machine learning analysis of co-clustering (sensitivity_ml.R),
# made from the CSVs it writes:
#   - fig4_rf_importance: random forest drop-column importance by month (Fig. 4)
#   - fig5_effects_<month>: random forest and linear effects in one month (Fig. 5)
#   - figS_r2_models: out-of-sample R squared of the linear model, GAM and random forest
#   - figS_ale_<covariate>: random forest and linear effects in every month
#
# The mobility data in this repository is synthetic, so by default every figure
# is marked as preliminary. Only set MOBILITY_SYNTHETIC=FALSE when the analysis
# has been run with the real O2 mobility data.
library(tidyverse)

out_dir <- Sys.getenv("OUT_DIR", "outputs/ml")
mobility_synthetic <- as.logical(Sys.getenv("MOBILITY_SYNTHETIC", "TRUE"))
fig5_month <- Sys.getenv("FIG5_MONTH", "12-2021")

synthetic_warning <- if(mobility_synthetic){
  paste0("PRELIMINARY - DO NOT USE: fitted with SYNTHETIC mobility data.\n",
         "Mobility effects are meaningless and other results may change; ",
         "re-run with the real O2 mobility data before including in the paper.")
} else NULL

# Labels, order and colours follow Fig. 4 of the paper (run_and_plot_epianalysis.R)
covariate_labels <- c(
  mob_per_pop_within_diff = "Absolute difference in monthly within-LTLA mobility per capita (monthly trips per capita)",
  mob_per_pop_between = "Average mobility per capita between the LTLAs (monthly trips per capita)",
  imd_per10_diff = "Absolute difference in IMD levels (scaled by 10)",
  pop_density_per1000_diff = "Absolute difference in population density (1000 people per square kilometer)",
  prop_diff = "Logged absolute difference in the proportion of people over 64 years",
  distance_km_per100 = "Distance between the centroids of the LTLAs (100 km)",
  is_neighbour = "Shared boundary indicator (1:Yes)")
covariate_colours <- setNames(c("#028090", "#0d3b66", "#dc0073", "black", "#d1ac00", "#d45113", "#813405"),
                              covariate_labels)
model_colours <- c(Linear = "black", GAM = "#028090", RF = "#d45113")
model_labels <- c(Linear = "Linear regression", GAM = "GAM", RF = "Random forest")

fig4_theme <- theme_bw() +
  theme(legend.title = element_blank(),
        axis.title.x = element_text(size = 16),
        axis.title.y = element_text(size = 16),
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        legend.text = element_text(size = 14),
        strip.text.x = element_text(size = 13),
        strip.background = element_rect(fill = "#f5ebe0"),
        plot.subtitle = element_text(colour = "red3", face = "bold", size = 11))

# Months are stored as "m-yyyy"; order them chronologically and label as "Oct 20"
relabel_month <- function(df){
  month_date <- as.Date(paste0("1-", df$month), "%d-%m-%Y")
  df %>% mutate(month = fct_reorder(format(month_date, "%b %y"), month_date))
}
# Mark the gap between Jan 21 and Dec 21 on a month axis, as in Fig. 4
month_break <- function(df){
  break_pos <- which(levels(df$month) == "Jan 21") + 0.5
  list(annotate("text", x = break_pos, y = -Inf, label = "//", vjust = 0.4, size = 6, colour = "black"),
       coord_cartesian(clip = "off"))
}
# Between-LTLA mobility is very skewed (and includes pairs with zero trips), so it is
# shown on a pseudo-log scale
mobility_x_scale <- scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1e-4, base = 10),
                                       breaks = c(0, 1e-3, 1e-2, 1e-1, 1, 5),
                                       labels = c("0", "0.001", "0.01", "0.1", "1", "5"))

fit_summary <- read_csv(file.path(out_dir, "ml_model_fit_summary.csv"), show_col_types = FALSE)
importance_summary <- read_csv(file.path(out_dir, "ml_dropcolumn_importance_summary.csv"), show_col_types = FALSE)
ale_df <- read_csv(file.path(out_dir, "ml_ale.csv"), show_col_types = FALSE)

save_both <- function(p, name, width, height){
  ggsave(p, file = file.path(out_dir, paste0(name, ".png")), width = width, height = height)
  ggsave(p, file = file.path(out_dir, paste0(name, ".pdf")), width = width, height = height)
}

# ------------------------------------------------------------------------------
# Fig. 4: random forest drop-column importance
# ------------------------------------------------------------------------------
importance_rf <- importance_summary %>%
  filter(model == "RF") %>%
  mutate(covariate = factor(covariate_labels[covariate], levels = covariate_labels)) %>%
  relabel_month()

p_importance <- ggplot(importance_rf, aes(x = month, y = r2_drop_mean, colour = covariate)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.7) +
  geom_errorbar(aes(ymin = r2_drop_mean - r2_drop_sd, ymax = r2_drop_mean + r2_drop_sd), width = 0.2) +
  scale_colour_manual(values = covariate_colours) +
  labs(x = "Date", y = "Decrease in out-of-sample R squared when the covariate is removed",
       subtitle = synthetic_warning) +
  facet_wrap(~ covariate, scales = "free", ncol = 2, labeller = label_wrap_gen(width = 60)) +
  month_break(importance_rf) +
  fig4_theme +
  theme(legend.position = "none")
save_both(p_importance, "fig4_rf_importance", width = 13, height = 12)

# ------------------------------------------------------------------------------
# Effect plots: random forest and linear ALE for each covariate
# ------------------------------------------------------------------------------
plot_effect_panel <- function(df, x){
  df <- df %>% mutate(model = factor(model_labels[model], levels = model_labels))
  p <- ggplot(df, aes(x = value, y = effect, colour = model)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_colour_manual(values = setNames(model_colours, model_labels)) +
    labs(y = "Effect on the probability of co-clustering") +
    fig4_theme +
    theme(legend.position = "bottom")
  if(x == "is_neighbour"){
    # Points for the two values; the joining line carries the legend so that it
    # matches the other panels
    p <- p + geom_line() + geom_point(size = 2, show.legend = FALSE) +
      scale_x_continuous(breaks = c(0, 1), labels = c("No", "Yes"), expand = expansion(add = 0.3))
  } else {
    # ALE is evaluated at the 5% quantiles of the covariate; the rug marks them, so
    # long straight segments show where the data are sparse
    p <- p + geom_line() +
      geom_rug(data = df %>% filter(model == model_labels[["RF"]]), aes(x = value), inherit.aes = FALSE,
               sides = "b", alpha = 0.5, length = unit(0.02, "npc"))
    if(x == "mob_per_pop_between") p <- p + mobility_x_scale
  }
  p
}

# Fig. 5: one month, one panel per covariate, laid out like Fig. 4. Panels are
# drawn separately (and combined with patchwork) so that between-LTLA mobility can
# have its own log scale
fig5_month_label <- format(as.Date(paste0("1-", fig5_month), "%d-%m-%Y"), "%B %Y")
fig5_panels <- lapply(names(covariate_labels), function(x){
  plot_effect_panel(ale_df %>% filter(month == fig5_month, covariate == x) %>%
                      mutate(panel = covariate_labels[[x]]), x) +
    facet_wrap(~ panel, labeller = label_wrap_gen(width = 60)) +
    labs(x = NULL, y = paste0("Effect on the probability of co-clustering, ", fig5_month_label))
})
p_fig5 <- patchwork::wrap_plots(fig5_panels, ncol = 2, guides = "collect") +
  patchwork::plot_layout(axis_titles = "collect") +
  patchwork::plot_annotation(subtitle = synthetic_warning,
                             theme = theme(plot.subtitle = element_text(colour = "red3", face = "bold", size = 11))) &
  theme(legend.position = "bottom")
save_both(p_fig5, paste0("fig5_effects_", fig5_month), width = 13, height = 13)

# Appendix: every month, one figure per covariate
for(x in names(covariate_labels)){
  p_ale <- plot_effect_panel(ale_df %>% filter(covariate == x) %>% relabel_month(), x) +
    facet_wrap(~ month, nrow = 2, scales = "free_y") +
    labs(x = covariate_labels[[x]], subtitle = synthetic_warning)
  save_both(p_ale, paste0("figS_ale_", x), width = 13, height = 7)
}

# ------------------------------------------------------------------------------
# Supplement: out-of-sample R squared of the three models
# ------------------------------------------------------------------------------
r2_node <- fit_summary %>%
  filter(scheme == "node") %>%
  mutate(model = factor(model_labels[model], levels = model_labels)) %>%
  relabel_month()
p_r2 <- ggplot(r2_node, aes(x = month, y = r2_mean, colour = model)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(position = position_dodge(width = 0.5), alpha = 0.7, size = 2) +
  geom_errorbar(aes(ymin = r2_mean - r2_sd, ymax = r2_mean + r2_sd),
                position = position_dodge(width = 0.5), width = 0.3) +
  scale_colour_manual(values = setNames(model_colours, model_labels)) +
  labs(x = "Date", y = "Out-of-sample R squared (node-blocked cross-validation)",
       subtitle = synthetic_warning) +
  month_break(r2_node) +
  fig4_theme +
  theme(legend.position = "bottom")
save_both(p_r2, "figS_r2_models", width = 10, height = 6)
