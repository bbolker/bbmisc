## Reads output/corrections_results.rds and writes two figures for the two
## model-selection scenarios (with-interactions cases only):
##   output/fig_maxT_selected.png     -- single-step max-|T| experimentwise
##     error rates; linetype/shape = minimal vs. maximal k
##   output/fig_perparam_selected.png -- uncorrected per-parameter error rates
## In both: rows = selection scenario, columns = N, colour = which estimates
## are counted (all, or main effects only).

library(here)
library(dplyr)
library(tidyr)
library(ggplot2)

source(here::here("forstmeier_sim", "R", "plot_corrections_by_scenario_core.R"))

results_path <- here::here("forstmeier_sim", "output", "corrections_results.rds")

selected_summary <- dplyr::bind_rows(
  `all estimates` = build_corrections_by_scenario_summary(results_path),
  `main effects only` = build_main_effects_summary(results_path),
  .id = "estimates"
) |>
  dplyr::filter(interactions, scenario != scenario_labels[["unselected"]]) |>
  dplyr::mutate(
    N_label = factor(paste0("N = ", N), levels = paste0("N = ", sort(unique(N)))),
    multcomp_k = factor(multcomp_k, levels = c("minimal", "maximal", "none"))
  )

plot_selected <- function(data, ylab_text) {
  ggplot(data, aes(m, prop, colour = estimates)) +
    geom_hline(yintercept = 0.05, colour = "grey40", linetype = "dashed", linewidth = 1) +
    geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi, fill = estimates,
                    group = interaction(estimates, multcomp_k)),
                colour = NA, alpha = 0.3) +
    facet_grid(rows = vars(scenario), cols = vars(N_label)) +
    scale_colour_manual(values = okabe_ito, name = NULL) +
    scale_fill_manual(values = okabe_ito, guide = "none") +
    m_k_scale_x() +
    scale_y_logit(c(data$ci_lo, data$ci_hi)) +
    ylab(ylab_text) +
    zmargin
}

theme_set(theme_bw())

fig_maxT <- plot_selected(dplyr::filter(selected_summary, criterion == criterion_labels[["maxT"]]),
                          "Experimentwise type I error rate (single-step max-t)") +
  geom_line(aes(linetype = multcomp_k)) +
  geom_point(aes(shape = multcomp_k)) +
  scale_linetype_manual(values = c(minimal = "22", maximal = "solid"), name = "multcomp k") +
  scale_shape_manual(values = c(minimal = 17, maximal = 16), name = "multcomp k")

fig_perparam <- plot_selected(dplyr::filter(selected_summary, criterion == criterion_labels[["perparam"]]),
                              "Per-parameter type I error rate") +
  geom_line() +
  geom_point()

ggsave(here::here("forstmeier_sim", "output", "fig_maxT_selected.png"),
       fig_maxT, width = 11, height = 6.5, dpi = 150)
ggsave(here::here("forstmeier_sim", "output", "fig_perparam_selected.png"),
       fig_perparam, width = 11, height = 6.5, dpi = 150)
