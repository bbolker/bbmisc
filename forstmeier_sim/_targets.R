## targets pipeline for the Forstmeier & Schielzeth simulation reproduction.
##
## The simulation/plotting code is written as plain scripts rather than
## pure functions, so this pipeline is built from `format = "file"`
## targets: each script and each artifact it produces is tracked as a
## file, and targets re-sources a script whenever any file it depends on
## (declared by referencing the upstream target name) changes. This is the
## "Makefile in R" pattern.
##
## output/corrections_results.rds is the single simulation output that
## every figure reads from: it screens all three model-simplification
## scenarios (unselected, unrestricted step(), interactions-only step())
## under all five significance criteria (uncorrected, Bonferroni,
## Dunn-Sidak, Holm, single-step max-|T|). Shared logic lives in a handful
## of "core" files sourced by multiple thin wrapper scripts:
##   simulate_fig1.R          -- data generation, the two swappable
##                               step()-simplification strategies
##   simulate_corrections.R   -- one_rep_corrections()/run_condition_corrections()
##   maxT_correction.R        -- single-step max-|T| critical value
##   run_corrections_core.R   -- run_corrections_simulation(): the simulate-and-cache logic
##   plot_fig1_core.R         -- make_fig1_plot(): parametrized 2-panel a/b reproduction
##   plot_corrections_by_scenario_core.R -- patchwork scenario x correction-method figure
##
## interax_select.qmd is a narrative Quarto report discussing and embedding
## the figures above; it's rendered to interax_select.html by the pipeline's
## final target.

library(targets)

list(
  tar_target(sim_functions_file, here::here("forstmeier_sim", "R", "simulate_fig1.R"),
             format = "file"),

  tar_target(maxT_functions_file, here::here("forstmeier_sim", "R", "maxT_correction.R"),
             format = "file"),

  tar_target(corrections_functions_file, here::here("forstmeier_sim", "R", "simulate_corrections.R"),
             format = "file"),

  tar_target(run_corrections_core_file, here::here("forstmeier_sim", "R", "run_corrections_core.R"),
             format = "file"),

  tar_target(graphics_utils_file, here::here("forstmeier_sim", "R", "graphics_utils.R"),
             format = "file"),

  tar_target(run_corrections_script, here::here("forstmeier_sim", "R", "run_corrections_simulation.R"),
             format = "file"),

  tar_target(corrections_results_file, {
    sim_functions_file          ## dependency only: invalidates this target if edited
    maxT_functions_file         ## dependency only
    corrections_functions_file  ## dependency only
    run_corrections_core_file   ## dependency only
    source(run_corrections_script)
    here::here("forstmeier_sim", "output", "corrections_results.rds")
  }, format = "file"),

  ## -- Fig. 1 reproduction: 2-panel a/b layout, one figure per --
  ## -- model-simplification variant --

  tar_target(plot_fig1_core_file, here::here("forstmeier_sim", "R", "plot_fig1_core.R"),
             format = "file"),

  tar_target(make_plot_script, here::here("forstmeier_sim", "R", "make_plot.R"),
             format = "file"),

  tar_target(fig1_png_file, {
    corrections_results_file  ## dependency only
    plot_fig1_core_file         ## dependency only
    graphics_utils_file          ## dependency only
    source(make_plot_script)
    here::here("forstmeier_sim", "output", c("fig1.png", "fig1.pdf"))
  }, format = "file"),

  ## -- multiple-comparisons-correction comparison, unselected model only --

  tar_target(make_corrections_plot_script, here::here("forstmeier_sim", "R", "make_corrections_plot.R"),
             format = "file"),

  tar_target(fig1_corrections_png_file, {
    corrections_results_file  ## dependency only
    graphics_utils_file        ## dependency only
    source(make_corrections_plot_script)
    here::here("forstmeier_sim", "output",
               c("fig1_corrections.png", "fig1_corrections_perparam.png",
                 "fig1_corrections_2panel.png", "fig1_corrections_2panel.pdf"))
  }, format = "file"),

  ## -- scenario x correction-method comparison, combined via patchwork --

  tar_target(plot_corrections_by_scenario_core_file,
             here::here("forstmeier_sim", "R", "plot_corrections_by_scenario_core.R"),
             format = "file"),

  tar_target(make_corrections_by_scenario_plot_script,
             here::here("forstmeier_sim", "R", "make_corrections_by_scenario_plot.R"),
             format = "file"),

  tar_target(fig1_corrections_by_scenario_png_file, {
    corrections_results_file                ## dependency only
    plot_corrections_by_scenario_core_file  ## dependency only
    graphics_utils_file                      ## dependency only
    source(make_corrections_by_scenario_plot_script)
    here::here("forstmeier_sim", "output", "fig1_corrections_by_scenario.png")
  }, format = "file"),

  tar_target(make_main_effects_scenario_diff_plot_script,
             here::here("forstmeier_sim", "R", "make_main_effects_scenario_diff_plot.R"),
             format = "file"),

  tar_target(fig1_mainonly_scenario_diff_png_file, {
    corrections_results_file                ## dependency only
    plot_corrections_by_scenario_core_file  ## dependency only
    graphics_utils_file                      ## dependency only
    source(make_main_effects_scenario_diff_plot_script)
    here::here("forstmeier_sim", "output",
               c("fig1_mainonly_scenario_diff.png", "fig1_mainonly_scenario_diff.pdf"))
  }, format = "file"),

  tar_target(make_corrections_by_method_plot_script,
             here::here("forstmeier_sim", "R", "make_corrections_by_method_plot.R"),
             format = "file"),

  tar_target(fig1_corrections_by_method_png_file, {
    corrections_results_file                ## dependency only
    plot_corrections_by_scenario_core_file  ## dependency only
    graphics_utils_file                      ## dependency only
    source(make_corrections_by_method_plot_script)
    here::here("forstmeier_sim", "output", "fig1_corrections_by_method.png")
  }, format = "file"),

  tar_target(make_corrections_by_N_plot_script,
             here::here("forstmeier_sim", "R", "make_corrections_by_N_plot.R"),
             format = "file"),

  tar_target(fig1_corrections_by_N_png_file, {
    corrections_results_file                ## dependency only
    plot_corrections_by_scenario_core_file  ## dependency only
    graphics_utils_file                      ## dependency only
    source(make_corrections_by_N_plot_script)
    here::here("forstmeier_sim", "output", "fig1_corrections_by_N.png")
  }, format = "file"),

  ## -- correlations among the randomized two-level factors --

  tar_target(compute_factor_correlations_script,
             here::here("forstmeier_sim", "R", "compute_factor_correlations.R"),
             format = "file"),

  tar_target(factor_correlations_file, {
    sim_functions_file  ## dependency only
    source(compute_factor_correlations_script)
    here::here("forstmeier_sim", "output", "factor_correlations.rds")
  }, format = "file"),

  ## -- selection scenarios only, faceted by N --

  tar_target(make_selection_plots_script,
             here::here("forstmeier_sim", "R", "make_selection_plots.R"),
             format = "file"),

  tar_target(selection_plots_png_file, {
    corrections_results_file                ## dependency only
    plot_corrections_by_scenario_core_file  ## dependency only
    graphics_utils_file                      ## dependency only
    source(make_selection_plots_script)
    here::here("forstmeier_sim", "output",
               c("fig_maxT_selected.png", "fig_perparam_selected.png",
                 "fig_maxT_selected.pdf", "fig_perparam_selected.pdf"))
  }, format = "file"),

  ## -- numbers quoted in the report text --

  tar_target(compute_paper_results_script,
             here::here("forstmeier_sim", "R", "compute_paper_results.R"),
             format = "file"),

  tar_target(paper_results_file, {
    corrections_results_file                ## dependency only
    factor_correlations_file                ## dependency only
    plot_corrections_by_scenario_core_file  ## dependency only
    graphics_utils_file                      ## dependency only
    source(compute_paper_results_script)
    here::here("forstmeier_sim", "output", "paper_results.rds")
  }, format = "file"),

  ## -- literature-survey comparison table --

  tar_target(make_lit_review_data_script,
             here::here("forstmeier_sim", "lit_review", "make_lit_review_data.R"),
             format = "file"),
  tar_target(lit_review_csv_files,
             here::here("forstmeier_sim", "lit_review",
                        c("coding.csv", "coding_sept2007.csv", "review_blind.csv")),
             format = "file"),

  tar_target(lit_review_data_file, {
    lit_review_csv_files                   ## dependency only
    source(make_lit_review_data_script, local = TRUE)
    here::here("forstmeier_sim", "output",
               c("lit_review.rds", "lit_review_extras.rds"))
  }, format = "file"),

  ## -- report: discusses and embeds the figures above --

  tar_target(interax_select_qmd_file, here::here("forstmeier_sim", "interax_select.qmd"),
             format = "file"),
  tar_target(interax_select_bib_file, here::here("forstmeier_sim", "interax_select.bib"),
             format = "file"),
  tar_target(interax_select_csl_file, here::here("forstmeier_sim", "harvard-cite-them-right.csl"),
             format = "file"),

  tar_target(citeauthor_filter_file, here::here("forstmeier_sim", "citeauthor.lua"),
             format = "file"),

  tar_target(interax_select_html_file, {
    interax_select_qmd_file                ## dependency only
    interax_select_bib_file                    ## dependency only
    interax_select_csl_file                    ## dependency only
    citeauthor_filter_file                 ## dependency only
    fig1_png_file                          ## dependency only
    fig1_corrections_png_file              ## dependency only
    fig1_corrections_by_scenario_png_file  ## dependency only
    fig1_mainonly_scenario_diff_png_file   ## dependency only
    fig1_corrections_by_method_png_file   ## dependency only
    fig1_corrections_by_N_png_file         ## dependency only
    factor_correlations_file               ## dependency only
    selection_plots_png_file               ## dependency only
    paper_results_file                     ## dependency only
    lit_review_data_file                   ## dependency only
    quarto::quarto_render(input = interax_select_qmd_file, output_format = "html", quiet = TRUE)
    here::here("forstmeier_sim", "interax_select.html")
  }, format = "file"),

  tar_target(interax_select_pdf_file, {
    interax_select_qmd_file                ## dependency only
    interax_select_bib_file                    ## dependency only
    interax_select_csl_file                    ## dependency only
    citeauthor_filter_file                 ## dependency only
    fig1_png_file                          ## dependency only
    fig1_corrections_png_file              ## dependency only
    fig1_mainonly_scenario_diff_png_file   ## dependency only
    factor_correlations_file               ## dependency only
    selection_plots_png_file               ## dependency only
    paper_results_file                     ## dependency only
    lit_review_data_file                   ## dependency only
    interax_select_html_file               ## dependency only: no concurrent renders
    quarto::quarto_render(input = interax_select_qmd_file, output_format = "pdf", quiet = TRUE)
    here::here("forstmeier_sim", "interax_select.pdf")
  }, format = "file")
)
