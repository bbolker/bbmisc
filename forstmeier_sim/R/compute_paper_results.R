## Writes output/paper_results.rds: a named list of the computed numbers
## quoted in interax_select.qmd, stored unrounded. Elements:
##   design    -- nsim, alpha, N, m, k_max
##   largest_r -- median (over designs) largest |r| among factors, named by N
##   unsel     -- unselected model, N = 30, m = 6: Bonferroni and max-t FWER
##   gap       -- uncorrected FWER, selected (all) vs. selected (interactions
##                only): largest gap, and the N = 50, m = 6 case
##   calib     -- selected (all), all estimates, N = 50, m = 6: range over
##                Dunn-Sidak/Holm/max-t for minimal and maximal k
##   maxt      -- selected (all) max-t rates at m = 6, indexed as
##                maxt[[estimates]][[multcomp_k]][[N]], estimates = all, main
##   maxt_restricted_m4
##             -- selected (interactions only) max-t rates for main effects,
##                N = 30, m = 4, for minimal and maximal k
##   maxt_restricted_all
##             -- selected (interactions only) max-t rates for all estimates,
##                N = 30: minimal k at m = 3, maximal k at m = 4
##   maxt_restricted_N200, maxt_unrestricted_N200
##             -- selected (interactions only) and selected (all) max-t rates
##                with maximal k, N = 200, indexed as [[estimates]][[m]],
##                estimates = all, main
##   restricted_N30_m6
##             -- selected (interactions only), N = 30, m = 6, indexed as
##                [[measure]][[estimates]]: maxt_minimal (max-t FWER, minimal k)
##                and perparam (uncorrected per-parameter rate)
##   diff      -- largest absolute differences between selection scenarios
##                (main effects only) and between all and main-effect
##                per-parameter rates
##   rates     -- data frame of every with-interactions rate, for other lookups

library(here)
library(dplyr)
library(tidyr)

source(here::here("forstmeier_sim", "R", "plot_corrections_by_scenario_core.R"))

out_dir <- here::here("forstmeier_sim", "output")
results_path <- file.path(out_dir, "corrections_results.rds")

## short codes in place of the plot labels
decode <- function(x, labels) names(labels)[match(as.character(x), labels)]

rates <- bind_rows(
  all = build_corrections_by_scenario_summary(results_path),
  main = build_main_effects_summary(results_path),
  .id = "estimates"
) |>
  filter(interactions) |>
  transmute(estimates,
            scenario = decode(scenario, scenario_labels),
            criterion = decode(criterion, criterion_labels),
            multcomp_k, N, m, k, n, prop)

## the single rate matching the conditions
rate <- function(...) {
  d <- filter(rates, ...)
  stopifnot(nrow(d) == 1)
  d$prop
}

N_values <- sort(unique(rates$N))
m_max <- max(rates$m)

design <- list(nsim = unique(rates$n), alpha = 0.05, N = N_values,
               m = sort(unique(rates$m)), k_max = max(rates$k))
stopifnot(length(design$nsim) == 1)

fc <- readRDS(file.path(out_dir, "factor_correlations.rds"))
largest_r <- setNames(fc$median_largest_r, fc$N)

unsel <- lapply(c(bonferroni = "bonferroni", maxt = "maxT"), function(cr) {
  ## Bonferroni is not part of the plot summaries
  raw <- readRDS(results_path)
  mean(raw[[paste0("sig_", cr, "_unselected")]][raw$interactions & raw$N == 30 & raw$m == m_max])
})

gaps <- rates |>
  filter(estimates == "all", criterion == "raw", scenario != "unselected") |>
  select(scenario, N, m, k, prop) |>
  pivot_wider(names_from = scenario, values_from = prop) |>
  mutate(gap = step - step_restricted)
gap <- list(
  largest = as.list(slice_max(gaps, gap, n = 1, with_ties = FALSE)),
  N50 = as.list(filter(gaps, N == 50, m == m_max))
)

calib <- lapply(c(minimal = "minimal", maximal = "maximal"), function(cal) {
  range(filter(rates, estimates == "all", scenario == "step", multcomp_k == cal,
               criterion %in% c("dunnsidak", "holm", "maxT"),
               N == 50, m == m_max)$prop)
})

maxt <- lapply(c(all = "all", main = "main"), function(est) {
  lapply(c(minimal = "minimal", maximal = "maximal"), function(cal) {
    sapply(setNames(N_values, N_values), function(N_i) {
      rate(estimates == est, scenario == "step", criterion == "maxT",
           multcomp_k == cal, N == N_i, m == m_max)
    })
  })
})

maxt_restricted_m4 <- lapply(c(minimal = "minimal", maximal = "maximal"), function(cal) {
  rate(estimates == "main", scenario == "step_restricted", criterion == "maxT",
       multcomp_k == cal, N == 30, m == 4)
})

maxt_restricted_all <- lapply(list(minimal_m3 = list(k = "minimal", m = 3),
                                   maximal_m4 = list(k = "maximal", m = 4)), function(x) {
  rate(estimates == "all", scenario == "step_restricted", criterion == "maxT",
       multcomp_k == x$k, N == 30, m == x$m)
})

maxt_N200 <- function(scen) {
  lapply(c(all = "all", main = "main"), function(est) {
    sapply(setNames(design$m, design$m), function(m_i) {
      rate(estimates == est, scenario == scen, criterion == "maxT",
           multcomp_k == "maximal", N == 200, m == m_i)
    })
  })
}
maxt_restricted_N200 <- maxt_N200("step_restricted")
maxt_unrestricted_N200 <- maxt_N200("step")

restricted_N30_m6 <- lapply(list(maxt_minimal = list(criterion = "maxT", k = "minimal"),
                                 perparam = list(criterion = "perparam", k = "none")),
                            function(x) {
  sapply(c(all = "all", main = "main"), function(est) {
    rate(estimates == est, scenario == "step_restricted", criterion == x$criterion,
         multcomp_k == x$k, N == 30, m == 6)
  })
})

scen_diff <- build_main_effects_scenario_diff(results_path)
perparam <- rates |>
  filter(criterion == "perparam", scenario != "unselected") |>
  select(estimates, scenario, N, m, prop) |>
  pivot_wider(names_from = estimates, values_from = prop)
diff <- list(
  scenario_excl_maxt_minimal =
    max(abs(filter(scen_diff, !(criterion == criterion_labels[["maxT"]] &
                                  multcomp_k == "minimal"))$est)),
  scenario_maxt_minimal =
    max(abs(filter(scen_diff, criterion == criterion_labels[["maxT"]],
                   multcomp_k == "minimal")$est)),
  perparam_all_vs_main = max(abs(perparam$all - perparam$main))
)

paper_results <- list(design = design, largest_r = largest_r, unsel = unsel, gap = gap,
                      calib = calib, maxt = maxt,
                      maxt_restricted_m4 = maxt_restricted_m4,
                      maxt_restricted_all = maxt_restricted_all,
                      maxt_restricted_N200 = maxt_restricted_N200,
                      maxt_unrestricted_N200 = maxt_unrestricted_N200,
                      restricted_N30_m6 = restricted_N30_m6, diff = diff, rates = rates)
saveRDS(paper_results, file.path(out_dir, "paper_results.rds"))
