## Writes output/lit_review.rds: the literature-survey comparison table, one
## column per survey, as list(with_ci, without_ci). A newline within a cell
## separates the main value from its detail (95% CI, or median and number of
## papers); each report formats that itself. Used by lit_review.qmd and
## interax_select.qmd.
##
## The confidence intervals are exact (Clopper-Pearson) binomial intervals from
## binom.test(), treating the papers in each cell as independent draws.

lit_path <- function(f) here::here("forstmeier_sim", "lit_review", f)

cell <- function(x, n, ci = TRUE) {
  if (n == 0) return("–")
  out <- sprintf("%d/%d (%.0f%%)", x, n, 100 * x / n)
  if (!ci) return(out)
  lim <- 100 * binom.test(x, n)$conf.int
  sprintf("%s\n%.0f–%.0f%%", out, lim[1], lim[2])
}
rng <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return("–")
  f <- function(v) ifelse(is.infinite(v), "large", format(signif(v, 2), trim = TRUE, scientific = FALSE))
  sprintf("%s to %s\nmedian %s; %d papers",
          f(min(x)), f(max(x)), f(median(x)), length(x))
}
## every number in a free-text entry such as "1-15" or "11, 19, 20"
nums <- function(x) as.numeric(unlist(regmatches(x, gregexpr("[0-9]+(\\.[0-9]+)?", x))))
## TRUE if a field records something other than "none"
some <- function(x) !is.na(x) & x != "" & !grepl("^'?none", x)

summarise_survey <- function(d, hand_review = FALSE, ci = TRUE) {
  cell_ <- function(x, n) cell(x, n, ci = ci)
  d <- d[!grepl("^genomics", d$model_class), ]
  g <- d[grepl("^y", d$uses_glm_2plus), ]
  num <- function(x) suppressWarnings(as.numeric(x))
  nk <- num(g$N_over_k_min)
  many <- num(g$n_explanatory_max) >= 6
  big <- num(g$n_terms_max) > 5
  sel <- some(g$model_selection)
  expt <- g[g$design != "observational", ]
  ## the hand review records k and N as free text
  k <- if (hand_review) sapply(g$k_params, function(x) if (length(nums(x))) max(nums(x)) else NA) else num(g$k_params_max)
  N <- if (hand_review) nums(g$sample_size_N[sel]) else num(g$N_num[sel])
  c(cell_(nrow(g), nrow(d)),
    cell_(sum(many, na.rm = TRUE), nrow(g)),
    cell_(sum(many & nk < 3, na.rm = TRUE), sum(many & !is.na(nk), na.rm = TRUE)),
    cell_(sum(grepl("^y", g$interactions)), nrow(g)),
    cell_(sum(grepl("^y", expt$trt_x_covariate)), nrow(expt)),
    cell_(sum(big & sel, na.rm = TRUE), sum(big, na.rm = TRUE)),
    cell_(sum(sel), nrow(g)),
    cell_(sum(grepl("^y", g$full_model_presented)), nrow(g)),
    cell_(sum(some(g$mcc)), nrow(g)),
    cell_(sum(some(g$posthoc_adjustment)), nrow(g)),
    rng(N), rng(k[sel]), rng(nk[sel]))
}

coding_all <- read.csv(lit_path("coding.csv"))
coding07 <- read.csv(lit_path("coding_sept2007.csv"))
blind_post <- read.csv(lit_path("review_blind.csv"))

## ci: whether cells that are proportions include their confidence interval
lit_review_table <- function(ci = TRUE) {
  cell_ <- function(x, n) cell(x, n, ci = ci)
  fs <- c(cell_(28, 50), cell_(6, 28), cell_(3, 6), "80%", cell_(6, 11), cell_(16, 16),
          "at least 16/28\ninferred", cell_(2, 28),
          rep("not reported", 5))
  data.frame(
    quantity = c("Empirical studies using GLMs with ≥ 2 predictors",
                 "Studies with ≥ 6 predictors",
                 "… of which N/k < 3",
                 "Interactions considered",
                 "Experiments with treatment × covariate interactions",
                 "Models with > 5 terms that were simplified",
                 "Any model selection",
                 "Full model presented",
                 "Multiple-comparison correction across terms",
                 "Post hoc pairwise adjustment",
                 "N, papers using selection",
                 "k, papers using selection",
                 "Minimum N/k, papers using selection"),
    `2007: F&S` = fs,
    `2007: Claude` = summarise_survey(coding07, ci = ci),
    `2026: Claude` = summarise_survey(coding_all, ci = ci),
    `10 papers: Claude` = summarise_survey(coding_all[coding_all$doi %in% blind_post$doi, ], ci = ci),
    `10 papers: hand` = summarise_survey(blind_post, hand_review = TRUE, ci = ci),
    check.names = FALSE)
}

comparison <- lit_review_table(ci = TRUE)
saveRDS(list(with_ci = comparison, without_ci = lit_review_table(ci = FALSE)),
        here::here("forstmeier_sim", "output", "lit_review.rds"))

## Values not shown in the table: papers with minimum N/k below a threshold,
## as extras[[year]][[group]][[threshold]], where group is all papers with
## multi-predictor GLMs ("glm") or those using model selection ("selection").
## denominator counts only the papers with a known N/k, and n_papers counts
## every paper in the group.
nk_below <- function(nk, threshold) {
  num <- sum(nk < threshold, na.rm = TRUE)
  den <- sum(!is.na(nk))
  list(numerator = num, denominator = den, proportion = num / den,
       n_papers = length(nk))
}
nk_extras <- function(d) {
  d <- d[!grepl("^genomics", d$model_class) & grepl("^y", d$uses_glm_2plus), ]
  nk <- suppressWarnings(as.numeric(d$N_over_k_min))
  lapply(list(glm = nk, selection = nk[some(d$model_selection)]),
         function(x) lapply(c(lt3 = 3, lt15 = 15), nk_below, nk = x))
}
saveRDS(list(y2007 = nk_extras(coding07), y2026 = nk_extras(coding_all)),
        here::here("forstmeier_sim", "output", "lit_review_extras.rds"))
