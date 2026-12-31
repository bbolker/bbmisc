# Coding rules

Decisions on what counts as "a GLM with two or more explanatory variables"
(F&S 2011), applied when filling in `coding.csv`.

- Mixed models (LMM, GLMM) count.
- GAMs and Bayesian regressions do not count; record them in `model_class`.
- RNA-seq and other genomics analyses (e.g. per-gene differential-expression
  GLMs in DESeq2/edgeR/limma, GWAS) do not count. A paper whose only models are
  of this kind is coded `uses_glm_2plus = n` and is dropped from the
  denominator of empirical studies; if it also has ordinary GLMs, code those.
- Phylogenetic GLS (PGLS) and other frequentist regressions with correlated
  errors count as LMs, provided they have two or more predictors.

## Full model presented

- `y` if results for every term of the full (global, pre-selection) model are
  reported anywhere, including the supplement: coefficient tables, or a full
  ANOVA/Wald/LRT table of every term (even without parameter estimates).
- A paper that never simplifies and reports its fitted model counts as `y`.
- An AIC/AICc model-comparison table that lists the full model as one of the
  candidates does not count, since it gives no estimates for its terms.

## Model selection

- Choosing the random-effects structure by AIC (or dropping random effects by
  any criterion) does not count as model selection; only data-driven choice
  of fixed-effect terms (predictors or interactions) does. Code such papers
  `model_selection = none (...)`, with the random-effects step described in
  parentheses.
  (@matuschekBalancingTypeError2017 recommend backward selection of random
  effects with a relaxed p-value criterion, and find that it barely inflates
  type I error.)

## Multiple-comparison correction

- `mcc` records corrections for the number of model terms (or models) tested,
  e.g. an experiment-wide Holm correction.
- Post hoc pairwise adjustments within a factor (Tukey, emmeans-adjusted
  contrasts, Bonferroni/Holm on pairwise comparisons) go in
  `posthoc_adjustment` instead; they do not count as `mcc`.
- `emmeans` pairwise comparisons with no stated adjustment are assumed to be
  Tukey-adjusted.
- In either column, a correction applied to a model after selection counts
  only as "minimal k": it corrects for the retained terms, not for those in
  the original model. Add "minimal k: applied after selection" inside the
  parentheses.

## Sample size

- N is the level of replication at which an effect is actually tested,
  following level-counting rules for effects and grouping variables. In a
  nested design (the effect does not vary within groups), N is the number of
  groups. In a block design (the effect varies within groups), N is close to
  the number of observations.
- This is often hard to work out in a quick pass. If so, record the number of
  observations and say so in `notes`.

## Numeric summaries

- `n_explanatory_max`, `n_terms_max`, `N_over_k_min`: one number per paper,
  from the largest model (predictors; terms including interactions) and the
  model with the smallest N/k. `Inf` = "large"; blank = unknown; "<2" is
  stored as 2. The free-text columns keep the details.

## Treatment x covariate interactions

- `trt_x_covariate` (experimental or "both" designs only): an interaction
  between a manipulated treatment and a variable that was measured rather
  than assigned (sex, population, species, site, date). Treatment x treatment
  interactions do not count. `y?` marks borderline cases, which are counted
  as `y`.

## Data dictionary

Columns of `coding.csv` and `review_blind.csv`, one row per paper. Terms,
parameters and interactions refer to fixed effects. When `uses_glm_2plus = n`,
the model-related columns can be left blank.

### Paper metadata

| Column | Meaning |
|---|---|
| `doi` | article DOI |
| `journal` | journal name |
| `title` | article title (`review_blind.csv` only) |
| `url` | DOI link (`review_blind.csv` only) |
| `file` | local copy of the article (`review_blind.csv` only) |
| `supplement` | local copies of supplements, if any (`review_blind.csv` only) |

### Study and models

| Column | Values | Meaning |
|---|---|---|
| `empirical` | `y`/`n` | analyses empirical data (not a review, theory, simulation, methods paper or comment) |
| `design` | `experimental`, `observational`, `both` | whether any predictors were manipulated |
| `uses_glm_2plus` | `y`/`n` | fits at least one GLM (in the broad sense above) with two or more explanatory variables |
| `model_class` | text | kinds of models fitted (LM, GLMM, ...), with family or software if useful; start with `genomics only` or `Bayesian` when that applies (the summary code matches on these) |
| `n_explanatory` | text | number of explanatory variables, with details (e.g. a range across models) |
| `n_explanatory_max` | number | predictors in the largest model |
| `n_terms_incl_interactions` | text | number of model terms, counting each interaction as a term, with details |
| `n_terms_max` | number | terms in the largest model, including interactions |
| `k_params` | text | number of estimated coefficients, not counting the intercept (a factor with *L* levels contributes *L* − 1); a value or range, saying which model it refers to if unclear (no numeric maximum: it enters the summary only through `N_over_k_min`) |
| `interactions` | `y`/`n` | any interaction considered, whether or not it was retained |
| `interaction_type` | text | which variables interact |
| `trt_x_covariate` | `y`, `y?`, `n` (+ text) | treatment × covariate interaction; blank for observational studies |

### Sample size

| Column | Values | Meaning |
|---|---|---|
| `sample_size_N` | text | sample size(s) for the model(s) |
| `N_over_k` | text | sample size divided by `k_params` |
| `N_over_k_min` | number | smallest N/k over the paper's models |

### Selection and reporting

| Column | Values | Meaning |
|---|---|---|
| `full_model_reconstructable` | `y`/`n` (+ text) | the reader can tell which terms were in the full model, whether or not its results are reported |
| `model_selection` | `none` or text (+ details) | data-driven choice of fixed-effect terms: method (backward, AIC, ...) and what it was applied to |
| `variables_discarded` | `y`/`n` (+ text) | any terms dropped from a model |
| `full_model_presented` | `y`/`n`, `n/a` (+ text) | results reported for every term of the full model |
| `mcc` | `none` or text | correction for the number of terms or models tested |
| `posthoc_adjustment` | `none` or text | adjustment of pairwise comparisons within a factor |

### Coder's assessment

| Column | Values | Meaning |
|---|---|---|
| `confidence` | `high`, `medium`, `low` | how sure the coder is of the row as a whole |
| `evidence` | text | quotes or locations (section, table) supporting the codes |
| `notes` | text | anything else, including judgment calls |

The summary tables in `lit_review.qmd` read text columns by pattern: begin
`trt_x_covariate` and `full_model_presented` with `y` or `n`, and
`model_selection`, `mcc` and `posthoc_adjustment` with `none` when there is
none.

## Numeric columns for summaries

- `k_params_max`: the largest number in `k_params`, as a plain number.
- `N_num`: sample size of the model with the smallest N/k, filled only for papers that used model selection.
