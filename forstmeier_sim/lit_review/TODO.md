# Lit review TODO

## 2026 survey (all 45 sampled papers coded; supplements fetched where needed)

- [x] Settle definitions of full model / model selection / MCC (now in
  `coding_rules.md`) and recode.
- [x] Spot-check the medium-confidence codings in `coding.csv` against the
  papers.
- [ ] Check "full model presented" against the appendices (not saved locally)
  for ecy.70531, ecy.70478, ecy.70477 and ecy.70458.
- [ ] Mention random-effects selection in the main discussion
  (`forstmeier_sig.qmd`), citing Matuschek et al. 2017.
- [x] Summary table: numeric `*_max`/`*_min` columns, treatment x covariate
  row, exact binomial CIs.
- [x] Genomics-only papers dropped from the denominator (not replaced).
- [ ] Decide: ecy.70478 `trt_x_covariate = y?` (drought response ratio on
  rarity x life history). Suggest keeping it counted, since the response is
  itself a treatment effect.
- [ ] Decide: AmNat 741682 `full_model_presented`. Suggest `n` (no results
  seen for the recipient-lake models with sex and length; supplement not
  checked). `coding_rules.md` doesn't cover papers where only some models
  were simplified.
- [ ] `lit_review.qmd` says two borderline treatment x covariate cases are
  counted; there is now one.

## 2007 calibration (after 2026 is done)

- [ ] Rerun the same pipeline (TOC, abstract screening, sampling, fetching,
  coding with `coding_rules.md`) on the September 2007 issues of the same five
  journals and compare with F&S (28/50 = 56%, 6/28 with 6-17 predictors, 80%
  interactions, 16/16 simplified, 2/28 full models). Keep outputs separate
  (`*_sept2007.csv`). Decide whether to code all empirical papers or sample
  10 per journal.

## Notes

- Downloaded papers live in `papers/` (gitignored); a copy is in
  `~/Dropbox/forstmeier_sim/papers`.
- Animal Behaviour (Elsevier) PDFs must be downloaded by hand; Elsevier
  supplements are on the public CDN
  (`ars.els-cdn.com/content/image/1-s2.0-<PII>-mmc1.<ext>`).
