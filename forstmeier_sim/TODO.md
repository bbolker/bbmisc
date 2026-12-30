# TODO

- [ ] finish writing up simulation results and conclusions
- [ ] human check of lit review
- [ ] lit review writeup
- [ ] Eventually make TikZ versions of the figures (using the
      `tikzDevice` package)

## probably not

- [ ] Consider adding Benjamini-Hochberg and/or Benjamini-Yekutieli
      as additional *correction methods* in `screen_criteria()`, parallel to
      Holm/Dunn-Sidak/max-$t$ (same "any significant after correction" outcome,
      just a different, weaker guarantee). BY is the closer analogue to Holm
      (valid under arbitrary dependence); BH is the more commonly used default
      but formally needs independence/PRDS.
