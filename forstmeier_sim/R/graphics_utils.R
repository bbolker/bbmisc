
## extend = TRUE (the default) brackets the data range with one candidate
## break just below lo and just above hi (when available), rather than
## only ever showing breaks strictly inside [lo, hi]. Without it, a data
## range whose endpoint falls between two candidates (e.g. 0.02, between
## the 0.01 and 0.05 candidates) shows no break near that endpoint at all,
## leaving a visible gap between the nearest labelled gridline and the
## actual edge of the (expanded) panel. Pass extend = FALSE to restore the
## strictly-inside-range behaviour.
logit_breaks <- function(n = 6, extend = TRUE) {
  function(x) {
    rng <- range(x[is.finite(x) & x > 0 & x < 1])
    lo <- rng[1]; hi <- rng[2]
    k <- 1:10
    decades <- 10^-k              # .1 .01 .001 ...
    halves  <- 5 * 10^-k          # .5 .05 .005 ...
    lower <- sort(unique(c(decades, halves)))
    lower <- lower[lower <= 0.5]
    full  <- sort(unique(c(lower, 1 - lower)))
    keep <- full[full >= lo & full <= hi]
    if (extend) {
      ## Denser 1-9 x 10^-k grid, used only to find the closest bracketing
      ## candidate just outside [lo, hi]. The sparser decades/halves grid
      ## used for in-range breaks can leave a big gap between candidates
      ## (e.g. nothing between 0.1 and 0.5) that the panel's default
      ## expansion isn't wide enough to actually reach, silently clipping
      ## the bracket break rather than showing it.
      dense <- sort(unique(as.vector(outer(1:9, 10^-k))))
      dense <- dense[dense <= 0.5]
      dense <- sort(unique(c(dense, 1 - dense)))
      below <- dense[dense < lo]
      above <- dense[dense > hi]
      if (length(below) > 0) keep <- c(max(below), keep)
      if (length(above) > 0) keep <- c(keep, min(above))
    }
    if (length(keep) > n) {
      decade_pts <- sort(unique(c(decades, 1 - decades)))
      thinner <- keep[keep %in% decade_pts | keep == 0.5]
      if (length(thinner) >= 3) keep <- thinner
    }
    if (length(keep) < 3) {          # range too tight around 0.5
      keep <- scales::extended_breaks(n = n)(c(lo, hi))
      keep <- keep[keep > 0 & keep < 1]
    }
    keep
  }
}

## A logit-scaled y scale for the range of `values` (e.g. a data frame's
## ci_lo/ci_hi columns, or just its proportion column), with breaks from
## logit_breaks() and -- critically -- the scale's own `limits` explicitly
## widened to include them. Just passing `breaks = logit_breaks()` to
## scale_y_continuous() is not enough for extend = TRUE's bracket
## candidates to actually render: ggplot2 censors any break lying outside
## a continuous scale's data-derived limits to NA regardless of what the
## breaks function returns, no matter how much panel expansion padding
## surrounds it. Computing the breaks eagerly here, from the actual data,
## lets the limits be widened to match before the scale is even built.
scale_y_logit <- function(values, n = 6, extend = TRUE, ...) {
  rng <- range(values[is.finite(values) & values > 0 & values < 1])
  brks <- logit_breaks(n = n, extend = extend)(rng)
  ggplot2::scale_y_continuous(trans = "logit", breaks = brks,
                               limits = range(c(rng, brks)), ...)
}

## Okabe-Ito palette, excluding black and yellow
okabe_ito <- c("#E69F00","#56B4E9","#009E73","#0072B2","#D55E00","#CC79A7")

scale_colour_okabeito <- function(...) ggplot2::scale_colour_manual(values = okabe_ito, ...)
scale_fill_okabeito   <- function(...) ggplot2::scale_fill_manual(values = okabe_ito, ...)
scale_color_okabeito  <- scale_colour_okabeito

## Log10 scale for the raw variable x (e.g. R0), positioning points on
## log10(x - offset) so values near `offset` (e.g. R0 near 1) are spread out,
## with breaks chosen by the base-R log-tick algorithm on the shifted values
## and labelled in the original (unshifted) units, e.g. 1.01, 1.05, 1.1, ...
trans_log10_shifted <- function(offset = 1) {
  scales::trans_new(
    paste0("log10 (x - ", offset, ")"),
    transform = function(x) log10(x - offset),
    inverse   = function(x) offset + 10^x)
}

scale_x_log10_shifted <- function(offset = 1, n = 10, ...) {
  ggplot2::scale_x_continuous(
    trans = trans_log10_shifted(offset),
    breaks = function(lims) offset + axisTicks(log10(range(lims) - offset), log = TRUE, n = n),
    labels = function(b) format(b, trim = TRUE, drop0trailing = TRUE),
    ...)
}

scale_y_log10_shifted <- function(offset = 1, n = 10, ...) {
  ggplot2::scale_y_continuous(
    trans = trans_log10_shifted(offset),
    breaks = function(lims) offset + axisTicks(log10(range(lims) - offset), log = TRUE, n = n),
    labels = function(b) format(b, trim = TRUE, drop0trailing = TRUE),
    ...)
}

## Tick labels for the number of covariates m, with the number of tested
## coefficients k = m + choose(m, 2) for all-two-way-interaction models
## below in parentheses. The first tick spells out the notation
## ("m=1\n(k=1)"); the rest are "m\n(k)". For main-effects-only models
## k = m, which is why the axis title qualifies the bracketed number.
m_k_labels <- function(breaks) {
  k <- choose(breaks, 2) + breaks
  labs <- sprintf("%d\n(%d)", breaks, k)
  labs[1] <- sprintf("m=%d\n(k=%d)", breaks[1], k[1])
  labs
}

## x-axis scale for m with k folded into the tick labels (see m_k_labels()).
## Specific to forstmeier_sim, not part of the shared plague_virulence
## original this file was copied from. The extra x padding keeps the wide
## first/last tick labels of adjacent facets from running together when
## panel spacing is zero.
m_k_scale_x <- function(breaks = 1:6, expand_add = 0.4) {
  ggplot2::scale_x_continuous(
    name = "Number of covariates\n(# coefficients for interaction models)",
    breaks = breaks,
    expand = ggplot2::expansion(add = expand_add),
    labels = m_k_labels(breaks)
  )
}


## -- saving figures as PNG (for HTML) and TikZ-typeset PDF (for LaTeX) --

## Rewrite a plot label as LaTeX source
tex_label <- function(x) {
  x <- gsub("#", "\\#", x, fixed = TRUE)
  x <- gsub("max-t", "max-$t$", x, fixed = TRUE)
  ## symbols in math italic: "m=1", "(k=1)", "N = 30", "N", "multcomp k"
  x <- gsub("\\b([mk])=([0-9]+)", "$\\1=\\2$", x)
  x <- gsub("^N = ([0-9]+)$", "$N = \\1$", x)
  x <- gsub("^N$", "$N$", x)
  x <- gsub("^multcomp k$", "multcomp $k$", x)
  gsub("\u2212", "$-$", x, fixed = TRUE)
}

## A copy of `plot` with tex_label() applied to its axis titles, legend titles,
## character tick labels and facet strips. This has to happen before the plot is converted to grobs:
## TeX measures labels during layout, and fails on an unescaped "#".
tex_plot <- function(plot) {
  fix <- function(x) if (is.character(x)) tex_label(x) else x
  plot$labels[] <- lapply(plot$labels, fix)
  ## scales are reference objects, so copy them before changing their names
  plot$scales <- plot$scales$clone()
  for (s in plot$scales$scales) {
    s$name <- fix(s$name)
    if (is.character(s$labels)) s$labels <- fix(s$labels)
  }
  labeller <- plot$facet$params$labeller
  if (!is.null(labeller)) {
    ## a child object; `parent` must be forced, or reassigning plot$facet makes
    ## the child its own parent (stack overflow)
    child <- function(parent) {
      force(parent)
      ggplot2::ggproto(NULL, parent)
    }
    facet <- child(plot$facet)
    facet$params$labeller <- function(labels) lapply(labeller(labels), tex_label)
    plot$facet <- facet
  }
  plot
}

## Writes png_path and a PDF with the same stem, typeset by pdflatex via
## tikzDevice. The PDF's physical size is `tex_scale` times the PNG's, so
## that its text stays legible when scaled down to the width of a page.
save_fig <- function(plot, png_path, width, height, dpi = 150, tex_scale = 0.75) {
  ggplot2::ggsave(png_path, plot, width = width, height = height, dpi = dpi)

  tex_dir <- tempfile("tikz")
  dir.create(tex_dir)
  on.exit(unlink(tex_dir, recursive = TRUE))
  tex <- file.path(tex_dir, sub("\\.png$", ".tex", basename(png_path)))

  tikzDevice::tikz(tex, width = width * tex_scale, height = height * tex_scale,
                   standAlone = TRUE, sanitize = FALSE)
  print(tex_plot(plot))
  grDevices::dev.off()

  status <- system2("pdflatex", c("-interaction=nonstopmode", "-halt-on-error",
                                  "-output-directory", shQuote(tex_dir), shQuote(tex)),
                    stdout = FALSE)
  if (status != 0) stop("pdflatex failed for ", basename(tex))
  file.copy(sub("\\.tex$", ".pdf", tex), sub("\\.png$", ".pdf", png_path), overwrite = TRUE)
  invisible(png_path)
}
