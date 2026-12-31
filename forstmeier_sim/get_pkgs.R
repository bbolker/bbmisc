## Install any missing packages needed by the simulation pipeline, the
## manuscript and the literature-review report.
##
## Also needed, outside R: the Quarto CLI, and pdflatex (for the TikZ figures
## and the PDF manuscript).

pkgs <- c(
  ## pipeline and reports
  "targets", "here", "knitr", "pander", "rmarkdown", "quarto",
  ## simulation
  "broom", "mvtnorm", "future", "furrr", "RhpcBLASctl",
  ## data manipulation
  "dplyr", "tidyr", "purrr", "tibble",
  ## figures
  "ggplot2", "patchwork", "scales", "tikzDevice"
)

missing_pkgs <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  install.packages(missing_pkgs)
} else {
  message("all required packages are installed")
}

if (!nzchar(Sys.which("pdflatex"))) warning("pdflatex not found on the PATH")
if (!nzchar(Sys.which("quarto"))) warning("quarto not found on the PATH")
