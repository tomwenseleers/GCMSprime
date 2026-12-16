# Reproducible build script for the GCMSprime Analytical Chemistry (ACS) manuscript.
# Run from GCMSprime-paper/:  Rscript build.R [--figures]

args <- commandArgs(trailingOnly = TRUE)
if ("--figures" %in% args || !file.exists("figures/toc_graphic.pdf")) {
  cat("Generating ACS TOC graphic and publication figures...\n")
  stopifnot(system2("Rscript", "generate_figures.R") == 0L)
}

tinytex_bin <- file.path(Sys.getenv("APPDATA"), "TinyTeX", "bin", "windows")
pdflatex <- file.path(tinytex_bin, "pdflatex.exe")
bibtex   <- file.path(tinytex_bin, "bibtex.exe")
if (!file.exists(pdflatex)) pdflatex <- "pdflatex"
if (!file.exists(bibtex))   bibtex   <- "bibtex"

run_step <- function(cmd, args) {
  status <- system2(cmd, args)
  if (!identical(status, 0L)) {
    stop(sprintf("Command failed (%d): %s %s", status, cmd, paste(args, collapse = " ")))
  }
}

run_step(pdflatex, c("-interaction=nonstopmode", "GCMSprime.tex"))
run_step(bibtex,   c("GCMSprime"))
run_step(pdflatex, c("-interaction=nonstopmode", "GCMSprime.tex"))
run_step(pdflatex, c("-interaction=nonstopmode", "GCMSprime.tex"))
cat("Successfully compiled GCMSprime.pdf\n")
