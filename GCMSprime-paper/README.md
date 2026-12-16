# `GCMSprime` Manuscript (*Analytical Chemistry*, ACS Publications)

Official ACS `achemso` LaTeX source, reproducible figure and Table-of-Contents (TOC) graphic script, benchmark CSV inputs, and compiled PDF for:

> **GCMSprime: High-Throughput Simultaneous Deconvolution, Automated Rank Recovery, and Retention-Index-Constrained Library Identification for Untargeted GC–MS**  
> Tom Wenseleers & Christophe Vanderaa (KU Leuven)

## Contents

- `GCMSprime.tex` — Complete *Analytical Chemistry* manuscript using `\documentclass[journal=ancham,manuscript=article]{achemso}` and `\setkeys{acs}{articletitle=true}`, including the ACS `tocentry` graphical abstract (`3.25 × 1.75 in`).
- `GCMSprime.bib` — ACS BibTeX reference database.
- `generate_figures.R` — Reproducible R script generating the ACS TOC graphic (`figures/toc_graphic.pdf`) and vector `cairo_pdf` figures (`figures/fig_real_gcms.pdf`, `figures/fig_sensitivity_and_mona.pdf`) from live `gcmsDeco()` fits and `data/`.
- `data/` — Self-contained benchmark CSV logs (`sensitivity-by-area.csv`, `gcmsprime-stages.csv`, `library_search_weighted_timing.csv`).
- `figures/` — Vector PDF figures, TOC graphic, and 8-platform 16-chromatogram benchmark figures.
- `build.R` — One-command reproducible build script.
- `GCMSprime.pdf` — Compiled ACS manuscript PDF.

## Building from Source

```r
# Regenerate figures + TOC graphic and compile GCMSprime.pdf
Rscript build.R --figures

# Recompile PDF only (using existing figures)
Rscript build.R
```
