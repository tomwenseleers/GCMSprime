# `GCMSprime` Manuscript (*Analytical Chemistry*, ACS Publications)

Official ACS `achemso` LaTeX source, reproducible figure and Table-of-Contents (TOC) graphic script, benchmark CSV inputs, and compiled PDF for:

> **GCMSprime: High-Throughput Simultaneous Deconvolution, Automated Rank Recovery, and Retention-Index-Constrained Library Identification for Untargeted GC–MS**  
> Tom Wenseleers & Christophe Vanderaa (KU Leuven)

## Contents

- `GCMSprime.tex` — Complete *Analytical Chemistry* manuscript using `\documentclass[journal=ancham,manuscript=article]{achemso}` and `\setkeys{acs}{articletitle=true}`, including the ACS `tocentry` graphical abstract (`3.25 × 1.75 in`).
- `GCMSprime.bib` — ACS BibTeX reference database.
- `generate_figures.R` — Reproducible R script generating the ACS TOC graphic (`figures/toc_graphic.pdf`) and vector `cairo_pdf` figures (`figures/fig_real_gcms.pdf`, `figures/fig_sensitivity_and_mona.pdf`) from live `gcmsDeco()` fits, `data/`, the example results and the benchmark tables in `../GCMSbenchmark/inst/benchmarks/results/`.
- `data/` — Benchmark logs for sensitivity, stage times, the single-sample fits and MoNA validation.
- `figures/` — Vector PDF figures, TOC graphic, and 16-chromatogram comparison figures.
- `build.R` — One-command reproducible build script.
- `GCMSprime.pdf` — Compiled ACS manuscript PDF.

## Reproducing the results

Use the complete repository and run the commands below from `GCMSprime-paper/`.
We fitted both simulations with GCMSprime 0.2.3, logconNMF 0.2.3, autoSelect
0.1.3 and autoCluster 0.1.1 on Windows x64 under R 4.5.0. We also ran
the 16-sample example under R 4.6.2. See the [benchmark protocol](../benchmarks/README.md)
and [results](../benchmarks/results/batch-summary.csv). The figure script reads
the saved full-batch results and reruns the small examples.
## Building from source

```sh
# Regenerate figures + TOC graphic and compile GCMSprime.pdf
Rscript build.R --figures

# Recompile PDF only (using existing figures)
Rscript build.R
```
