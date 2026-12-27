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
The full 16- and 100-sample fits used GCMSprime 0.2.1 with logconNMF 0.2.2,
autoSelect 0.1.2 and autoCluster 0.1.0 on Windows x64 with R 4.5.0.
GCMSprime 0.2.2 uses the same fitting code and requires the updated dependencies.
The two experimental windows were refitted with GCMSprime 0.2.2.
[Batch results](../benchmarks/results/batch-summary.csv) and [accepted local search moves](../benchmarks/results/batch-search.csv)
report both simulations and the additional 16-sample run on R 4.6.2. [Benchmark inputs and scripts](../benchmarks/README.md)
document the fits. The figure script uses saved cohort results and reruns
the small examples. It does not time the cohorts again.

We also verified the release with GCMSprime 0.2.2 and GCMSbenchmark 0.1.14.
Running the 16-sample recipe from the Windows R 4.5 binary reproduced
all 8,000 assignments and peak areas. Re-scoring the saved 100-sample fit
reproduced all 50,000 matches. These checks are outside the timings.

## Building from source

```sh
# Regenerate figures + TOC graphic and compile GCMSprime.pdf
Rscript build.R --figures

# Recompile PDF only (using existing figures)
Rscript build.R
```
