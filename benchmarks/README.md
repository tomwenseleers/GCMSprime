# Reproduce the examples

- [Quantification with external standards](external-standards.R) simulates
  17 CDF files and checks recovered whole-extract masses with alkane ladders,
  relative response factors and pure standards. Run
  `Rscript benchmarks/external-standards.R` with GCMSprime, ncdf4 and openxlsx.
  [Errors for the four test amounts](results/external-standards.csv).

- [The two bundled CDF windows](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.html)
  include the fitting calls, timing protocol and downloadable spectra.
- [The full-chromatogram comparison](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html) uses 16 shared inputs, 10,000 scans, 550 channels and 1,000 true compounds. [Simulation, software settings and figures](../GCMSbenchmark/README.md).

- For the 150-scan window, `runGCMSprimeWindow()` in [NMFbenchmarks](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)
  uses an independent PSF standard. We ran GCMSprime 0.2.2 with four
  threads on [sample 002](results/window-single-gcmsprime.csv) and
  [all 16 injections](results/window-joint-gcmsprime.csv).
  [Paired peak areas](results/window-gcmsprime-occurrences.csv).

- [100-sample disk-backed benchmark with 5,000 generating compounds](rank5000/README.md).

- [Identification against 87 million ICICLE spectra](icicle-search/README.md)
  compares first-hit and top-five accuracy, calibration and elapsed search
  time for 1,000 experimental spectra with measured retention indices.

- Run `Rscript benchmarks/library_search_weights.R path/to/MoNA-export-GC-MS_Spectra.msp output`
  to compare spectral scores. The
  [run record](results/library_search_weighted_run.csv) identifies the MSP
  snapshot and thread budget. The
  [identification guide](https://tomwenseleers.github.io/GCMSprime/articles/identification-theory.html#accuracy-and-speed)
  reports the held-out accuracy and median search times.

- [Native input and search timing](benchmark_native.R) checks all 5.5 million
  nominal intensities and compares five eligible hits per query with an
  explicit RI subset. The [replicate timings](results/native-timings.csv)
  include each of the three runs.
- [Held-out retention indices](results/retention-direct.csv) and
  [phase transfer](results/retention-transfer.csv) use the released
  predictor. [Methylalkane errors](results/methylalkane-retention.csv)
  and [identification rates](results/methylalkane-holdouts.csv) use the
  original carbon-count folds. We re-scored these folds without refitting
  the models.
- [Beer fits](results/beer_current.csv), [timings](results/beer_timings.csv)
  and [reciprocal library matches](results/beer_reciprocal_validation.csv)
  come from the same joint analysis. The experimental data and the commercial
  library are not distributed.

[Batch summaries](results/batch-summary.csv) and [accepted local search moves](results/batch-search.csv)
cover the two simulations. The full runs used GCMSprime 0.2.1 with logconNMF 0.2.2,
autoSelect 0.1.2 and autoCluster 0.1.0. GCMSprime 0.2.2 requires the updated
fitting packages. The analysis code is unchanged. We used R 4.5.0 for the
16- and 100-sample benchmarks and repeated the 16-sample fit under R 4.6.2.
We retained the measured results for the other programs and the independent
library-search and retention-index benchmarks.

We also verified the release with GCMSprime 0.2.2 and GCMSbenchmark 0.1.14.
Running the 16-sample recipe from the Windows R 4.5 binary reproduced
all 8,000 assignments and peak areas. Re-scoring the saved 100-sample fit
reproduced all 50,000 matches. These checks are outside the timings.
