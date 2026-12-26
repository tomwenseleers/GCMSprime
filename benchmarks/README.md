# Reproduce the examples

- [Quantification with external standards](external-standards.R) simulates
  17 CDF files and checks recovered whole-extract masses with alkane ladders,
  relative response factors and pure standards. Run
  `Rscript benchmarks/external-standards.R` with GCMSprime, ncdf4 and openxlsx.
  [Errors for the four test amounts](results/external-standards.csv).

- [The two bundled CDF windows](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.html)
  include the fitting calls, timing protocol and downloadable spectra.
- [The full-chromatogram comparison](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html) uses 16 shared inputs, 10,000 scans, 550 channels and 1,000 true compounds. [Simulation, software settings and figures](../GCMSbenchmark/README.md).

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

We used GCMSprime 0.2.1, logconNMF 0.2.1, autoSelect 0.1.1 and autoCluster 0.1.0 for this comparison.
The full 16-sample comparison uses R 4.5.0, with a separate run of GCMSprime
on R 4.6.2. The 100-sample run uses R 4.5.0.
