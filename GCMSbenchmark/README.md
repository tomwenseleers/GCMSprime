# GCMSbenchmark

Compare GC/MS deconvolution workflows on common ANDI-MS input files.
The package collects timings, component calls, spectra, total-ion area
equivalents and exported elution profiles. Native exports are retained.

## Installation

~~~r
remotes::install_github("tomwenseleers/GCMSprime", subdir="GCMSbenchmark")
library(GCMSbenchmark)
~~~

The [installation guide](INSTALL.md) covers all R packages, external engines
and platform requirements. AMDIS execution requires Windows.

## Matrix and tensor methods on a chromatographic window

Install the companion package to run R ALS, the MATLAB MCR-ALS 2.0 Toolbox,
nonnegative CANDECOMP/PARAFAC (CP) or flexible PARAFAC2. CANDECOMP and
PARAFAC name the same decomposition. Select these adapters explicitly by
name. The original seven established full-chromatogram workflows remain available through
`method = "all"`. [NMFbenchmarks installation and examples](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks)

~~~r
remotes::install_github("tomwenseleers/logconNMF", subdir = "NMFbenchmarks",
                        dependencies = TRUE)
NMFbenchmarks::installNMFtoolbox("MCR-ALS")  # once, if using MATLAB
cfg <- list(time_range = c(10.0, 10.5), rank = "parallel_cor", unimodal = TRUE)
result <- GCMSbenchmark(files, tempfile(), method = c("ALS", "MCR-ALS"),
                        control = list(ALS = cfg, `MCR-ALS` = cfg))
~~~

Use retention times in minutes for your own acquisition. Set a numeric
rank to reproduce an analyst's SVD or EFA choice. The summary records a
supplied count as `shared` and a data-estimated count as `estimated_rank`.
Each method directory contains its fitted factors as well as the standard
peak, spectrum and total-ion profile records.

## Benchmark on 16 full chromatograms

The full runs used GCMSprime 0.2.3, logconNMF 0.2.3, autoSelect 0.1.3
and autoCluster 0.1.1 with GCMSbenchmark 0.1.15.
The same input files and scoring rules apply to every workflow.
[Software versions](inst/benchmarks/results/versions.csv) · [Run order](inst/benchmarks/results/run-order.csv)

The standard supplies a time-varying PSF. The solver starts with
simultaneous fits to consecutive triplets using up to 32 ion groups.
It aligns peaks, refits spectra on all 550 channels, groups overlapping
candidates and refines all 16 samples together. The simulated rank and identities
are used only for scoring.

We simulated **16 full chromatograms** of **10,000 scans × 550 ion channels** (m/z 30–579), about 50 minutes per injection. Each of the **1,000 compounds** occurred in eight randomly chosen samples, giving **8,000 peaks** in total. Of these compounds, 990 had exponentially modified Gaussian (EMG) peaks and ten had shark-fin acid peaks. Both broadened with increasing concentration. The simulation included overdispersed counts, a smooth background, up to 2.93 seconds of retention drift and about 2% variation in scan spacing.

**GCMSprime recovered all 1,000 compounds at the correct shared rank and called all 8,000 peaks with zero false positives**, including all 80 acid peaks. Each fitted identity matched the same compound in all eight injections in which it occurred. On a 64 GB Windows laptop with eight physical cores and 16 logical processors, the fit took **10.64 seconds per sample** for the 88 million ion measurements and peaked at **6.70 GiB** of sampled process-tree working memory.

GCMSprime and GNPS/MSHub estimate rank by counting fitted spectral factors. GNPS/MSHub estimated 1,414, or 41.4% above the true rank. For MS-DIAL, mzmine and the windowed alsace workflow, the rank column counts aligned peak groups before library matching. A dash in the rank column denotes an unreported estimate.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | True compounds recovered / 1,000 | TP (sensitivity) | FP | FN | Acid TP / 80 | Median absolute area error, % [P25, P75] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GCMSprime | 10.64 | **1,000 (exact)** | 1,000 | 8,000 (100%) | 0 | 0 | 80 / 80 | 0.095 [0.043, 0.191] |
| MS-DIAL | 10.58 | 1,199 (aligned groups) | 1,000 (989 aligned) | 7,728 (96.6%) | 2,168 | 272 | 77 / 80 | 11.87 [4.39, 23.22] |
| mzmine GC-EI (Wavelet) | 5.59 | 1,626 (aligned groups) | 1,000 | 7,570 (94.6%) | 832 | 430 | 66 / 80 | 3.59 [1.46, 9.56] |
| eRah | 21.62 | — | 1,000 | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 | 12.03 [5.62, 25.70] |
| AMDIS | 22.59 | — | 1,000 | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 | 20.74 [14.34, 33.82] |
| xcms + CAMERA (per sample) | 3.51 | — | 998 | 7,261 (90.8%) | 890 | 739 | 31 / 80 | 29.70 [23.15, 38.41] |
| xcms + CAMERA (multisample) | 8.76 | 4,167 (1,904 with calls) | 698 | 4,682 (58.5%) | 11,401 | 3,318 | 18 / 80 | 50.87 [40.10, 61.17] |
| MSHub | 14.21 | 1,414 | 928 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 | 15.42 [5.96, 35.47] |
| alsace (unimodal windowed MCR-ALS) | 188.85 | 1,506 (aligned groups) | 973 | 7,732 (96.7%) | 4,361 | 268 | 74 / 80 | 16.81 [12.81, 21.72] |

We obtained the same rank and the same 8,000 peak assignments under Windows R 4.5.0 and 4.6.2. The table uses the R 4.5.0 run. The repeat under R 4.6.2 took **14.65 seconds per sample**. [Compare both runs](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gcmsprime-r-versions.csv).

Ron Wehrens and colleagues’ **alsace** fits multiset multivariate curve resolution by alternating least squares (MCR-ALS). We fitted a shared nonnegative spectrum for each local component and a separate unimodal elution profile in each injection using `ALS::als(uniC = TRUE)`. We joined reciprocal spectral matches across neighbouring windows, allowing retention time to drift between injections. When two windows assigned an injection conflicting peak apices, we kept the higher fitted total-ion peak. [Benchmark recipe](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/alsace-windows.R)

A compound counts as recovered if it matched in at least one injection. Area errors are absolute percentage errors among correctly matched peaks. Brackets give their 25th and 75th percentiles.

### Cross-sample compound grouping

We linked each reported group to every true compound with a correct reciprocal match in at least one injection (spectral cosine ≥0.70 within ±30 RI). A **one-to-one** pair means that all verified members of the group matched one compound and that compound appeared in no other group. The next column requires all eight true occurrences as well. A **split** counts one compound found in two or more groups. A **mixed group** contains verified peaks from two or more compounds. Unmatched peaks provide no evidence about group identity.

| Workflow | Reported groups | True compounds in groups | One-to-one | One-to-one, all 8 peaks | Split compounds | Mixed groups | Groups with no correct match |
| :-- | --: | --: | --: | --: | --: | --: | --: |
| GCMSprime | 1,000 | 1,000 | 1,000 | 1,000 | 0 | 0 | 0 |
| MS-DIAL | 1,199 | 989 | 453 | 335 | 151 | 288 | 390 |
| mzmine GC-EI (Wavelet) | 1,626 | 1,000 | 961 | 715 | 32 | 6 | 597 |
| GNPS/MSHub | 1,414 | 928 | 788 | 659 | 140 | 0 | 342 |
| xcms + CAMERA (multisample) | 4,167 | 698 | 564 | 393 | 59 | 56 | 3,453 |
| alsace (unimodal windowed MCR-ALS) | 1,506 | 973 | 907 | 895 | 56 | 5 | 467 |

The windowed alsace fit placed 907 true compounds in one-to-one groups, split 56 compounds and mixed different compounds in 5 groups. MS-DIAL detected 1,000 true compounds in individual injections, with 989 represented in aligned groups. In separate runs CAMERA returned 8,151 pseudospectra without cross-sample IDs. In multisample mode it formed 4,167 pseudospectra, of which 1,904 had four or more detected ions in at least one sample and 714 matched a true compound. The plots use the per-sample CAMERA result, which had the higher occurrence F1 (0.899 versus 0.389). [Group summary](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/group-recovery.csv) · [Individual groups and verified compounds](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/group-membership.csv)

Each recovered spectrum competes against all 1,000 references, including compounds absent from that sample. A true positive requires a reciprocal best match with spectral cosine ≥0.70, within ±30 simulated RI units, to a compound present in that sample. The score allows one credit per sample and reference. Extra calls, including duplicates, count as false positives. Sensitivity uses all 8,000 occurrences as its denominator. Acid recovery uses all 80.

Each program was timed in isolation, on the same 64 GB Windows laptop with eight physical cores and 16 logical processors. Seconds per sample means wall time divided by 16 for the whole batch. The comparison includes any required input conversion or staging and the program’s native analysis. GCMSprime’s time includes reading and fitting an independent PSF standard, the coupled fit and native results export. Simulation, common-format result extraction and accuracy scoring are outside the timed comparison. One run per configuration gives a descriptive timing for these files and this machine.

The optional alsace run uses alsace 1.30.0, ALS 0.0.7, ptw and NMFbenchmarks for the local rank test. The archived alsace version can be installed with `remotes::install_github("bioc/alsace@d0e09b283da2b4869d5d6e6801399676246bc5bc")`. [alsace source](https://github.com/bioc/alsace/tree/d0e09b283da2b4869d5d6e6801399676246bc5bc) · [NMFbenchmarks](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks)

Install the programs and set their local executable paths in the named list `control`. The included R recipe generates the common CDFs and their scoring key, fits the programs sequentially, then scores the saved fits. [Engine setup and control list](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/INSTALL.md).

```r
bench <- system.file("benchmarks", package = "GCMSbenchmark", mustWork = TRUE)
source(file.path(bench, "simulated-16.R"))
directory <- "full-chromatograms"
prepareFullBenchmark(directory)
methods <- c("GCMSprime", "MS-DIAL", "mzmine", "MSHub", "AMDIS", "xcms+CAMERA", "eRah",
             "xcms+CAMERA-multisample", "alsace")
for (m in methods) fitFullBenchmark(directory, m, control[[m]], ncores = 16L)
for (m in methods) scoreFullBenchmark(directory, m)
collectFullBenchmark(directory, methods, file.path(directory, "results"))
source(file.path(bench, "plot-simulated-16.R"))
plotBenchmark16(file.path(directory, "results"), file.path(directory, "figures"))
```

[CDF checksums](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/inputs.csv) · [Reference spectra](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/reference-library.rds) · [Occurrence and area matrices](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/settings.rds) · [Summary and timing components](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/benchmark.csv) · [Matched peaks](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/matches.csv) · [Per-acid recovery](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/acid-by-compound.csv) · [Recovery by abundance quartile](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/sensitivity-by-area.csv) · [Software versions](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/versions.csv) · [Serial run log](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/run-order.csv). The numerical input hashes cover scan times, masses and intensities. The whole-file hashes also include the CDF export timestamp.

[All figures](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html).

## Engine setup

| Method | Requirements and controls |
| --- | --- |
| `GCMSprime` | Install GCMSprime and logconNMF. Pass `gcmsDeco()` options such as `precluster`, `baseline_df` and `psf_control` through `...`. |
| `MS-DIAL` | Set `control[["MS-DIAL"]]` to a list with `exe` and optionally `powershell` (PowerShell 7 worked with the Windows console distribution), `method_file` or named `parameters`. The default input is mzML. For direct CDF use `format = "cdf"` and add the official NetCDF runtime through `netcdf` if needed. |
| `mzmine` | Set `control$mzmine$exe` to `mzmine_console.exe` and `user_file` to the existing machine-bound `.mzuser4` file when the CLI requires it. The full-range mzmine batch uses the authors’ Wavelet settings and the native GC aligner. It exports a batch quantification table and individual MSP and MGF spectra with shared group IDs. Supply a different `.mzbatch` with `batch`. |
| `eRah` | Install eRah and optionally future for multiple samples. Use `control$eRah$deconvolution` and `control$eRah$alignment` to set the arguments to `setDecPar()` and `setAlPar()`. |
| `AMDIS` | On Windows, set `control$AMDIS$exe` to `AMDIS_32.exe`. The adapter stages mzXML and runs serially. To rescore existing files, supply one `.ELU` in `control$AMDIS$elu` for each CDF in the same order. |
| `xcms+CAMERA` | Install both Bioconductor packages. xcms detects ion peaks with a matched filter and CAMERA groups them within each sample by coelution and EIC correlation. It returns summed ion integrals, pseudospectra, and representative-ion traces. Use `control[["xcms+CAMERA"]]` to set `detection` (for example `fwhm` in seconds or `snthresh`), `fwhm_grouping` (arguments to `CAMERA::groupFWHM()`), `grouping` (arguments to `CAMERA::groupCorr()`, or `FALSE` for FWHM grouping alone), or `min_ions` (default 3). |
| `MSHub` | For a batch of at least 10 samples, set `control$MSHub$exe` to Python and `source` to the standalone [MSHub repository](https://bitbucket.org/iAnalytica/mshub_process/src/master/). The runtime needs NumPy, SciPy, h5py, scikit-learn and netCDF4. An optional `pythonpath` selects an isolated dependency directory. |

After timing, the GCMSprime run writes `initial-selection.csv` with the
candidate counts and background check for each sample, and `moves.csv`
with the accepted search moves. [Sample-level diagnostics](../benchmarks/results/batch-initial-selection.csv) · [Local search](../benchmarks/results/batch-search.csv)

## Full-benchmark GIC diagnostic

After generating the 16 files with `prepareFullBenchmark(directory)`, use a separate output directory to record the ordinary fit and the fit initialised from the generating profiles. The reference fit continues for at least as many profile and spectral sweeps as the blind fit, even if it reaches the usual stopping tolerance sooner.

```r
source(file.path(bench, "full-gic.R"))
gap <- runFullBenchmarkGIC(directory, file.path(directory, "diagnostic"), ncores = 16L)
plotFullBenchmarkGIC(gap$trace, file.path(directory, "diagnostic", "full-benchmark-gic-gap.png"))
```

On the 16 chromatograms the original-ion GIC fell monotonically from
53,701,161 to 32,409,390 in 13 sweeps. The absolute difference from a fit
initialised with the true profiles after the same number of sweeps was 0.73%.
[Trace](inst/benchmarks/results/gic-trace.csv) · [Final values](inst/benchmarks/results/gic-gap.csv)

## Supply simulation truth

Each truth record contains `id`, `apex` in minutes, `area` in integrated
counts and a logical `acid` indicator. Supply `H` with scans as rows,
`P` with compounds as rows, and the original `time` and `mass` grids.
Key the records by input-file basename without its extension.

The default `matching="assignment"` maximizes the number of one-to-one
matches within `rt_tolerance` and above `min_cosine`, then total cosine.
For RI-constrained reciprocal scoring, use `matching="reciprocal"` and
`ri_tolerance=30`. Supply a full `reference` library with `id`, `P`, `mass`
and `ri`, plus an increasing `time`/`ri` calibration data frame as
`ri_calibration` in each truth record. Aligned outputs also need
`reference_ri_calibration`. The benchmark retains every call's best
eligible library hit and reciprocal flag in `identifications`.

Profile cosine compares shapes on the original time grid. Ordinary adjusted R² comes from a least-squares regression on the positive matched log₁₀ areas. The field `area_pairs` gives the number of pairs. Duplicate calls are not summed into a matched area.
The summary reports their count alongside total false positives.
