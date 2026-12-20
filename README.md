# GCMSprime: Scalable Automated GC–MS Deconvolution, Quantification and Spectral Library Search in R

<a href="https://tomwenseleers.github.io/GCMSprime/">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="GCMSprime/man/figures/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="GCMSprime/man/figures/logo-light.svg">
  <img src="GCMSprime/man/figures/logo.png" align="right" width="140" height="163" alt="GCMSprime hex logo showing resolved chromatographic peaks and their mass spectra">
</picture>
</a>

[Get started](https://tomwenseleers.github.io/GCMSprime/articles/get-started.html) · [Search ICICLE](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html) · [Documentation](https://tomwenseleers.github.io/GCMSprime/reference/index.html) · [Algorithm & theory](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.html)

A GC–MS run records mixtures of ions whenever compounds overlap in time.
GCMSprime separates these signals into elution profiles and full mass spectra,
then integrates each resolved compound. It accepts ANDI-MS CDF files and
writes an MSP library of the recovered spectra and an Excel quantification
table when requested. For a sample series, it aligns retention times and
shares spectra across related occurrences.

An alkane ladder can calibrate peak shapes and retention indices. Supplying a
spectral library adds ranked candidate matches, with the retention-index
agreement and the reference source recorded alongside each score.

**Search 87 million ICICLE in-silico predicted EI spectra in R.** With a measured DB-5
retention index, GCMSprime can rank candidate structures from the complete
ICICLE collection. Searching 1,000 experimental spectra took **9.53 seconds**
on a 16-thread Windows laptop with the index already cached. The correct
connectivity was among the first five hits for **853 of 1,000 compounds**,
rising to **888** after fitting a local ranking adjustment on separate standards.
[Try the offline example](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html) · [Identification benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification)

## Installation

### Windows x64 with R 4.5 or 4.6

**No Rtools required.** In a fresh R session, paste this block into the console. R selects the matching Windows binaries and installs the dependencies from CRAN.

```r
install.packages(
  c("L0glm", "logconNMF", "GCMSprime", "ncdf4", "openxlsx",
    "DBI", "RSQLite", "jsonlite"),
  repos = c("https://tomwenseleers.github.io/L0glm",
            "https://tomwenseleers.github.io/logconNMF",
            "https://tomwenseleers.github.io/GCMSprime",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(GCMSprime)
```

In later sessions, just run `library(GCMSprime)`.

If you already have the dependencies, you can also download GCMSprime 0.1.0.9025 for manual installation. Choose the ZIP that matches your R version.

[R 4.5.x ZIP](https://raw.githubusercontent.com/tomwenseleers/GCMSprime/master/docs/bin/windows/contrib/4.5/GCMSprime_0.1.0.9025.zip) · [R 4.6.x ZIP](https://raw.githubusercontent.com/tomwenseleers/GCMSprime/master/docs/bin/windows/contrib/4.6/GCMSprime_0.1.0.9025.zip)

### Building from source

GCMSprime links to SQLite. On Debian or Ubuntu install `libsqlite3-dev`.
On macOS the command line developer tools supply SQLite. On Windows the
precompiled ZIP above includes the search code and needs no separate
SQLite installation.

Use this option on macOS or Linux with the R build tools installed, or to compile the development version on Windows. Windows source builds require [Rtools](https://cran.r-project.org/bin/windows/Rtools/) (Rtools45 for R 4.5 and 4.6).

```r
install.packages(c("remotes", "ncdf4", "openxlsx", "DBI", "RSQLite", "jsonlite"))
remotes::install_github(c(
  "tomwenseleers/L0glm/L0glm",
  "tomwenseleers/logconNMF/logconNMF",
  "tomwenseleers/GCMSprime/GCMSprime"
))
```

The R package includes the conditional Poisson and quasi-Poisson solver. It fits the original ion counts with compiled C++ kernels and uses OpenMP when available. Solver selection is automatic for the requested noise model and memory settings.

## Identify compounds with ICICLE

Try the search with the 256 predictions included in the package. This
example uses six rounded ion intensities from 1,2-dichloroethane.

```r
library(GCMSprime)
s <- c("49"=34, "62"=100, "63"=24, "64"=32, "98"=38, "100"=24)
hits <- searchICICLE(s, ri=637, index=exampleICICLE())
hits$matches[, c("rank", "inchikey14", "smiles", "cosine", "delta_RI")]
```

For your own data, set up part 00 once (8.7 million predictions, about
24 GB including downloads). Use `setupICICLE(parts=0:9)` for all
87,260,988 predictions (about 230 GB).

```r
install.packages("hdf5r")
db <- setupICICLE()
```

In later sessions, reopen the index with `openICICLE()`. For a [batch
fitted with an alkane standard](https://tomwenseleers.github.io/GCMSprime/articles/get-started.html#fit-a-batch-of-chromatograms)
on a DB-5-type column, search the fitted object `fit` directly.

```r
db <- openICICLE()
fit <- annotateRI(fit, phase="DB5")
hits <- searchICICLE(fit, index=db)
head(subset(hits$matches, rank==1,
            select=c(compound, inchikey14, smiles, cosine, delta_RI)))
```

The same call searches a single chromatogram or a whole batch. A joint
fit supplies one spectrum per shared component. Independent standards
can calibrate the probability that the first hit is correct and optionally
adjust the ranking with `calibrateICICLE(..., rerank=TRUE)`.
[ICICLE tutorial and calibration](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html) · [Performance on measured spectra](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification)

## Automatic deconvolution for single samples

One call estimates the response shape, smooth background, compound profiles,
full mass spectra and integrated areas, then writes NIST-compatible MSP and
Excel reports. An alkane ladder can calibrate the PSF and retention indices.

```r
library(GCMSprime)
fit <- gcmsDeco("sample.cdf", "sample.msp", xlsx_file="sample.xlsx",
  alkanes_file="alkanes.cdf", precluster=32L)
plot(fit, type="lines", file="sample_traces.pdf")
plot(fit, type="heatmap", file="sample_heatmaps.pdf")
plot(fit, type="profiles", file="sample_profiles_spectra.pdf")
```

The compound table gives apex retention times, integrated areas and the
number of fitted ions. Use the trace and heatmap plots to inspect overlapping
peaks and residual structure, and use the profile and spectrum plots to
inspect individual components.

```r
head(fit$compounds[c("compound", "retention_time", "area", "n_ions")])
fit$seconds
spectra <- coef(fit, normalize="l1")  # unit-L1 spectra, shared 0.1% ion cutoff
```

The fit allows asymmetric and broad profiles under a hard log-concavity
constraint. The rank criterion selects the component set, and final
refinement uses every original mass channel.

For full chromatograms, Cholesky initialization automatically retries with
diagonally preconditioned conjugate gradients if it exceeds L0glm's workspace
budget. The switch is reported and retains the memory limit and selection
settings. To request the iterative solver directly, use:

```r
fit <- gcmsDeco("sample.cdf", "sample.msp", alkanes_file="alkanes.cdf",
  control=list(initial_solver=list(solver="eigen", method=3L, precond=1L)))
```

The `initial_solver` list accepts `L0glm::controlSolverGen()` arguments,
including `max.memory` in GiB. Set `initial_fallback=FALSE` in `control` to
require the chosen solver. These controls require GCMSprime and logconNMF
0.1.0.9003 or later.

For a sample series with limited RAM, the same controls apply to each sample.
Use one sample worker and disable observation caches to reduce concurrent
working memory while retaining coupled refinement:

```r
experiment <- gcmsDeco("chromatograms", output_dir="results", ncores=8L,
  control=list(initial_solver=list(solver="eigen", method=3L, precond=1L)),
  batch=list(workers=1L))
```

One worker constructs the sample dictionaries in sequence and can use up to eight native threads. The joint fit then uses disk-backed counts and means. Set `ncores=1L` for serial execution.

`max.memory` limits the solver's Gram/factor workspace, not total process RAM.
Each active PSF worker materializes one sample. Shared spectra, compact profiles and the current update blocks also use RAM.

### Six co-eluting hydrocarbons

The bundled cuticular-hydrocarbon window illustrates recovered elution profiles
and spectra. This short-window example uses a supplied PSF dictionary and a
constant background; individual compound shapes are then refined.

```r
data(gcmsData1, package="logconNMF")
writeGCMSCDF(gcmsData1, "GCMS_data1.cdf")
example_fit <- gcmsDeco("GCMS_data1.cdf", "GCMS_data1.msp",
  nwindows=1L, baseline_df=1L, precluster=7L, correlation="auto", ncores=8L,
  control=list(initial_relaxed=FALSE, fusion_passes=0L),
  psf_control=list(kernel_est=logconNMF::convKernel("gaussian", 65L,
    list(sigma=9)), maxiter=0L))
```

Among six-factor solutions with chemically plausible retention times, a
sensitivity grid over PSF widths and precluster counts selected this fit for
its combination of low GIC, accurate apex times, compact profiles and strong
enrichment of the compounds' diagnostic ions.

[![Grey ion traces, six resolved profiles and matching spectra for six co-eluting hydrocarbons](https://tomwenseleers.github.io/GCMSprime/reference/figures/gcms-data1-decomposition.png)](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.html#cuticular-hydrocarbons)

### Beer volatiles and a broad acid peak

A beer-headspace window contains a strongly asymmetric acid peak mixed with
narrower neighbours. Flexible log-concave profiles accommodate this shape while
the spectra use all 518 channels. The same workflow represents the broad acid
contribution as one log-concave profile among the narrower peaks. The
single-sample tutorial reports the measured CDF-to-MSP times and fit metrics.

[![Beer chromatogram with fitted compounds and the broad acid contribution](https://tomwenseleers.github.io/GCMSprime/reference/figures/gcms-data2-traces.png)](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.html#beer-volatiles-and-a-broad-acid-peak)

The [single-sample tutorial](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.html) includes both
datasets, fitted-signal heatmaps, profile/spectrum panels, timings and downloadable
MSP/PDF outputs. [GC/MS deconvolution: mathematical basis](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.html)
explains the progression from known PSFs to estimated and component-specific shapes.

## Automatic deconvolution for multiple samples

Point to a directory containing sample-group folders and a `standards/`
subdirectory with alkane calibrations. Acquisition timestamps determine run
order. The simultaneous model aligns compounds and shares their spectra while
retaining sample-specific profiles, backgrounds and areas.

```r
experiment <- gcmsDeco("chromatograms", output_dir="experiment_results",
  precluster=32L, batch=list(plots=TRUE))
experiment$samples
experiment$areas
```

Grouped PSF regressions divide the core budget between independent samples and native threads. The scheduler estimates how many regressions fit in available memory, including Windows commit headroom. The coupled fit stores the original counts and fitted means on disk. OpenMP workers update sample-specific profiles in local scan windows and update shared spectra in blocks of ion channels. Candidate rank changes are evaluated on the original ions. Gaussian, negative-binomial and Gamma models also read original-ion blocks from disk, using their own likelihoods.

## Benchmarks against other software

### Automatic rank recovery on full chromatograms

We simulated **16 full chromatograms** of **10,000 scans × 550 ion channels** (m/z 30–579), about 50 minutes per injection. Each of the **1,000 compounds** occurred in eight randomly chosen samples, giving **8,000 peaks** in total. Of these compounds, 990 had exponentially modified Gaussian (EMG) peaks and ten had shark-fin acid peaks. Both broadened with increasing concentration. The simulation included overdispersed counts, a smooth background, up to 2.93 seconds of retention drift and about 2% variation in scan spacing.

**GCMSprime recovered all 1,000 compounds at the correct shared rank and called all 8,000 peaks with zero false positives**, including all 80 acid peaks. Each fitted identity matched the same compound in all eight injections in which it occurred. On a 64 GB Windows laptop with eight physical cores and 16 logical processors, the fit took **26.79 seconds per sample** for the 88 million ion measurements and peaked at **7.17 GiB** of sampled process-tree working memory.

GCMSprime and GNPS/MSHub estimate rank by counting fitted spectral factors. GNPS/MSHub estimated 1,414, or 41.4% above the true rank. For MS-DIAL, mzmine and the windowed alsace workflow, the rank column counts aligned peak groups before library matching. A dash in the rank column denotes an unreported estimate.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | True compounds recovered / 1,000 | TP (sensitivity) | FP | FN | Acid TP / 80 | Median absolute area error, % [P25, P75] |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GCMSprime | 26.79 | **1,000 (exact)** | 1,000 | 8,000 (100%) | 0 | 0 | 80 / 80 | 0.095 [0.041, 0.197] |
| MS-DIAL | 13.39 | 1,199 (aligned groups) | 1,000 (989 aligned) | 7,728 (96.6%) | 2,168 | 272 | 77 / 80 | 11.87 [4.39, 23.22] |
| mzmine GC-EI (Wavelet) | 4.24 | 1,626 (aligned groups) | 1,000 | 7,570 (94.6%) | 832 | 430 | 66 / 80 | 3.59 [1.46, 9.56] |
| eRah | 25.94 | — | 1,000 | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 | 12.03 [5.62, 25.70] |
| AMDIS | 28.99 | — | 1,000 | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 | 20.74 [14.34, 33.82] |
| xcms + CAMERA (per sample) | 4.22 | — | 998 | 7,261 (90.8%) | 890 | 739 | 31 / 80 | 29.70 [23.15, 38.41] |
| xcms + CAMERA (multisample) | 9.78 | 4,167 (1,904 with calls) | 698 | 4,682 (58.5%) | 11,401 | 3,318 | 18 / 80 | 50.87 [40.10, 61.17] |
| MSHub | 15.05 | 1,414 | 928 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 | 15.42 [5.96, 35.47] |
| alsace (unimodal windowed MCR-ALS) | 182.63 | 1,506 (aligned groups) | 973 | 7,732 (96.7%) | 4,361 | 268 | 74 / 80 | 16.81 [12.81, 21.72] |

We obtained the same rank and the same 8,000 peak assignments under Windows R 4.5.0 and 4.6.2. The table uses the R 4.5.0 run. The repeat under R 4.6.2 took **27.32 seconds per sample**. [Compare both runs](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gcmsprime-r-versions.csv).

Ron Wehrens and colleagues’ **alsace** fits multiset multivariate curve resolution by alternating least squares (MCR-ALS). We fitted a shared nonnegative spectrum for each local component and a separate unimodal elution profile in each injection using `ALS::als(uniC = TRUE)`. We joined reciprocal spectral matches across neighbouring windows, allowing retention time to drift between injections. When two windows assigned an injection conflicting peak apices, we kept the higher fitted total-ion peak. [Benchmark recipe](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/alsace-windows.R)

A compound counts as recovered if it matched in at least one injection. Area errors are absolute percentage errors among correctly matched peaks. Brackets give their 25th and 75th percentiles.

#### Cross-sample compound grouping

We linked each reported group to every true compound with a correct reciprocal match in at least one injection (spectral cosine ≥0.70 within ±30 RI). A **one-to-one** pair means that all verified members of the group matched one compound and that compound appeared in no other group. The next column requires all eight true occurrences as well. A **split** counts one compound found in two or more groups. A **mixed group** contains verified peaks from two or more compounds. Unmatched peaks provide no evidence about group identity.

| Workflow | Reported groups | True compounds in groups | One-to-one | One-to-one, all 8 peaks | Split compounds | Mixed groups | Groups with no correct match |
| :-- | --: | --: | --: | --: | --: | --: | --: |
| GCMSprime | 1,000 | 1,000 | 1,000 | 1,000 | 0 | 0 | 0 |
| MS-DIAL | 1,199 | 989 | 453 | 335 | 151 | 288 | 390 |
| mzmine GC-EI (Wavelet) | 1,626 | 1,000 | 961 | 715 | 32 | 6 | 597 |
| GNPS/MSHub | 1,414 | 928 | 788 | 659 | 140 | 0 | 342 |
| xcms + CAMERA (multisample) | 4,167 | 698 | 564 | 393 | 59 | 56 | 3,453 |
| alsace (unimodal windowed MCR-ALS) | 1,506 | 973 | 907 | 895 | 56 | 5 | 467 |

The windowed alsace fit placed 907 true compounds in one-to-one groups, split 56 compounds across groups and produced five groups with verified matches to different compounds. MS-DIAL detected all 1,000 true compounds in individual injections, with 989 represented among the aligned groups. The per-sample CAMERA run returned 8,151 pseudospectra without cross-sample IDs. In multisample mode, CAMERA formed 4,167 native pseudospectra. Of those, 1,904 had at least four detected ions in one or more samples, and 714 had a correct compound match. The plots use the per-sample CAMERA result, which had the higher occurrence F1 (0.899 versus 0.389). [Group summary](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/group-recovery.csv) · [Individual groups and verified compounds](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/group-membership.csv)

Among GCMSprime’s 8,000 matched occurrences, the median absolute peak area error was **0.095% [0.041%, 0.197%]** and ordinary adjusted R² on the log₁₀ scale was **0.999983**.

[![Time per sample, sensitivity and precision for all eight programs](GCMSprime/man/figures/simulated-16-performance.png)](GCMSprime/man/figures/simulated-16-performance.png)

[![Estimated versus true total-ion areas across all eight programs](GCMSprime/man/figures/simulated-16-area-predictions.png)](GCMSprime/man/figures/simulated-16-area-predictions.png)

[![Reciprocal reference spectrum matches across the 16 chromatograms](GCMSprime/man/figures/simulated-16-spectral-violin.png)](GCMSprime/man/figures/simulated-16-spectral-violin.png)

[![Ion-support recovery across the eight programs](GCMSprime/man/figures/simulated-16-spectral-support.png)](GCMSprime/man/figures/simulated-16-spectral-support.png)

<span id="elution-profile-recovery"></span>

To compare whole elution profiles, we chose the EMG compound and the acid with the largest total simulated area in their respective classes before examining any fit. Solid curves show fitted profiles and dashed curves the simulated profiles, in total-ion intensity per scan. Colours run from low to high simulated area. Each compound occurred in eight samples and had zero true intensity in the other eight. The mean profile cosine includes all eight positive occurrences, with a missed peak scoring zero.

[![Recovered and simulated profiles for the selected EMG compound](GCMSprime/man/figures/simulated-16-regular-profiles.png)](GCMSprime/man/figures/simulated-16-regular-profiles.png)

[![Recovered and simulated profiles for the selected shark-fin acid](GCMSprime/man/figures/simulated-16-acid-profiles.png)](GCMSprime/man/figures/simulated-16-acid-profiles.png)

[Benchmark methods, scoring, timings and reproduction code](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html).

<span id="optimality-gap-to-ground-truth-initialised-solution"></span>

### Convergence behaviour

In a separate run on the same 16 chromatograms, the blind fit showed smooth, monotonic descent in the original-ion GIC over eight sweeps. Its final GIC differed by only **0.19%** from that of a second fit started at the true elution profiles and compound identities and run for the same eight sweeps. Both fits estimated spectra, areas, elution profiles and background from the observed counts.

[![Original-ion GIC over eight sweeps of the blind fit on 16 full chromatograms](GCMSprime/man/figures/full-benchmark-gic-gap.png)](GCMSprime/man/figures/full-benchmark-gic-gap.png)

[Block-level GIC trace](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-trace.csv) · [Final GIC values](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-gap.csv).

## Comparison with other software

Of the eight programs tested, GCMSprime obtained the highest sensitivity, the fewest false-positive calls and the most accurate peak areas. Across its 8,000 true positives, GCMSprime’s median absolute area error was **0.095% [0.041%, 0.197%]**. AMDIS recovered 7,878 peaks with an error of 20.74% [14.34%, 33.82%] and called 9,122 extra peaks. Among the other seven programs, mzmine GC-EI with the Wavelet resolver had the lowest median area error, 3.59% [1.46%, 9.56%], across its 7,570 true positives (adjusted R² = 0.961764).

GNPS/MSHub estimated **1,414 components** (41.4% above the true rank), missed 821 occurrences and made **12,184 false-positive peak calls**. MS-DIAL returned 1,199 aligned groups, 19.9% above the true rank. mzmine returned 1,626, or 62.6% above the true rank. In mzmine, 32 true compounds matched more than one group, and six groups matched different compounds across injections. Using the per-sample CAMERA result, the five workflows that deconvolved or grouped peaks per sample achieved **89.7–98.5% sensitivity** and made **832–9,122 false-positive calls** each. Even AMDIS, the closest on sensitivity, missed 122 peaks and made 9,122 false-positive calls. Peak widths, detection thresholds and ion-grouping settings are among the choices that affect these results. [Benchmark counts, scoring and settings](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#comparison-with-other-software)

### Matrix and tensor factorisation approaches

L0glm selects candidate peaks jointly across ions by fitting a grouped L₀ regression on a time-varying PSF dictionary as a sequence of convex adaptive-ridge subproblems. With peaks aligned across samples, logconNMF updates the active set of compounds and retains deletions, residual-supported additions and fusions of neighbouring features when they lower the GIC on the original ions.

Among the published tests of conventional NMF on noisy simulated data that we reviewed, the largest rank recovered exactly was **150**, which Squires et al. selected by minimum description length on a 1,000 × 2,000 matrix. [Squires et al., Figs. 1–2](https://doi.org/10.1162/NECO_a_00980)

Classical chromatographic MCR-ALS, PARAFAC and PARAFAC2 workflows usually fit candidate ranks chosen by the analyst and use diagnostics to assess them. In GC–MS it is common to fit short retention windows with roughly one to ten components each. [Bro & Kiers](https://doi.org/10.1002/cem.801) · [Johnsen et al.](https://doi.org/10.1016/j.chroma.2017.04.052) · [van Stokkum et al.](https://doi.org/10.1016/j.chemolab.2008.10.004)

PARADISe’s default upper rank is eight per retention window and can be increased. Our recovered rank of 1,000 across the full batch is 125 times that local default. [PARADISe protocol, `12.1](https://doi.org/10.17504/protocols.io.261ge5r3wg47/v1)

| Matrix or tensor method | How rank enters the fit | Limitation for these chromatograms |
|:--|:--|:--|
| **MCR-ALS, conventional GC–MS NMF and unimodal NMF** | The analyst supplies the component count, often after an exploratory analysis. | Nonnegativity allows multiple maxima within a profile. Unimodality rules those out but still allows irregular shoulders and tails. [Unimodal NMF](https://doi.org/10.1109/ICASSP39728.2021.9414631) · [MCR-ALS](https://doi.org/10.6028/jres.124.018) · [GC–MS NMF](https://doi.org/10.1016/j.talanta.2004.09.017) |
| **Simultaneous NMF** | A common factor links datasets at a specified rank. | Sharing spectra helps across samples. The basic factorisation leaves each compound’s elution shape unrestricted and supplies no chromatographic rule to choose between one broad peak and two neighbouring factors. [Lee et al.](https://doi.org/10.1371/journal.pone.0048238) |
| **Global parametric GC–MS analysis** | Candidate compound models are specified and fitted jointly. | The chosen peak family must describe the peaks in every sample. A good exponentially modified Gaussian model for a regular peak can leave a systematic residual at the sharp trailing edge of a shark-fin acid. [Van Stokkum et al.](https://doi.org/10.1016/j.chemolab.2008.10.004) |
| **PARAFAC and shifted PARAFAC** | Diagnostics such as core consistency compare specified ranks. | Standard trilinearity fixes each compound’s elution shape across samples up to amplitude. Allowing a retention shift moves the peak, while its width and asymmetry remain fixed. The simulated peaks broaden with concentration. [Core consistency](https://doi.org/10.1002/cem.801) · [Shifted factor models](https://three-mode.leidenuniv.nl/pdf/h/harshmanhonglundy2003i.pdf) |
| **Classical PARAFAC2 and PARADISe** | PARADISe compares candidate ranks within retention intervals. A later automated workflow also selects and evaluates models. | PARAFAC2 lets profiles move, but their cross-products after scaling must agree across samples. Differential broadening changes how much neighbouring peaks overlap and can violate that condition. Choosing an interval model also leaves the task of assigning unique compounds across the chromatogram. [Automated PARADISe](https://doi.org/10.1016/j.trac.2021.116451) · [PARADISe](https://doi.org/10.1016/j.chroma.2017.04.052) |
| **Flexible and fully constrained PARAFAC2** | Both cited formulations fit a specified number of components. | Flexible coupling relaxes the cross-product condition. AO-ADMM can impose sparsity, smoothness or nonnegativity on all modes. The analyst still specifies the rank and relevant regularisation settings in these least-squares fits. [Cohen and Bro](https://doi.org/10.1007/978-3-319-93764-9_9) · [Roald et al.](https://doi.org/10.1137/21M1450033) |
| **Shift-invariant trilinearity and PARAFAC2×N** | Both fit a chosen model order. | A shifted copy of a common peak cannot reproduce concentration-dependent broadening. PARAFAC2×N accommodates drift in multiple separation dimensions. Its coupling constraints still leave the number of compounds to be selected. [Shift-invariant trilinearity](https://doi.org/10.1002/cem.3501) · [PARAFAC2×N](https://doi.org/10.1016/j.aca.2023.340909) |

Ion-count variance in this simulation rises with the mean. Unweighted least squares assigns the same cost to an absolute residual at every intensity. Poisson MCR and KL-based NMF allow for signal-dependent variance. GCMSprime also estimates overdispersion, which determines how large a gain in fit must be to justify another profile or fragment ion. [Cichocki et al.](https://doi.org/10.1002/9780470747278) · [Lavoie et al.](https://doi.org/10.1016/j.chemolab.2016.02.006)

### Single-sample and multiset MCR window benchmarks

The same shark-fin acid illustrates what fitting related samples together can resolve. Given the interior rank, Tauler’s MCR-ALS 2.0 toolbox recovered all eight compounds in sample 002, but assigned 211% of the true area to its acid peak. The joint fit recovered all 120 interior occurrences across 16 samples with a median absolute area error of 1.99% [1.09%, 3.82%]. The calibrated GCMSprime fit selected 19 factors including neighbouring tails, recovered all 120 interior occurrences with zero unassigned calls, and gave a median absolute area error of 0.160% [0.078%, 0.408%]. The R interface also benchmarks nonnegative CANDECOMP/PARAFAC (CP), two names for the same decomposition, and flexible PARAFAC2. [Window results, figure and R examples](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#mcr-window)

### Commercial GC–MS software

The vendor guides reviewed here do not specify a preset objective for deciding whether a better fit to the original ion counts justifies another compound, a more complex profile or additional fragment ions. Users can set peak width, height, area and signal-to-noise thresholds in AnalyzerPro. In MassHunter, the correlation window affects how many neighbouring peaks are resolved. These choices can change the peak list. The nine commercial workflows reviewed have no published result on these 16 chromatograms against which to compare rank recovery, false calls or area accuracy. [Agilent MassHunter, p. 27](https://www.agilent.com/cs/library/usermanuals/public/G3335-90243_Unknowns_Analysis_Familiarization-en.pdf#page=27) · [SpectralWorks AnalyzerPro](https://spectralworks.com/2016/07/08/using-analyzerpro-in-the-metabolomics-workflow/) · [Commercial software comparison](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#commercial-gcms-deconvolution-software)

### 100-sample scalability benchmark

A separate 100-sample fit processed **550 million ion measurements** at the same average density of 500 peaks per chromatogram. It estimated **rank 5,003** for **5,000 generating compounds** and recovered **50,000 of 50,000 occurrences** with only one false positive. It took **80.15 seconds per sample** and peaked at **8.095 GiB**. [Simulation, code and measured results](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000)

## Spectral library search

Use `importlib()` for a single library or a mixture of measured and predicted
EI spectra. Combine file paths and download names in one vector. GCMSprime
caches the original spectral files for offline use. The recognized downloads
are `"MACE"`, `"MoNA"`, `"Golm"`, `"GCMS-ID"` and `"ICICLE"`.

```r
library(GCMSprime)
mace <- importlib("MACE")
lib <- importlib(c("MACE", "MoNA", "Golm", "GCMS-ID"),
                 gcmsid_sets = "NP-Atlas", golm_column = "VAR5",
                 db_file = "combined.sqlite")
# In later sessions
lib <- openLibrary("combined.sqlite")
libraryMetadata(lib, which = 1:3)
```

GCMSprime records the source file, original record number, identifiers and
experimental or predicted origin of each spectrum. A generic MSP export
without evidence of origin is labelled `unknown`. Each spectrum remains
searchable even when other sources contain the same compound.

| Library or export | Input | Reference |
| --- | --- | --- |
| NIST EI and OpenChrom exports | MSP text | [NIST SRD 1A](https://www.nist.gov/srd/nist-standard-reference-database-1a), [OpenChrom](https://www.openchrom.net/) |
| Golm and MoNA | Automatic download or GC-MS MSP text | [Golm Metabolome Database](http://gmd.mpimp-golm.mpg.de/download/), [MoNA](https://mona.fiehnlab.ucdavis.edu/downloads) |
| MACE Release 9 | `"MACE"` or local EI .mspec | [Schulz and Möllerke (2026)](https://doi.org/10.24355/dbbs.084-202608061011-0) |
| GCMS-ID predictions | Selected downloads or extracted CSV | [Paper](https://doi.org/10.1093/nar/gkae425), [downloads](https://gcms-id.ca/downloads) |
| ICICLE predictions | Selected or local HDF5 parts, optional `hdf5r` | [Lederbauer et al. (2026)](https://doi.org/10.1021/acs.analchem.6c06136), [Zenodo data](https://zenodo.org/records/22854374), [code](https://github.com/coleygroup/icicle) |
| GCMSprime methylalkanes | `"methylalkanes"` or [bundled MSP](https://raw.githubusercontent.com/tomwenseleers/GCMSprime/master/GCMSprime/inst/extdata/methylalkanes.msp) | Predicted EI spectra. Checked [PubChem RI annotations](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1) and phase-specific estimates |

For GCMS-ID the default is all five collections. Use `gcmsid_sets`
to restrict the download.

For routine DB-5 searches, [set up the reusable ICICLE index](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html).
Use the general importer below to inspect spectra, choose a subset of rows
or work with DB-1 or wax columns.

### Import ICICLE spectra with predicted retention indices

```r
install.packages("hdf5r")  # once
x <- importlib("ICICLE", icicle_parts = 0, icicle_rows = 1:1000, backend = "memory")
head(retentionIndices(x, phase = "DB5"))
table(libraryMetadata(x)$ri_status)
```

For each selected part, `importlib()` downloads the [spectra](https://doi.org/10.5281/zenodo.22854374)
and the [predicted retention indices](https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1)
and pairs them by their original row numbers. The GCMSprime PubChem v1 model
gave estimates for **DB1, DB5 and DBWAX for 86,872,053 of the 87,260,988
spectra (99.55%)**. No Python installation is needed to use these estimates.

The example imports the first 1,000 spectra. It caches the full part on first
use (about 10.5 GB plus 285 MB for the indices). Choose parts from 0 to 9.
Use `icicle_ri = FALSE` to skip the indices. See the [library guide](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html#select-icicle-predictions-for-download-or-local-import)
for offline import and prediction intervals.

### Search predicted methylalkane spectra offline

```r
branched <- importlib("methylalkanes")
idx <- retentionIndices(branched)
table(idx$phase_class, idx$origin)
```

The [bundled MSP](https://raw.githubusercontent.com/tomwenseleers/GCMSprime/master/GCMSprime/inst/extdata/methylalkanes.msp) contains 304 monomethylalkanes and
237 dimethylalkanes. All EI spectra are predicted. Each DB1 and DB5 index
is either an experimental [PubChem](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1) median or an in silico estimate
from a methylalkane model fitted to public indices. The 47 DBWAX values
are all experimental. Library import requires neither Python nor a network
connection.

### Predict retention indices from structures

```r
setupRI()     # once per user cache, only for structure-based prediction
p <- predictRI(smiles = c("CCCCCCCC", "CC(=O)C"), DB5 = c(800, NA))
p[, c("DB5_pred", "DB1_pred", "DB1_method", "DBWAX_pred")]
```

The optional CPU predictor accepts SMILES and InChIs. It uses an experimental
DB5 input for DB1 and DBWAX transfer when available. Otherwise it estimates
each phase directly from the structure. `setupRI()` uses Python 3.10–3.12,
installs NumPy and RDKit in a separate environment and caches the 72.3 MB
[model file](https://github.com/tomwenseleers/GCMSprime/releases/download/v0.1.0.9022/GCMSprime-PubChem-v1.npz). Prediction runs offline. See the
[prediction guide](https://tomwenseleers.github.io/GCMSprime/articles/retention-prediction.html)
for installation, validation and uncertainty.

### Add retention indices by molecular identity

```r
ri <- importRI()                     # all PubChem RI annotations
lib <- annotateLibraryRI(importlib("MACE"), ri, phase = "DB5")
table(retentionIndices(lib)$source)
```

`importRI(sdf = "observations.sdf", db_file = ri$path)` adds local
NIST-style observations to the same SQLite database. Local import does
not contact PubChem. Keep any database containing private measurements local.
The [library guide](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html)
explains phase selection, matching and repeated measurements.

Of the 803 MACE spectra, 424 supply 469 positive retention indices. Some entries
carry noncommercial licence labels. Inspect `libraryMetadata(mace)$license`
before reuse. Use
`search = list(ri_tolerance = Inf)` in `gcmsDeco()` to include references
without an index. The following example restricts candidates by DB5 index.

```r
lib <- importlib("library.msp", backend="sqlite", db_file="library.sqlite")
identified <- gcmsDeco("sample.cdf", "identified.msp",
  xlsx_file="identified.xlsx", alkanes_file="alkanes.cdf", library=lib,
  search=list(phase="DB5", ri_tolerance=30, n_matches=5,
              method=c("stein_scott", "hellinger")))
```

The compounds recovered from single- or multisample deconvolution can be
automatically annotated using **spectral match quality and retention index**.
Alkane-derived indices first restrict candidates to the selected column class
and tolerance; fast native search then ranks their spectra. Multisample
consensus IDs support a unique-compound list across the experiment, with
sample-specific RI evidence and full match provenance retained.

Stein–Scott, cosine/angular, Hellinger and symmetric probability/count
comparisons are available, with optional ion-rarity weighting. Excel and MSP
reports include the ranked matches and annotations. The
[library-import tutorial](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html) covers formats and
storage; [retention indices and library search](https://tomwenseleers.github.io/GCMSprime/articles/library-search.html)
shows single- and multisample identification. The
[identification theory](https://tomwenseleers.github.io/GCMSprime/articles/identification-theory.html) gives the formulas,
calibration and comparison benchmarks.


### Reference spectra with incomplete retention indices

`librarySearchEvidence(x, library, ri = ri, phase = "DBWAX", method = "cosine", distinct = TRUE, min_shared = 3)` returns a phase-constrained shortlist in `$phase` and an unrestricted spectral shortlist in `$spectral`. Each result records whether the chosen phase has a compatible index, an incompatible index, or a missing measurement. Queries outside the calibration range are flagged separately. Repeated records for the same chemical take one place in each shortlist.

An early hit can propose a component in a local refit. Use its measured donor spectrum and the original-ion observations in `logconNMF::refitCandidate()`, with the background and fitted neighbours in the offset. Search the refitted spectrum again to assess the proposed identity.

## Selected references

### Sparse deconvolution, noise models and log-concave peak shapes

- de Rooi J & Eilers P (2011). [Deconvolution of pulse trains with the L₀ penalty](https://doi.org/10.1016/j.aca.2011.05.030). *Analytica Chimica Acta* **705**, 218–226.
- Fan Y & Tang CY (2013). [Tuning parameter selection in high dimensional penalized likelihood](https://doi.org/10.1111/rssb.12001). *Journal of the Royal Statistical Society, Series B* **75**, 531–552.
- Frommlet F & Nuel G (2016). [An adaptive ridge procedure for L₀ regularization](https://doi.org/10.1371/journal.pone.0148620). *PLOS ONE* **11**, e0148620.
- Ipsen A (2015). [Derivation from first principles of the statistical distribution of the mass peak intensities of MS data](https://doi.org/10.1021/ac503554u). *Analytical Chemistry* **87**, 1726–1734.
- Saumard A & Wellner JA (2014). [Log-concavity and strong log-concavity: a review](https://doi.org/10.1214/14-SS107). *Statistics Surveys* **8**, 45–114.
- Wenseleers T, Lanzas L & Vanderaa C (2026). [L0glm](https://tomwenseleers.github.io/L0glm/). R package for L₀ and grouped L₀ variable selection in generalised linear models.

### Multivariate curve resolution, simultaneous NMF and rank selection

- Chennupati G et al. (2020). [Distributed non-negative matrix factorization with determination of the number of latent features](https://doi.org/10.1007/s11227-020-03181-6). *The Journal of Supercomputing* **76**, 7458–7488.
- de Juan A, Jaumot J & Tauler R (2014). [Multivariate curve resolution (MCR). Solving the mixture analysis problem](https://doi.org/10.1039/C4AY00571F). *Analytical Methods* **6**, 4964–4976.
- Fu Y, Matsushima S & Yamanishi K (2019). [Model selection for non-negative tensor factorization with minimum description length](https://doi.org/10.3390/e21070632). *Entropy* **21**, 632.
- Lee CM et al. (2012). [Simultaneous non-negative matrix factorization for multiple large scale gene expression datasets in toxicology](https://doi.org/10.1371/journal.pone.0048238). *PLOS ONE* **7**, e48238.
- Lee DD & Seung HS (1999). [Learning the parts of objects by non-negative matrix factorization](https://doi.org/10.1038/44565). *Nature* **401**, 788–791.
- Squires S, Prügel-Bennett A & Niranjan M (2017). [Rank selection in nonnegative matrix factorization using minimum description length](https://doi.org/10.1162/NECO_a_00980). *Neural Computation* **29**, 2164–2176.
- van Stokkum IHM, Mullen KM & Mihaleva VV (2009). [Global analysis of multiple gas chromatography–mass spectrometry (GC/MS) data sets: a method for resolution of co-eluting components with comparison to MCR-ALS](https://doi.org/10.1016/j.chemolab.2008.10.004). *Chemometrics and Intelligent Laboratory Systems* **95**, 150–163.
- Wenseleers T & Vanderaa C (2026). [logconNMF](https://tomwenseleers.github.io/logconNMF/). R package for simultaneous nonnegative matrix factorisation with log-concave profiles.

### Retention indices and mass spectral matching

- Kim S et al. (2012). [A method of finding optimal weight factors for compound identification in gas chromatography–mass spectrometry](https://doi.org/10.1093/bioinformatics/bts083). *Bioinformatics* **28**, 1158–1163.
- Stein SE & Scott DR (1994). [Optimization and testing of mass spectral library search algorithms for compound identification](https://doi.org/10.1016/1044-0305(94)87009-8). *Journal of the American Society for Mass Spectrometry* **5**, 859–866.
- van den Dool H & Kratz PD (1963). [A generalization of the retention index system including linear temperature programmed gas–liquid partition chromatography](https://doi.org/10.1016/S0021-9673(01)80947-X). *Journal of Chromatography* **11**, 463–471.

### Software in the full-chromatogram benchmark

- Aksenov AA et al. (2021). [Auto-deconvolution and molecular networking of gas chromatography–mass spectrometry data](https://doi.org/10.1038/s41587-020-0700-3). *Nature Biotechnology* **39**, 169–173. **GNPS/MSHub**.
- Domingo-Almenara X et al. (2016). [eRah: a computational tool integrating spectral deconvolution and alignment with quantification and identification of metabolites in GC/MS-based metabolomics](https://doi.org/10.1021/acs.analchem.6b02927). *Analytical Chemistry* **88**, 9821–9829. **eRah**.
- Kuhl C et al. (2012). [CAMERA: an integrated strategy for compound spectra extraction and annotation of liquid chromatography/mass spectrometry data sets](https://doi.org/10.1021/ac202450g). *Analytical Chemistry* **84**, 283–289. **CAMERA**.
- Schmid R et al. (2023). [Integrative analysis of multimodal mass spectrometry data in MZmine 3](https://doi.org/10.1038/s41587-023-01690-2). *Nature Biotechnology* **41**, 447–449. **mzmine**.
- Smith CA et al. (2006). [XCMS: processing mass spectrometry data for metabolite profiling using nonlinear peak alignment, matching, and identification](https://doi.org/10.1021/ac051437y). *Analytical Chemistry* **78**, 779–787. **xcms**.
- Stein SE (1999). [An integrated method for spectrum extraction and compound identification from gas chromatography/mass spectrometry data](https://doi.org/10.1016/S1044-0305(99)00047-1). *Journal of the American Society for Mass Spectrometry* **10**, 770–781. **AMDIS**.
- Tsugawa H et al. (2015). [MS-DIAL: data-independent MS/MS deconvolution for comprehensive metabolome analysis](https://doi.org/10.1038/nmeth.3393). *Nature Methods* **12**, 523–526. **MS-DIAL**.
- Wehrens R, Carvalho E & Fraser PD (2015). [Metabolite profiling in LC–DAD using multivariate curve resolution: the alsace package for R](https://doi.org/10.1007/s11306-014-0683-5). *Metabolomics* **11**, 143–154. **alsace**.

### Window benchmarks and related deconvolution methods

- Baccolo G et al. (2021). [From untargeted chemical profiling to peak tables – a fully automated AI driven approach to untargeted GC-MS](https://doi.org/10.1016/j.trac.2021.116451). *TrAC Trends in Analytical Chemistry* **145**, 116451. **Automated PARADISe**.
- Camp CH Jr (2019). [pyMCR: a Python library for multivariate curve resolution analysis with alternating regression](https://doi.org/10.6028/jres.124.018). *Journal of Research of NIST* **124**, 124018.
- Cohen JE & Bro R (2018). [Nonnegative PARAFAC2: a flexible coupling approach](https://doi.org/10.1007/978-3-319-93764-9_9). *Latent Variable Analysis and Signal Separation*, 89–98.
- Jaumot J, de Juan A & Tauler R (2015). [MCR-ALS GUI 2.0: new features and applications](https://doi.org/10.1016/j.chemolab.2014.10.003). *Chemometrics and Intelligent Laboratory Systems* **140**, 1–12. [MATLAB toolbox](https://doi.org/10.5281/zenodo.6334791).
- Johnsen LG et al. (2017). [Gas chromatography–mass spectrometry data processing made easy](https://doi.org/10.1016/j.chroma.2017.04.052). *Journal of Chromatography A* **1503**, 57–64. **PARADISe**.
- Lu H et al. (2008). [Comparative evaluation of software for deconvolution of metabolomics data based on GC-TOF-MS](https://doi.org/10.1016/j.trac.2007.11.004). *TrAC Trends in Analytical Chemistry* **27**, 215–227.
- Mullen KM (2022). [ALS: multivariate curve resolution alternating least squares (MCR-ALS)](https://doi.org/10.32614/CRAN.package.ALS). R package, version 0.0.7.
- Roald M et al. (2022). [An AO-ADMM approach to constraining PARAFAC2 on all modes](https://doi.org/10.1137/21M1450033). *SIAM Journal on Mathematics of Data Science* **4**, 1191–1222.

### Spectral libraries, retention databases and import tools

- Kim S et al. (2025). [PubChem 2025 update](https://doi.org/10.1093/nar/gkae1059). *Nucleic Acids Research* **53**, D1516–D1525. [PubChem retention indices](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1).
- Kopka J et al. (2005). [GMD@CSB.DB: the Golm Metabolome Database](https://doi.org/10.1093/bioinformatics/bti236). *Bioinformatics* **21**, 1635–1638.
- Lederbauer M, Wang R & Coley CW (2026). [Fragment-grounded neural simulation of electron ionization mass spectra at library scale](https://doi.org/10.1021/acs.analchem.6c06136). *Analytical Chemistry* **98**, 33302–33311. [ICICLE spectra](https://doi.org/10.5281/zenodo.22854374) · [GCMSprime predicted retention indices](https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1).
- MassBank of North America. [MoNA spectral repository](https://mona.fiehnlab.ucdavis.edu/). University of California, Davis. [Library downloads](https://mona.fiehnlab.ucdavis.edu/downloads).
- National Institute of Standards and Technology. [NIST/EPA/NIH Mass Spectral Library](https://www.nist.gov/srd/nist-standard-reference-database-1a). NIST Standard Reference Database 1A. [Gas chromatographic retention indices](https://webbook.nist.gov/chemistry/gc-ri/).
- Schulz S & Möllerke A (2022). [MACE – an open access data repository of mass spectra for chemical ecology](https://doi.org/10.1007/s10886-022-01364-4). *Journal of Chemical Ecology* **48**, 589–597. [MACE Release 9](https://doi.org/10.24355/dbbs.084-202608061011-0).
- Wakoli J et al. (2024). [GCMS-ID: a webserver for identifying compounds from gas chromatography mass spectrometry experiments](https://doi.org/10.1093/nar/gkae425). *Nucleic Acids Research* **52**, W381–W389. [Predicted spectra](https://gcms-id.ca/downloads).
- Wenig P & Odermatt J (2010). [OpenChrom: a cross-platform open source software for the mass spectrometric analysis of chromatographic data](https://doi.org/10.1186/1471-2105-11-405). *BMC Bioinformatics* **11**, 405. [OpenChrom](https://www.openchrom.net/).

## Citation

An article describing the methods implemented in GCMSprime is in preparation.
To cite the installed version, use `citation("GCMSprime")` in R. GitHub also
provides a citation under **Cite this repository**.

The [Authors and Citation page](https://tomwenseleers.github.io/GCMSprime/authors.html#citation) also provides the
citation in BibTeX format. Please also cite the methodological sources linked
in the help pages where relevant.

## Acknowledgements

OpenAI Codex, using GPT-6 Astra and GPT-6.1 Sol, was used to optimize and
refactor code and help draft the documentation. The key ideas and methodological
decisions are the authors' own, and the authors take full responsibility for the
work presented here.
