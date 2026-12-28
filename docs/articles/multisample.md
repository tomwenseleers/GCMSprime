# GC/MS deconvolution for large multi-sample batches

Point
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
to an experiment directory to fit shared compound spectra and a separate
log-concave elution profile for each occurrence. It returns an area
table for all injections and a consensus spectral library. Each
chromatogram keeps its own scan times, calibration and background.

For a first analysis, start with a folder of CDF files and an alkane
standard. The
[16-sample](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#sixteen-simulated-chromatograms)
and
[100-sample](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#scalability)
benchmarks give run times, memory use and recovery of known compounds.

## Set up and fit an experiment

``` text
chromatograms/
  standards/
    alkanes.cdf
  beer1/
    injection001.cdf
    injection002.cdf
  beer2/
    injection003.cdf
```

``` r

library(GCMSprime)

experiment <- gcmsDeco("chromatograms", output_dir="beer_results",
  family=quasipoisson("identity"), precluster=32L,
  batch=list(plots=TRUE))

experiment$samples
experiment$areas
coef(experiment, normalize="l1")
GIC(experiment)
plot(experiment, sample=1L, type="lines", file="sample1_traces.pdf")
```

Keep alkane ladders in `standards/`. Put pure compound standards in
`standards/pure/` so the program excludes them from both the analytical
samples and the automatic choice of a ladder. The result lists their
paths in `experiment$standards` and `experiment$pure_standards`,
respectively. For concentration series, see [quantification with
external
standards](https://tomwenseleers.github.io/GCMSprime/articles/quantification.md).
Analytical samples are sorted using their acquisition timestamps,
including time-zone information. Group labels come from their relative
directories. Each sample uses the nearest alkane standard in acquisition
time. A single standard can calibrate the whole experiment. Supply
`alkanes_file` to select a particular calibration.

For files without acquisition timestamps, supply their relative paths in
the intended run order.

``` r

experiment <- gcmsDeco("chromatograms", output_dir="beer_results",
  batch=list(sample_order=c("beer1/injection001.cdf",
                            "beer1/injection002.cdf",
                            "beer2/injection003.cdf")))
```

### Aligning and fitting the samples

With a common mass axis, shared calibration and unit exposure, GCMSprime
estimates a time-varying point spread function (PSF) from the pooled ion
counts. This gives the reference peak width and helps set the background
smoothness. The default groups ions into at most 32 traces.

On comparable scan grids, logconNMF starts with local simultaneous fits
to consecutive triplets. With two injections it fits a single doublet.
Each compound has one spectrum but can shift in time, vary in width or
be absent from an injection. If the final group is short, earlier
injections provide context. Each injection contributes once to the final
fit.

The solver aligns the peaks, returns to the original ions and groups the
spectra across samples. It then refines a single set of spectra and
separate log-concave profiles on the full batch. The local search can
replace a mixed peak by two peaks resolved in other samples if this
reduces the [original-ion
GIC](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.html#local-rank-search).

``` r

experiment$coupled$initial_selection
experiment$coupled$refinement$batch_moves
```

`initial_selection` reports the starting method, first sample in each
block and number of candidates in each injection. `batch_moves` records
accepted changes. To skip the default local rank search set
`batch = list(coupling = list(penalty_search = FALSE))`.

For two injections on comparable grids, the `method` column reads
`"doublet"` for both. In a crowded chromatogram, try `precluster = 64L`
to keep more ion traces separate during the initial fit. Whichever
grouping you use, the final fit uses all the original ions.

Incompatible grids use individual grouped PSF regressions. To request
this explicitly, set `batch = list(coupling = list(triplets = FALSE))`.
For these starts `staged_background` records whether autoSelect repeated
selection after fitting a provisional background to quiet scans.

### Scan spacing and exposure

Observed matrices stay on their native scan grids. Monotone alignment
changes profile coordinates and bin widths; its Jacobian preserves
integrated peak areas. The model is evaluated directly at the original
scan times.

By default, GCMSprime models the vendor’s exported intensities with unit
exposure. Quadrupole acquisition distributes scan time across the mass
range. The effective time per mass also depends on scan step size, scan
averaging and acquisition settings. [Agilent method
documentation](https://openlab.help.agilent.com/en/mergedProjects/GCMSHelp/MEAcquiUI.htm).
ANDI files can contain arbitrary abundance units, so scan duration and
the number of exported mass peaks alone do not identify physical count
exposure.

If integrated counts and their durations are known, supply exposure
explicitly.

``` r

experiment <- gcmsDeco("chromatograms", output_dir="count_results",
  family=poisson("identity"),
  batch=list(exposure=function(metadata, time) metadata$scan_duration))
```

Here `scan_duration` is appropriate only when it represents the
integration duration of each reported count. A calibrated per-mass
duration can instead be returned by the function. Metadata vectors are
restricted to the fitted scans. With an identity link, exposure
multiplies the latent mean. It is incorporated into profile and
background design values during fitting.

### Inspect and export the results

The output directory contains the following files.

- `samples.csv`: acquisition order, group, calibration file and sample
  result paths.
- `areas.csv`: integrated compound areas, with `NA` for undetected
  occurrences.
- `consensus.msp`: the common spectral library, using the shared 0.1%
  base-peak cutoff.
- `experiment.xlsx`: sample information, consensus compounds, packed
  spectra and areas.
- `experiment.rds`: the experiment object.
- `samples/<sample_id>/`: fitted sample RDS, NIST-compatible MSP and
  Excel results, plus trace and heatmap PDFs when `batch$plots=TRUE`.

Spectral text cells are unwrapped and list fragments by decreasing
intensity. Keep the output directory with the fit on a fast local drive.
By default the joint count fit caches predictions in temporary files
when memory permits and reconstructs them in blocks otherwise.
`fit$coupled$storage$mode` reports `"cache"` or `"recompute"`. [Storage
options](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#working-storage)
let you reduce the budget on a shared machine. The workbook lists sample
and compound pairs when a table is very wide or sparse. `areas.csv`
always contains the full rectangular table.

`ncores` sets the total thread budget. `batch = list(workers = 4L)` caps
the number of concurrent starts. To control pooled PSF windows
separately, use `psf_control = list(workers = 4L)`. After
initialisation, OpenMP divides profile updates over samples and spectral
updates over mass channels.

To reuse an ion grouping learned from a pooled time-binned chromatogram
or from reference spectra, pass the saved channel map through
`precluster`. [Channel
groups](https://tomwenseleers.github.io/logconNMF/reference/channelGroups.html)

``` r

sample1 <- readRDS(experiment$paths[1L])
sample1$compounds
plot(sample1, type="profiles", file="sample1_profiles_spectra.pdf")
fitted(experiment, sample=1L)
```

## Search the shared spectra

With a DB-5 alkane standard, calibrate each sample and use the median
retention index across occurrences of each compound.

``` r

experiment <- annotateRI(experiment, phase = "DB5")
lib <- importlib("methylalkanes")
hits <- librarySearch(coef(experiment), lib,
                      ri = experiment$retentionIndices$retention_index,
                      phase = "DB5", ri_tolerance = 30)
head(hits$matches)
```

Replace the bundled library with [your own MSP or an open
collection](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.md).
For the [complete ICICLE
library](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.md),
pass the annotated batch directly to
[`searchICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md).

## Calibrated beer example

An alkane standard supplies narrow peak shapes for both full
chromatograms. The two beer injections have different numbers of scans,
so each starts from a grouped regression. The solver transfers the
pooled time-varying PSF to each sample’s scan times. The option
`calibration_range=c(6, Inf)` excludes the solvent and early
contaminated region from PSF calibration; the analytical samples retain
their full time range and all 518 measured mass channels.

``` r

standard <- "chromatograms/standards/alkanes.cdf"
experiment <- gcmsDeco("chromatograms", output_dir="beer_results",
  alkanes_file=standard, calibration_range=c(6, Inf), precluster=32L,
  ncores=8L, batch=list(workers=2L))

# Use the calibrated narrow-peak width for onset-based RI coordinates.
reference <- readRDS(experiment$paths[
  grepl("54040014_a", experiment$paths)][[1L]])
cal <- calibrateRI(standard, carbon=7:23, psf=reference$psf_standard)
experiment <- annotateRI(experiment, cal, phase="DB5",
  msp_file="beer_results/consensus.msp",
  xlsx_file="beer_results/experiment.xlsx")
```

The joint fit estimated **742 distinct spectra and 1,173 occurrences**.
Each ion had its own background on a 28-column spline basis. Both
injections needed a second background fit. The grouped regressions
retained 1,390 and 1,348 initial candidates.

| Sample         | Occurrences | Dispersion | Sample quasi-GIC | Adjusted weighted R² |
|:---------------|------------:|-----------:|-----------------:|---------------------:|
| 502131900304_a |         595 |     631.78 |       14,761,668 |              0.98291 |
| 54040014_a     |         578 |     617.21 |       15,147,421 |              0.98309 |

The joint quasi-GIC was **29,044,623**, counting each shared spectrum
once. With two workers and four threads each, reading, fitting and
exporting the two chromatograms took **311.37 s**. Sample preparation
and PSF calibration took 75.17 s, grouped regression and joint
refinement 231.71 s, and export 3.96 s. Fitting the RI calibration added
1.67 s and annotating the results added 3.61 s, bringing the elapsed
time to **316.65 s**.

At a tolerance of ±30 RI units and a minimum spectral cosine of 0.85,
the Agilent NIST search gave **217 and 207 distinct reciprocal
matches**. Of the forward assignments, 76 and 72 repeated a library
identity in the same injection. These identifications are tentative
because we do not know the composition of either beer. [Fit
statistics](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/beer_current.csv)
·
[Timings](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/beer_timings.csv)
· [Library
matches](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/beer_reciprocal_validation.csv)

**Sensitivity to the alkane calibration.** At the default limit of 100
iterations, 19 baseline spline fits raised convergence warnings. Raising
the limit to 500 removed the warnings and retained the same 15
calibration peaks. The largest change in a normalised PSF coefficient
was 5.36 × 10⁻¹³ for the standard and 0.000831 after refinement on the
pooled chromatograms.

Refitting the beers gave 738 spectra (joint quasi-GIC 29,232,057) and
215 and 206 reciprocal library matches. Of those, 195 and 182 identities
were also found with the default calibration. The fitted ion intensities
changed by 1.36% and 2.26% in relative Frobenius norm. The choice of
calibration can affect individual assignments even when the number of
library matches is similar. [Paired
comparison](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/beer_calibration_sensitivity.csv).

Diagnostic ions identify all 17 alkanes from C7 to C23. The retention
coordinate is the 1%-height onset plus half the local narrow-peak width
at that height. The natural cubic RI curve passes through all accepted
alkane anchors exactly. MSP files contain phase-labelled DB5 indices;
the consensus library uses their medians. Values outside the accepted
calibration range remain unassigned.

Some overlapping peaks still split into fragments or received very broad
profiles. The fitted component count estimates how many spectra account
for the observed data.

The panels show the 4.5–6 minute region of the full fits. Grey lines
show individual ions after subtraction of the fitted background.
Coloured lines show fitted compound profiles.

![Local full-fit profiles for beer sample
502131900304_a](../reference/figures/beer-502131900304_a-local.png)

Local full-fit profiles for beer sample 502131900304_a

![Local full-fit profiles for beer sample
54040014_a](../reference/figures/beer-54040014_a-local.png)

Local full-fit profiles for beer sample 54040014_a

Use `library=` and `search=` in
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
to include per-sample identifications in MSP and Excel reports. The
[library search
tutorial](https://tomwenseleers.github.io/GCMSprime/articles/library-search.html#identify-a-multisample-experiment)
shows how to inspect those calls alongside the shared compound IDs.

Set `coupled=FALSE` to export independent fits. Set
`batch=list(resume=TRUE)` to reuse independently fitted samples whose
source-file metadata and fitting settings match the cache. Simultaneous
refinement is then computed from those fits.

See
[GCMSbatch](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
for options and [single-sample
deconvolution](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.md)
for diagnostic plots, profile fitting and spectral recovery.

## How well does the joint fit recover compounds?

In the 16-sample simulation the fit selected **1,000 factors for 1,000
compounds** and recovered all **8,000 peaks with zero false positives**.
It took 10.64 seconds per sample and used 6.70 GiB of peak memory.
Median absolute area error was 0.095% \[0.043%, 0.191%\].

In a separate [150-scan
window](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#mcr-window),
the joint fit recovered 120 of the 120 interior peaks with a median
absolute area error of 0.174%. For the eight peaks in sample 002 the
median was 0.782% when fitted alone and 0.942% in the joint fit.

[Cross-sample
grouping](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#cross-sample-compound-grouping)
· [Window
comparison](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#mcr-window)
· [Elution
profiles](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#correctness-of-inferred-elution-profiles)
· [R version
comparison](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#r-versions)

### Convergence behaviour

In a separate run on the 16 chromatograms, the original-ion GIC
decreased monotonically from 53,701,161 to 32,409,390 over 13 sweeps.
The blind fit finished within **0.73%** of the GIC obtained after the
same 13 sweeps from the true elution profiles and identities. Both runs
estimated spectra, peak shapes, areas and background from the observed
counts.

[![Original-ion GIC over 13 sweeps of the blind fit on 16 full
chromatograms](../reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/full-benchmark-gic-gap.png)

The curve joins 47 recorded values. Each sweep can update several blocks
of the model. We divide the absolute difference in final GIC by the
magnitude of the GIC from the truth-initialised fit. This empirical gap
measures agreement between two starts.

[Block-level GIC
trace](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-trace.csv)
· [Final GIC
values](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-gap.csv).

See the [comparison of automatic rank selection
methods](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#automatic-rank-selection)
and the [simultaneous NMF
tutorial](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.html).

## 100-sample scalability benchmark

GCMSprime selected **exactly 5,000 factors for 5,000 simulated
compounds** and recovered **all 50,000 peaks with zero false
positives**. Each factor accounted for exactly the ten injections
containing that compound. Median absolute peak area error was 0.061%
\[0.027%, 0.117%\]. The fit took 25.26 seconds per sample on a 64 GB
laptop. Private memory peaked at 7.65 GiB. Including resident pages of
mapped files, the working set reached 13.83 GiB.

[Design, rank and quantification
results](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#scalability)
