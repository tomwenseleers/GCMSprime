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

For a batch with a common mass axis, shared calibration and unit
exposure, the default quasi-Poisson analysis estimates a common,
time-varying point spread function (PSF) and transfers it to each
injection’s scan grid. Through logconNMF,
[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html)
selects candidate peaks jointly across the ion groups in each injection.
The fit then aligns the peaks, estimates one spectrum per compound and
fits a separate log-concave profile wherever that compound occurs. The
final fit uses all measured ions.

To use the local rank search from the full-chromatogram benchmarks, set
`batch = list(coupling = list(penalty_search = TRUE))` in
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md).
For example, the search can replace a peak found in only one sample with
overlapping peaks whose spectra recur elsewhere in the batch. It keeps
the replacement if the [original-ion
GIC](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.html#local-rank-search)
decreases.

``` r

experiment$coupled$initial_selection
experiment$coupled$refinement$batch_moves  # with penalty_search = TRUE
```

`initial_selection` reports the number of candidate peaks for each
sample. A `TRUE` in `staged_background` means that the solver repeated
selection after estimating the background from quiet scans.
`batch_moves` counts the changes accepted during the local search.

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
intensity. Sample objects retain factor matrices and CDF paths. The
initial grouped regressions run in parallel over samples, subject to the
available RAM and the total core budget. During the joint count fit,
logconNMF keeps observations and fitted means on disk. It reads local
scan windows for profile updates and blocks of original ions for the
shared spectrum and background updates. Both operations use OpenMP.
`ncores` sets the total thread budget. `batch = list(workers = 4L)`
requests four sample workers. To choose the number of workers for pooled
PSF refinement separately, use `psf_control = list(workers = 4L)`. The
sample regressions and PSF windows run in successive stages.
`experiment$parallel$workers` and `experiment$parallel$threads` describe
the sample regressions.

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
chromatograms. The conditional count workflow estimates a pooled
time-varying PSF and transfers it to each sample’s observed scan times.
In this example, `calibration_range=c(6, Inf)` excludes the solvent and
early contaminated region from PSF calibration; the analytical samples
retain their full time range and all 518 measured mass channels.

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

The joint fit estimated **761 distinct spectra and 1,191 occurrences**.
Each ion had its own background on a 28-column spline basis. Both
injections triggered the second background fit. The grouped regressions
retained 1,358 and 1,327 initial candidates, respectively.

| Sample         | Occurrences | Dispersion | Sample quasi-GIC | Adjusted weighted R² |
|:---------------|------------:|-----------:|-----------------:|---------------------:|
| 502131900304_a |         615 |     631.78 |       12,378,768 |              0.98613 |
| 54040014_a     |         576 |     617.21 |       12,450,435 |              0.98619 |

The joint quasi-GIC was **23,993,103**, counting each shared spectrum
once. With two workers and four threads each, reading, fitting and
exporting the two chromatograms took **541.73 s**. Sample preparation
and PSF calibration took 140.39 s, grouped regression and joint
refinement 393.77 s, and export 6.98 s. Fitting the RI calibration added
2.34 s and annotating the results added 4.00 s, bringing the elapsed
time to **548.07 s**.

At a tolerance of ±30 RI units and a minimum spectral cosine of 0.85,
the Agilent NIST search gave **240 and 217 distinct reciprocal
matches**. Of the forward assignments, 73 and 62 repeated a library
identity in the same injection. These identifications are tentative
because we do not know the composition of either beer. [Fit
statistics](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/beer_current.csv)
·
[Timings](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/beer_timings.csv)
· [Library
matches](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/beer_reciprocal_validation.csv)

**Sensitivity to the alkane calibration.** Nineteen baseline spline fits
reached the 100-iteration limit. Raising it to 500 removed the warnings
and retained the same 15 calibration peaks. The largest change in a
normalised PSF coefficient was 5.4 × 10⁻¹³ for the standard and 0.00216
after refinement on the pooled chromatograms.

Refitting the beers gave 756 spectra (joint quasi-GIC 28,016,551) and
228 and 215 reciprocal library matches. Of those, 195 and 185 identities
were also found with the default calibration. The fitted ion intensities
changed by 3.65% and 3.04% in relative Frobenius norm. The choice of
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
It took 26.40 seconds per sample and used 6.56 GiB of peak memory.
Median absolute area error was 0.088% \[0.040%, 0.176%\].

In a separate 150-scan window the joint fit recovered all 120 interior
peaks with a median absolute error of 0.158%. For the eight peaks in
sample 002 the error was lower when fitted alone (0.782%) than in the
joint fit (1.04%).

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
decreased monotonically from 45,341,945 to 32,500,294 over 11 sweeps.
The blind fit finished within **0.50%** of the GIC obtained after the
same 11 sweeps from the true elution profiles and identities. Both runs
estimated spectra, peak shapes, areas and background from the observed
counts.

[![Original-ion GIC over 11 sweeps of the blind fit on 16 full
chromatograms](../reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/full-benchmark-gic-gap.png)

The curve joins 41 recorded values. Each sweep can update several blocks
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
containing that compound. The local search reassigned five apparent
single-sample components to recurring neighbours. Median absolute peak
area error was 0.062% \[0.027%, 0.118%\]. The fit took 67.65 seconds per
sample on a 64 GB laptop and used 12.02 GiB of peak memory.

[Design, rank and quantification
results](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#scalability)
