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

The initial regression uses a common set of ion groups to match peaks
between injections. Each sample has its own time-varying PSF. Monotone
retention maps align candidate peaks, after which the model estimates a
common spectrum for each compound and a separate log-concave profile
wherever it occurs. The GIC charges once for the free positive ion
proportions of a shared spectrum and separately for each fitted profile.
[Rank-selection
objective](https://tomwenseleers.github.io/logconNMF/articles/algorithm.html#conditional-count-objective)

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
shared spectrum and background updates. Both operations use OpenMP. Use
`batch=list(workers=4L)` to cap file-import and PSF worker counts. For
this workflow, `experiment$parallel$workers` and
`experiment$parallel$threads` describe the grouped PSF regressions.
`ncores` sets the total thread budget for joint refinement.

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

A 26-column spline basis with ion-specific nonnegative coefficients
allows the background spectrum to change through each chromatogram. The
fit used four threads per worker and retained **642 shared identities
and 1,077 occurrences**.

| Sample         | Occurrences | Dispersion | Sample quasi-GIC | Adjusted weighted R² |
|:---------------|------------:|-----------:|-----------------:|---------------------:|
| 502131900304_a |         549 |     631.78 |       14,331,151 |              0.98415 |
| 54040014_a     |         528 |     617.21 |       15,129,017 |              0.98334 |

The joint quasi-GIC was **28,544,609**, with each shared spectrum
charged once. The two beer CDFs took **314.37 s** from input through
export. Preparation and PSF calibration took 141.05 s, grouped
regression and joint refinement 166.28 s, and result construction and
export 6.60 s. RI calibration added 3.01 s and RI annotation and export
added 3.57 s, bringing the total to **320.95 s** before plotting.

Using the Agilent NIST records, a ±30 RI window and a minimum spectral
cosine of 0.85, the two beers yielded **209 and 203 distinct reciprocal
identifications**. There were 90 and 71 additional forward assignments
to identities already called in the respective samples. These are
tentative identifications in beers of unknown composition.

Diagnostic ions identify all 17 alkanes from C7 to C23. The retention
coordinate is the 1%-height onset plus half the local narrow-peak width
at that height. The natural cubic RI curve passes through all accepted
alkane anchors exactly. MSP files contain phase-labelled DB5 indices;
the consensus library uses their medians. Values outside the accepted
calibration range remain unassigned.

The full beer fits still contain residual fragmentation and occasional
overly broad profiles in difficult overlapping regions. Component counts
are estimates under the fitted model, rather than a verified inventory
of chemical compounds.

The following panels zoom into the 4.5–6 minute region of these
full-chromatogram fits. They are not separately fitted cropped windows.
Grey lines show observed ions after subtracting the jointly modelled
background; coloured lines are the fitted compounds.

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
It took 26.79 seconds per sample and used 7.17 GiB of peak memory. On
the same eight peaks in sample 002, adding the other injections reduced
median absolute peak area error from 1.73% to 0.636% in a separate
window test.

[Cross-sample
grouping](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#cross-sample-compound-grouping)
· [Window
comparison](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#mcr-window)
· [Elution
profiles](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#correctness-of-inferred-elution-profiles)
· [R version
comparison](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#r-versions)

### Convergence behaviour

In a separate run on the same 16 chromatograms, the blind fit showed
smooth, monotonic descent in the original-ion GIC over eight sweeps. Its
final GIC differed by only **0.19%** from that of a second fit started
at the true elution profiles and compound identities and run for the
same eight sweeps. Both fits estimated spectra, areas, elution profiles
and background from the observed counts.

[![Original-ion GIC over eight sweeps of the blind fit on 16 full
chromatograms](../reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/full-benchmark-gic-gap.png)

The curve joins 29 recorded updates. Several can occur within a sweep as
the active set changes. The percentage gap is the absolute difference in
final GIC divided by the magnitude of the truth-initialised fit’s GIC.

[Block-level GIC
trace](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-trace.csv)
· [Final GIC
values](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-gap.csv).

See the [comparison of automatic rank selection
methods](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#automatic-rank-selection)
and the [simultaneous NMF
tutorial](https://tomwenseleers.github.io/logconNMF/articles/simultaneous-nmf.html).

## 100-sample scalability benchmark

With 100 simulated chromatograms the fit recovered all 50,000 peaks with
only one false positive. It estimated **5,003 components for 5,000
compounds**. Three compounds each split across two fitted spectra. The
batch took 133.58 minutes on a 64 GB laptop, with a peak working set of
8.1 GiB. [Design, rank and quantification
results](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#scalability)
