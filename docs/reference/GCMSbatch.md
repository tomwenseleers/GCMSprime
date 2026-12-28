# Multisample GC/MS deconvolution, alignment and shared spectral recovery

Supply a directory to
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
to process an experiment. Sample group subdirectories are retained, and
`standards/` contains alkane calibrations. The closest alkane standard
in acquisition time calibrates each sample. Files under
`standards/pure/` are reserved for external pure compounds. They are
excluded from both the sample fit and automatic ladder selection. Pass
the returned `standards` or `pure_standards` paths to
[`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md)
for amount calibration. Results share spectra through
[`logconNMF::logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.html)
while keeping original scan grids.

## Usage

``` r
# S3 method for class 'GCMSbatch'
fitted(object, sample = 1L, ...)

# S3 method for class 'GCMSbatch'
coef(
  object,
  sample = NULL,
  normalize = c("none", "l1"),
  ...,
  ion_threshold = GCMS_ion_threshold(object)
)

# S3 method for class 'GCMSbatch'
plot(x, sample = NULL, ...)

# S3 method for class 'GCMSbatch'
logLik(object, ...)

# S3 method for class 'GCMSbatch'
GIC(object, ...)

# S3 method for class 'GCMSbatch'
AIC(object, ..., k = 2)

# S3 method for class 'GCMSbatch'
BIC(object, ...)

# S3 method for class 'GCMSbatch'
EBIC(object, ...)

# S3 method for class 'GCMSbatch'
MBIC(object, ...)

# S3 method for class 'GCMSbatch'
nobs(object, ...)

# S3 method for class 'GCMSbatch'
print(x, ...)
```

## Arguments

- sample:

  One sample index or identifier. `NULL` in
  [`coef()`](https://rdrr.io/r/stats/coef.html) returns the common
  spectral library. `NULL` in
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) plots the
  simultaneous-fit area table.

- ...:

  Arguments passed to the corresponding sample or simultaneous method.

- normalize:

  Spectrum normalization: unnormalized or unit L1.

- ion_threshold:

  Reported ion-intensity cutoff as a fraction of each spectrum's
  base-peak intensity. The default is 0.001; zero retains every positive
  fitted ion.

- x, object:

  A multisample result returned by
  [`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md).

- k:

  Information-criterion multiplier.

## Value

A `GCMSbatch` object with `samples`, optional `coupled` fit, sample RDS
`paths`, consensus `areas`, reusable `channel_groups`, the `parallel`
thread allocation, output files and stage timings. For a conditional
fit, `x$coupled$initial_selection` gives candidate counts by sample. Its
`staged_background` column records use of the second background fit
(`NA` when unavailable). With local search enabled, inspect
`x$coupled$refinement$batch_moves` for accepted moves. Use
`readRDS(x$paths[i])` for a full per-sample
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
object.

## Details

Directory layout can be `experiment/standards/alkanes.cdf`,
`experiment/beer1/sample001.cdf`, and `experiment/beer2/sample002.cdf`.
Analytical samples are sorted by acquisition timestamp, including its
time zone. The exported CDF timestamp is never used as an acquisition
date. If acquisition dates are absent, pass explicit relative sample
paths in `batch=list(sample_order=...)`.

`batch` supports `method="cosine"` or `"hellinger"`, `align=TRUE`,
`coupling=list()` for
[`logconNMF::logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.html)
controls, `sample_order=NULL`, `exposure=NULL`, `resume=FALSE`,
`plots=FALSE`, `workers=NULL` and optional `cache`. `workers` controls
concurrency for file imports, independent pooled PSF windows and
sample-level fits. Doublets and triplets include a local rank search
unless you specify refinement settings. Set
`batch=list(coupling=list(penalty_search=FALSE))` to omit it or
`penalty_search=TRUE` to request it for other count starts. The search
refits overlapping peaks on the original scans and ion channels. For a
more extensive search, pass `refinement_sweeps=100L`,
`penalty_search=TRUE` and `alternative_X=TRUE` in `batch$coupling`. The
fit compares the resulting candidates on the original ion data at the
original penalty. The joint count solver uses the total `ncores` budget
after those stages. The count fit keeps observations on disk. With the
default `options(logconNMF.storage="auto")`, it caches the background
and fitted means in scratch files while the three full arrays fit within
60% of available memory. Otherwise it reconstructs the predictions in
blocks. Inspect `fit$coupled$storage$mode` to see which route was used.
A positive `logconNMF.memory_MiB` option lowers the planning budget. See
[`logconNMF::logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.html)
for workspace and storage options. The general solver can optionally
cache aggregates with `cache=TRUE`. `exposure` may be a positive scalar,
a list with one scan-wise vector per acquisition-ordered sample, or a
function of a sample's metadata and time vector. The default preserves
vendor intensities. Known integration durations are appropriate when the
data are integrated ion counts. Sequential full-scan mass spectrometers
allocate acquisition time over m/z; exported peak counts and retained
traces do not identify the per-mass dwell time. No automatic division by
the number of exported channels is applied.

In the default pooled Poisson and quasi-Poisson workflow, GCMSprime
estimates a common PSF and transfers it to each sample's scan times.
Pooled calibration uses ordered regressions for shifted PSFs. With a
common mass axis, unit exposure and comparable scan grids,
[`logconNMF::logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.html)
fits consecutive triplets in local windows. Two injections form one
doublet. A compound can shift in time, change width or be absent in
either injection. A doublet supplies both apex spectra and spectra
estimated over entire peaks for grouping. A short final block in a
larger batch borrows earlier injections for context. Each observation
enters the joint likelihood once. For incompatible grids the conditional
solver uses individual grouped PSF regressions. Use
`batch=list(coupling=list(triplets=FALSE))` to request this route. Pass
a saved
[`logconNMF::channelGroups()`](https://tomwenseleers.github.io/logconNMF/reference/channelGroups.html)
map as `precluster` to reuse the same ion groups.

The local rank search can redistribute a peak found in only one sample
among recurring spectra at the same aligned retention time. It refits
the overlapping profiles and keeps the change if the GIC on the original
ions decreases. A compound can still occur in just one sample. Neither
the number of compounds nor their identities need to be supplied.

For separate starting fits, `control=list(initial_relaxed=TRUE)`
requests the relaxed grouped-support start used for a single CDF.
Compatible Poisson/quasipoisson initial fits also reuse these groups for
restart proposal screening; completed candidates and controls are
checked on every original channel before acceptance. In the joint count
fit, the ion groups help locate peaks. The solver then groups candidate
spectra on the original ions after retention-time alignment and refines
the shared factors across the batch. Spectra are exported on the union
of recorded mass ranges; unmeasured channels receive zero likelihood
weight. Missing compounds retain `NA` areas. No gap filling is
performed. `coupled=FALSE` keeps the independently fitted results.

The output directory contains per-sample MSP, Excel and fitted RDS
files, an acquisition-ordered `samples.csv`, `areas.csv`, a consensus
MSP library, and `experiment.xlsx` with samples, compounds, areas and
packed spectra. For very wide or sparse tables, the workbook lists
detected sample and compound pairs with their areas and splits sheets if
necessary. `areas.csv` retains the complete rectangular table in every
case. `batch=list(plots=TRUE)` also writes each sample's trace and
heatmap PDFs. The returned object stores file paths, tables and common
spectra. Automatic worker allocation for conditional PSF regressions
accounts for memory. Set `batch=list(workers=4L)` to cap sample-level
concurrency explicitly. Use `batch=list(workers=1L)` to run one
initialisation job at a time. Specifying `control$initial_solver`
requests individual initialisation. See
[`logconNMF::splogconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/splogconNMF.html)
for the available solvers. Keep the output directory with the saved
object. Explicit `resume=TRUE` reuses independent fits only when the
file metadata and fitting arguments match; simultaneous refinement is
recomputed.

## See also

[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md),
[`logconNMF::logconNMF()`](https://tomwenseleers.github.io/logconNMF/reference/logconNMF.html),
[`writeGCMSCDF()`](https://tomwenseleers.github.io/GCMSprime/reference/writeGCMSCDF.md)

## Examples

``` r
if (FALSE) { # \dontrun{
experiment <- gcmsDeco("chromatograms", output_dir="results",
  family=quasipoisson("identity"), precluster=32L,
  batch=list(method="hellinger",plots=TRUE))
experiment$areas
plot(experiment,sample=1,type="lines")
} # }
```
