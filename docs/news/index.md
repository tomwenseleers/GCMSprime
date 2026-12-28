# Changelog

## GCMSprime 0.2.3

- Reconstruct predictions in blocks when available memory is low.
  Inspect `coupled$storage$mode` for the choice made at the start of
  conditional refinement.
- Calibrate the pooled PSF with ordered regressions and group ions
  across injections with shared size factors. On compatible count
  batches, logconNMF now starts with local fits to triplets or one
  doublet for two samples. It refines spectra, profiles and rank on the
  full batch.
- Release import copies as soon as the joint store is ready. Wide or
  sparse area workbooks list sample, compound and area for each
  detection. `areas.csv` retains the complete sample-by-compound table.
- Require logconNMF 0.2.3 and autoCluster 0.1.1. The updated logconNMF
  requires autoSelect 0.1.3.

## GCMSprime 0.2.2

- Pooled count fits now require logconNMF 0.2.2 or later, which uses
  autoSelect 0.1.2 or later to select peaks jointly across ion groups.
  `fit$coupled$initial_selection` shows how many candidates each sample
  contributed and whether the background needed a second fit.
- With `batch = list(coupling = list(penalty_search = TRUE))`, the local
  search can explain an apparent single-sample compound by refitting
  recurring neighbours on the original ions. See
  `fit$coupled$refinement$batch_moves` for the accepted changes.
- In the 16- and 100-sample simulations the fits recovered the exact
  ranks of 1,000 and 5,000 and all 8,000 and 50,000 peaks with zero
  false positives. Median absolute area errors were 0.088% and 0.062%.
  The fits took 26.40 and 67.65 seconds per sample on Windows with R
  4.5.0.
- Refreshed the benchmark results, experimental examples and
  installation files for Windows R 4.5 and 4.6.

## GCMSprime 0.2.1

- Repeated the full chromatogram benchmarks. The 16-sample fit recovered
  the exact rank of 1,000 and all 8,000 peaks with zero false positives
  in 22.19 s per sample on Windows R 4.5.0. The independent R 4.6.2 run
  took 22.47 s per sample and recovered the same compounds and peaks.
- The 100-sample fit selected 5,002 components for 5,000 generating
  compounds, recovered 49,999 of 50,000 peaks with only 5 false
  positives and took 54.53 s per sample (12.13 GiB peak process-tree
  working set).
- Batch fits now share the worker budget between independent windows
  when refining the pooled point spread function. Use
  `psf_control = list(workers = 1L)` to run this step serially.
- Updated the 16- and 100-sample benchmarks and the Windows binaries for
  R 4.5 and 4.6.

## GCMSprime 0.2.0

- Decoupled completely from the unpublished `L0glm` package: channel
  dissimilarities now use
  [`autoCluster::cluster_dist()`](https://tomwenseleers.github.io/autoCluster/reference/cluster_dist.html),
  thread control uses
  [`logconNMF::logconThreads()`](https://tomwenseleers.github.io/logconNMF/reference/logconThreads.html),
  and deconvolution builds directly on `logconNMF (>= 0.2.0)` (with
  `autoSelect` and `autoCluster`).
- Added harmonised penalized-deviance selection arguments `ic`
  (`"prediction"` for minimax predictive risk, `"support"` for
  FWER-calibrated support recovery at level `alpha`, alongside `"gic"`,
  `"bic"`, `"ebic"`, `"mbic"`, and `"aic"`) to
  [`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  and `GCMSdeco_directory()`, together with all eight identity-link
  noise models from `logconNMF 0.2.0` (including
  `inverse.gaussian("identity")`).
- The native nominal-mass CDF reader (`cdf_bin_cpp()`) read and binned
  10,000 scans by 550 channels in 0.590 s, reproducing all 5.5 million
  counts.
- `library_search_cpp()` locates the ends of a retention-index window by
  binary search. Scoring 500 queries against 20,017 spectra took 0.280 s
  at ±30 RI units and 0.810 s without the filter. With eight threads,
  the five best matches for every query agreed with a direct search of
  the eligible references.

## GCMSprime 0.1.0.9028

- The Donate page and package startup message include KU Leuven’s online
  donation link, the GCMSprime bank transfer reference and a contact for
  industrial partners who wish to commission new features. To attach the
  package quietly, use
  `suppressPackageStartupMessages(library(GCMSprime))`.

## GCMSprime 0.1.0.9027

- Standard filenames can include an injection volume and a 12- or
  14-digit acquisition timestamp. A decimal volume such as `1.0 uL` is
  ignored when reading a concentration. Specify the actual injection
  volumes separately.
- For a reviewed table,
  [`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md)
  can infer the pure compound name from `file` even when you supply the
  concentration separately.

## GCMSprime 0.1.0.9026

- [`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md)
  reads external standard concentrations from CDF names with decimal
  points or commas. Inspect the peak assignments and check them against
  a spectral library. Directory fits reserve `standards/pure/` for pure
  compounds and exclude those files from alkane selection.
- [`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md)
  fits increasing power, proportional or segmented response curves to
  injected masses. The model supports unequal precision and either a
  shared shape with batch-specific sensitivity or separate curves.
  Replicated standards allow a lack-of-fit test.
- [`quantify()`](https://tomwenseleers.github.io/GCMSprime/reference/quantify.md)
  reports micrograms in each whole extract, with inverse confidence or
  tolerance limits. Choose pure standards or the nearest eluting alkane,
  optionally with compound-specific response factors. Unknown batches,
  ambiguous matches and out-of-range signals are flagged.

## GCMSprime 0.1.0.9025

- Search the ICICLE collection locally with
  [`setupICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md),
  [`openICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
  and
  [`searchICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md).
  The offline
  [`exampleICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
  library makes it possible to try the workflow immediately. The native
  search combines EI spectra with DB-5-family retention indices and
  searches each shared component once per batch.

- [`calibrateICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateICICLE.md)
  estimates first-hit probabilities from independent standards. The
  optional `rerank = TRUE` learns a local adjustment to the ranking. The
  fitted model stays on the user’s computer.

- [`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
  accepts the new index directly. Single-sample
  [`identifyCompounds()`](https://tomwenseleers.github.io/GCMSprime/reference/identifyCompounds.md)
  exports include the tentative connectivity key and, when available,
  the estimated first-hit probability.

- ICICLE imports now use the nominal masses declared in the HDF5 file.
  Published spectra start at m/z 0. Reimport cached files to correct the
  one-unit shift in previously imported spectra. Retention indices are
  unchanged. Custom files without bin metadata retain one-based masses.

## GCMSprime 0.1.0.9024

- The original ICICLE HDF5 files use LZF compression for the
  connectivity keys. GCMSprime now reads these keys directly when the
  installed HDF5 library lacks that filter, including on Windows. The
  import verifies each selected key against the corresponding RI record.
  This works with the existing downloads and needs no separate
  compression plug-in.

## GCMSprime 0.1.0.9023

- `importlib("ICICLE", icicle_parts = ...)` now downloads the matching
  DB1, DB5 and DBWAX retention indices from the [ICICLE RI
  release](https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1).
  The import checks each file and matches spectra by original part and
  row, verifying the connectivity key. Use `icicle_ri = FALSE` for
  spectra alone.
- [`retentionIndices()`](https://tomwenseleers.github.io/GCMSprime/reference/retentionIndices.md)
  reports the predicted values and 95% prediction interval half-widths.
  [`libraryMetadata()`](https://tomwenseleers.github.io/GCMSprime/reference/libraryMetadata.md)
  reports the prediction status.
  [`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
  includes the status and the half-width for the matched phase.
  Predictions remain distinct from experimental indices.

## GCMSprime 0.1.0.9022

- `importlib("methylalkanes")` opens 541 predicted EI spectra offline.
  The bundled MSP distinguishes experimental PubChem medians from
  predicted retention indices for each column class.
- [`setupRI()`](https://tomwenseleers.github.io/GCMSprime/reference/setupRI.md)
  prepares an optional CPU predictor.
  [`predictRI()`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md)
  accepts SMILES and InChIs and estimates DB5, DB1 and DBWAX indices. A
  supplied DB5 measurement enables phase transfer. The usual
  installation and spectral library import have no new R dependencies.
- [`annotateLibraryRI()`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md)
  accepts prediction tables and fills missing phases by default for
  these tables.
  [`asPredictedRI()`](https://tomwenseleers.github.io/GCMSprime/reference/asPredictedRI.md)
  saves estimates to a separate SQLite database.
- [`readMSP()`](https://tomwenseleers.github.io/GCMSprime/reference/readMSP.md)
  now uses explicit spectrum origin tags by default. Spectra with no
  such tags retain unknown origin.

## GCMSprime 0.1.0.9021

- Preserve explicit MSP retention-index origins and sources for each
  phase. A predicted spectrum can carry a measured index, and a measured
  spectrum can carry a predicted index. Reimport files with these fields
  to update existing spectral indexes.

## GCMSprime 0.1.0.9020

- Add
  [`importRI()`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
  and
  [`openRI()`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
  for a common SQLite database of PubChem and local SDF observations.
  Preserve duplicate measurements and keep PubChem CID links separate
  from observations.
- Add
  [`annotateLibraryRI()`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md)
  to match indices to memory and SQLite spectra. Search results retain
  the RI source, matched key, match type and sample size.
- Parse each labelled phase on multi-index MSP lines. Reimport older
  spectral indices to recover any previously missed phase values.

## GCMSprime 0.1.0.9019

- Download and cache MoNA GC-MS, Golm alkane-index libraries, GCMS-ID
  collections and selected ICICLE parts through
  [`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md).
- Use `download_only = TRUE` to prepare an offline cache. Parse Golm
  analyte names, InChIKeys and retention indices from repeated Synon
  fields.

## GCMSprime 0.1.0.9018

- Use
  [`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
  to combine MSP exports, MACE EI, GCMS-ID CSV and ICICLE HDF5
  predictions. Track each spectrum’s source file, source record,
  identifiers and origin in memory, SQLite, search results and annotated
  exports.
- Select ICICLE rows by part, preserving connectivity keys separately
  from full InChIKeys. Read GCMS-ID CSV batches directly without a
  temporary MSP.
- Add
  [`readMACE()`](https://tomwenseleers.github.io/GCMSprime/reference/readMACE.md)
  to download, verify and cache the optional MACE Release 9 EI library.
  Preserve contributor annotations and expose spectrum-specific licence
  labels, SMILES and complete InChIKeys in the imported metadata.

## GCMSprime 0.1.0.9017

- Require the updated L0glm and logconNMF for reproducible single-sample
  deconvolution and correct alignment when grouping leaves only one
  informative ion channel. Check both retention-time anchor pairs in the
  two-sample regression test.
- Repeat the full 16-chromatogram benchmark under Windows R 4.5.0 and
  4.6.2. The benchmark article reports rank, peak recovery, original-ion
  GIC, area accuracy and wall time for each run.

## GCMSprime 0.1.0.9016

- Search both the selected RI phase and the complete library with
  [`librarySearchEvidence()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearchEvidence.md).
  [`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
  can require shared ions and rank distinct chemicals. Both version-one
  SQLite index-table spellings are recognised.

## GCMSprime 0.1.0.9015

- Batch deconvolution constructs the pooled PSF dictionary from
  per-sample files and uses disk-backed original-ion fitting and rank
  search in logconNMF.

## GCMSprime 0.1.0.9014

- The shared benchmark compares seven workflows on 16 full chromatograms
  with 1,000 compounds, including ten shark-fin acids. Timings are
  reported in seconds per sample.

## GCMSprime 0.1.0.9013

- Batch analysis uses L0glm’s native BLAS thread control while
  processing samples in parallel. The caller’s thread limits are
  restored on exit.

## GCMSprime 0.1.0.9012

The optional local rank search uses the original-ion criterion after the
initial fit.

## GCMSprime 0.1.0.9011

- `batch = list(coupling = list(penalty_search = TRUE))` enables local
  rank refinement on the original ion data.

## GCMSprime 0.1.0.9010

- Joint CDF fits accept the optional logconNMF support search through
  `batch$coupling`.

## GCMSprime 0.1.0.9009

- [`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  selects the fitting method automatically. For disk-backed joint
  refinement use `batch = list(cache = FALSE)`.
- The multisample tutorial reports the empirical optimality gap in GIC
  and shows the truth-initialised reference in red.

## GCMSprime 0.1.0.9008

- Single-CDF and experiment fits accept `truth.profiles` to measure the
  empirical GIC gap and plot convergence on simulations with known
  compound profiles.

## GCMSprime 0.1.0.9007

- Single-sample and batch Poisson and quasi-Poisson analyses use the
  conditional solver included in logconNMF.

## GCMSprime 0.1.0.9006

- Multisample deconvolution uses the original-ion overlap refit in
  logconNMF. Peak-area benchmarks report ordinary least-squares adjusted
  R² and pointwise 95% prediction intervals on log-transformed areas.

## GCMSprime 0.1.0.9005

- Compatible count-model batches read CDFs and estimate noise in
  parallel. After the grouped PSF regressions finish, the joint
  original-ion fit uses the same total core budget for sample profiles
  and shared spectra. `batch$workers` controls concurrent file imports
  and grouped regressions. `ncores=1L` runs the complete pipeline
  serially.

## GCMSprime 0.1.0.9004

- [`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  uses logconNMF’s conditional count solver for compatible analyses.
  Repeated injections can share a count-conserving PSF calibration,
  grouped initialization and a sparse original-ion spectrum per
  compound. The single-sample and 16-sample tutorials report timings and
  recovery from the fitted examples.
- `algorithm` selects the solver and `objective.trace` records its
  conditional objective.

## GCMSprime 0.1.0.9003

- Full-chromatogram component initialization retries Cholesky
  workspace-budget failures with diagonally preconditioned Eigen CG,
  reporting the switch and retaining the memory limit and selection
  settings. Requires logconNMF 0.1.0.9003.
- `gcmsDeco(control=list(initial_solver=...))` exposes L0glm solver
  controls, including `method`, `precond` and `max.memory` in GiB.
  `initial_fallback=FALSE` disables the automatic retry (GCMSprime issue
  [\#1](https://github.com/tomwenseleers/GCMSprime/issues1)).
- With `batch=list(cache=FALSE)`, coupled profile refinement reads local
  windows from disk instead of creating temporary whole-sample
  observation caches.

## GCMSprime 0.1.0.9002

### Chromatograms and calibration

- ANDI-MS CDF import and export preserve scan timing, acquired mass
  channels and sample metadata.

- Standard-assisted or blind constant/time-varying PSF estimation,
  pooled noise calibration and smooth background initialization.
  Automatic background knots follow the narrow-peak PSF scale and allow
  slowly changing spectra. Algorithm-versioned cache keys prevent reuse
  of obsolete initial fits.

- Reusable TIC-based standard calibration preserves physical scan times
  and builds each sample’s sparse PSF without repeatedly fitting the
  standard.

- Contained broad-peak fragments use native local refinement and matched
  unmerged controls, with permissive initialization and
  correlation-aware rank selection on every original ion channel.

### Deconvolution and quantification

- Single-sample sparse log-concave NMF resolves overlapping compounds,
  flexible profiles and full mass spectra with automatic best rank
  tuning.

- Optional aggregation to a small number of ion groups accelerates
  initialization and compatible Poisson/quasi-Poisson restart screens.
  Original-channel candidate/control refinement and likelihood checks
  complete the fit, retaining the full spectra and fixed nuisance model.

- Directory-based multisample analysis preserves acquisition order and
  group labels, selects alkane standards, aligns samples and estimates
  shared spectra with sample-specific areas and profiles.

- Coupled refinement reuses likelihoods and bounded
  count-data/normalizer caches, using the optimized logconNMF backend.
  Caches are released on return and can be disabled with
  `batch=list(cache=FALSE)`. The original-channel criterion, iteration
  budgets, grouping rules and shape constraints are retained.

- `ncores` is a total logical-CPU budget for concurrent samples and
  native fitting. Automatic directory budgets use logical cores; single
  chromatograms use physical cores. A shared reusable ion-group map and
  bounded coupled updates keep memory use controlled while retaining
  full spectra and sample-specific PSFs.

- Stage timings, thread-allocation metadata and a sixteen-sample
  simulated example accompany serial/parallel result checks.

- [`simulateGCMSSamples()`](https://tomwenseleers.github.io/GCMSprime/reference/simulateGCMSSamples.md)
  provides RI-aware simulation with shared spectra,
  concentration-dependent broadening, optional acid peaks and sample
  drift.

### Spectral libraries and identification

- Streaming MSP and GCMS-ID CSV import with sparse in-memory or SQLite
  storage, chemical metadata, synonyms and retention-index provenance.
- Diagnostic-ion alkane assignment, natural-cubic onset-based
  retention-index calibration and column-specific constraints for DB1,
  DB5 and DBWAX classes.
- Retention-index annotation can be exported directly to phase-labelled
  NIST MSP and Excel files, with extrapolated values explicitly flagged.
- Native spectral search with Stein–Scott, cosine/angular, Hellinger,
  Jensen–Shannon and multinomial comparisons, plus optional ion-rarity
  weights.

### Output and diagnostics

- A common 0.1% base-peak ion cutoff is used for reported spectra,
  library queries and MSP/Excel output. Set ion_threshold=0 to retain
  all positive ions; fitted peak areas, profiles and information
  criteria are preserved.

- NIST-compatible MSP, Excel compound/area tables and consensus
  multisample libraries, with retained ion totals and ranked library
  matches.

- Observed/fitted/Pearson-residual heatmaps, chromatogram traces,
  profiles and spectra in temporal order, and compact objects that
  reload observations.

- Reproducible caching, experiment manifests and an integrated workflow
  from sample files to quantified and annotated compounds.

- Nested stage timing avoids forced garbage collection between local
  fits; ordinary R memory management remains active.
