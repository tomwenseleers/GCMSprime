# Indexed ICICLE search in GCMSprime 0.1.0.9025

[Search tutorial](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html) · [Benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification) · [Score definition](https://tomwenseleers.github.io/GCMSprime/articles/identification-theory.html#indexed-icicle-scoring)

## Check the filter offline

With the package installed, run `Rscript --vanilla benchmarks/icicle-search/check_screen.R`. For each of the five presets, this compares the compiled filter with direct evaluation of the documented rules in R for 2,061 synthetic queries and 187 reference spectra. It checks all 385,407 pairs, including boundaries and missing RIs, before applying shortlist limits. It also checks that the retained candidates and final rankings agree with one and four threads. This tests the implementation separately from identification accuracy.

## Reproduce the comparison with your own standards

Use an R matrix with one spectrum per row, nominal mass column names, one measured DB-5-family RI per spectrum and one verified InChIKey per row. The scoring unit is a distinct 14-letter connectivity. Keep all measurements of one connectivity together when splitting training and evaluation. The example assumes you have already indexed all ten parts with `setupICICLE(parts=0:9)`. The installed package needs no Python for any of the following steps.

```r
library(GCMSprime)
source("benchmarks/icicle-search/benchmark.R")
db <- openICICLE(parts=0:9)
run <- benchmarkICICLE(S, ri, keys, db)
run$summary

# A separate panel for local calibration
standards <- searchICICLE(train_S, ri=train_ri, index=db, audit=TRUE,
                          n_matches=20L, ncores=16L)
confidence <- calibrateICICLE(standards, train_keys)
personal <- calibrateICICLE(standards, train_keys, rerank=TRUE)
benchmarkICICLE(S, ri, keys, db, confidence=confidence)$summary
benchmarkICICLE(S, ri, keys, db, confidence=personal)$summary
benchmarkICICLE(S, ri, keys, db, preset="extended")$summary
benchmarkICICLE(S, ri, keys, openICICLE(parts=0))$summary
```

The timer surrounds `searchICICLE()`. It includes candidate retrieval from the on-disk index, loading the original intensities, scoring, ranking and retaining the audit data. It excludes package installation, downloads, index creation, calibration fitting and comparison with the answer key. Wall times in [results.csv](results.csv) are single warm searches on Windows with R 4.5.0, 64 GB RAM and 16 logical processors. File caching affects these timings. R 4.6.2 returned identical ranked record IDs for the main comparisons.

## Evaluation sets

- **main** contains 1,000 different NIST 23 replicate EI spectra with paired retention information, selected before searching by deterministic hash among eligible compounds with a measured DB-5-family RI between 550 and 3,400. No threshold on spectral quality or search success was applied. All 1,000 connectivities occurred in the full library and 994 occurred in part 00. This identification test uses experimental spectra. It is separate from the benchmark of chromatographic deconvolution.
- **RI holdout** is a subset of the preceding panel. Of the 1,000 main compounds, 725 had been used for fitting the separate RI predictor, 101 for validation, 44 for interval calibration and 130 were in the test and scaffold holdouts.
- **other** contains 980 further NIST replicate spectra with measured RI. **external** contains 156 spectra from [MACE](https://doi.org/10.24355/dbbs.084-202608061011-0) without a direct NIST key or CAS mapping. Both comparisons use compounds present in the full collection.
- **probability** calibrates first-hit probabilities on 3,688 disjoint NIST replicate queries. **local_ranking** also learns a conditional score correction, using the default score as an offset. This fit used 3,471 standards with a correct shortlisted candidate. Five folds grouped by connectivity supplied the scores used by the probability model. The same fitted model was applied unchanged to the other panels.

`covered` counts distinct query structures present anywhere in the searched parts. `shortlist` counts those still available after screening and retrieval. Top-k counts include every query in the denominator. The Brier score averages squared first-hit probability errors. The last two columns count predictions of at least 90% and the number of these that were correct. These panels do not measure rejection of compounds outside the library. To reproduce the calibration figure from [aggregate bin counts](calibration.csv), run `source("benchmarks/icicle-search/calibration_plot.R")` from the repository root. No licensed experimental spectra, query keys or privately fitted models are included.

## Rebuild the default ranking model

The default model uses simulated measurements derived from the [public ICICLE predictions](https://doi.org/10.5281/zenodo.22854374) and [GCMSprime PubChem v1 RI predictions](https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1). We sampled 12,288 part-00 source rows in four predicted RI half-width strata, excluding experimental evaluation and calibration queries. [source_rows.txt](training/source_rows.txt) gives the one-based public HDF5 row numbers. The search model uses neither a record identifier nor a molecular formula as a predictor. Candidate-screening policies and the relative weight given to spectral and RI evidence were compared on the development panel.

For a reproducible build, copy the contents of `training` to a separate working directory. Install the matching release of GCMSprime and prepare an index containing part 00. The following offline training commands use Python 3.11 with NumPy and SciPy, plus R. Replace `INDEX` with the absolute path to the folder containing `part00.sqlite` and `part00.idx`. Allow several GB of temporary space.

```sh
python make_queries.py INDEX
Rscript --vanilla make_pool.R INDEX priority
python fit_priority.py INDEX
Rscript --vanilla make_pool.R INDEX final
python make_features.py INDEX
Rscript --vanilla make_features.R INDEX
python fit_rank.py
```

This generates `priority.txt` (15 compact spectral coefficients) and `rank.txt` (518 inverse ion-frequency weights followed by 20 original-ion coefficients). The simulation perturbs both RI and relative intensities. It includes counting noise, censoring, missing peaks and spectral interference. The training window of ±300 RI units retained 12,179 simulated positives. Each source row was added to its candidate list if retrieval missed it. The two spectral models minimise conditional negative log likelihood with ridge penalties of 0.125 and 3 times squared coefficient norm, respectively. The second uses scaled features. Numerical precision and tie breaking on different platforms can cause minor differences.

[make_example.R](make_example.R) produces the offline tutorial library from the first 256 records of the original release. Its output must be written to a new directory. See the [attribution and MIT notice](../../GCMSprime/inst/icicle/NOTICE).
