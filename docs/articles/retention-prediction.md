# Predict retention indices from structures

## Choose the source of the index

Use
[`importRI()`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
to retrieve experimental [PubChem retention
indices](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1).
For compounds with no suitable measurement,
[`predictRI()`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md)
estimates a retention index (RI) from SMILES or InChI. If you have an
experimental DB5 index, the model can use it to predict DB1 and DBWAX
for the same molecule.

The three labels denote **phase classes**. DB5 is semistandard nonpolar,
DB1 is standard nonpolar and DBWAX is standard polar. The model pools
measurements from different instruments, columns and temperature
programs. Check the phase class before using the results in a search.

Looking for mono- or dimethylalkanes? `importlib("methylalkanes")` opens
the [bundled
library](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html#search-the-bundled-methylalkane-library)
with its own class-specific indices. It works offline without Python.

## Set up the optional predictor

``` r

library(GCMSprime)
setupRI()
```

Run setup once. It looks for a local Python 3.10, 3.11 or 3.12
interpreter with `venv` and `pip`. Python 3.11 is recommended. If
necessary, supply its path with
`setupRI(python = "C:/Python311/python.exe")`. Setup creates a separate
environment in the user cache and installs NumPy 1.26.4 and [RDKit
2024.09.6](https://pypi.org/project/rdkit/2024.9.6/). RDKit also
installs Pillow. The predictor uses the CPU and needs no GPU, CUDA,
PyTorch or additional R packages. Prediction and setup use the same
`cache_dir`.

Setup downloads the [72.3 MB model
file](https://github.com/tomwenseleers/GCMSprime/releases/download/v0.1.0.9022/GCMSprime-PubChem-v1.npz),
verifies the SHA-256 digest and checks an n-octane prediction. The file
contains numerical parameters and feature definitions. The digest for
version 1 is
`adc3145e07986a69766341c2c79a2126e770536a6fbeb860efb31c1cd2b62dbb`.
After setup,
[`predictRI()`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md)
reads local files only. Structures go through temporary files on the
machine running R. The files are removed when the call finishes.

For an offline installation, first provide an environment with these
Python packages and a local copy of the model.

``` r

cfg <- setupRI(python = "C:/ri-env/Scripts/python.exe",
               model_file = "GCMSprime-PubChem-v1.npz", install = FALSE)
options(GCMSprime.python = cfg$python, GCMSprime.ri_model = cfg$model_file)
```

## Estimate one or more phases

``` r

p <- predictRI(
  id = c("octane", "acetone", "ethanol"),
  smiles = c("CCCCCCCC", NA, "CCO"),
  inchi = c(NA, "InChI=1S/C3H6O/c1-3(2)4/h1-2H3", NA),
  DB5 = c(800, NA, NA)
)
p[, c("id", "status", "input_DB5", "DB5_pred", "DB1_pred", "DB1_method",
      "DBWAX_pred", "DBWAX_half95")]
```

All vectors must have the same length. Either structure vector may be
omitted. A row containing both identifiers is used only if they produce
the same full InChIKey. Invalid entries retain their original positions,
a reason in `status` and missing predictions. Inspect formal charges
before using a result. The structure must be connected and have 2–100
heavy atoms. See
[`predictRI()`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md)
for the supported elements and other restrictions.

For n-octane, 800 is the supplied experimental DB5 reference. It stays
in `input_DB5`. The independent structural estimate, about 797, stays in
`DB5_pred`. The two transfer predictions are labelled `predicted` even
though the initial DB5 index is experimental. Use `phase = "DB-5"` for a
single phase. To convert a predicted DB5 index explicitly, use

``` r

predictRI(smiles = "CC(=O)C", phase = c("DB1", "DBWAX"), method = "transfer")
```

| Method | When an experimental DB5 index is supplied | When it is missing |
|----|----|----|
| `"auto"` | Transfer the experimental index | Predict each phase directly |
| `"direct"` | Predict each phase directly | Predict each phase directly |
| `"transfer"` | Transfer the experimental index | Transfer the model’s DB5 prediction |

The method affects DB1 and DBWAX. DB5 is always predicted from
structure. The default avoids compounding errors when the starting DB5
value would itself be a prediction.

If you supply values from another predictor in `DB5`, set
`DB5_origin = "predicted"`. Use `"unknown"` for indices of uncertain
origin. You can supply a different label for each row. Check
`input_DB5_origin` for the status of supplied values and `DB5_origin`
for the status of the model’s own estimate. Transfer intervals are
available only for experimental inputs.

## Fill missing indices in a spectral library

The following example assumes that the spectral records have full
InChIKeys as well as SMILES or InChI. Predictions are matched by
molecular identity. The optional `id` label is for tracking input rows
only.

``` r

lib <- importlib("my-spectra.msp")
meta <- libraryMetadata(lib)
pred <- predictRI(smiles = meta$smiles, inchi = meta$inchi, id = meta$id)
table(pred$status)
augmented <- annotateLibraryRI(lib, pred)
idx <- retentionIndices(augmented)
table(idx$phase_class, idx$origin)
```

With a prediction table,
[`annotateLibraryRI()`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md)
fills missing phases by default. Set `missing_only = FALSE` to retain
predictions alongside existing values. The origin of the EI spectrum
remains unchanged. This step uses the existing SQLite support in DBI,
RSQLite and jsonlite. To save estimates for other libraries, use a new
file.

``` r

ri <- asPredictedRI(pred, db_file = "predicted.sqlite")
ri <- openRI("predicted.sqlite")
other <- annotateLibraryRI(importlib("other.msp"), ri, missing_only = TRUE)
```

The SQLite export stores the full key and predicted values with the
model version and method. The input measurements and the interval widths
remain in the prediction table. Save that table separately if you need
them. When full keys are repeated, resolve conflicting methods or
different estimates before annotation.

### ICICLE and partial identifiers

For the original [ICICLE
spectra](https://doi.org/10.5281/zenodo.22854374) the simplest option is
to [import the precomputed
indices](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html#select-icicle-predictions-for-download-or-local-import).
The
[download](https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1)
includes predicted DB1, DB5 and DBWAX values, interval half-widths and
quality flags. GCMSprime checks the original file, row and connectivity
key. This also works for stereoisomers sharing a connectivity key.

To predict indices yourself for a custom subset, skip the precomputed
values. The following example uses an existing HDF5 part, `hdf5r` and
the local model installed with
[`setupRI()`](https://tomwenseleers.github.io/GCMSprime/reference/setupRI.md).

``` r

part <- "icicle_random_split_predictions_part00.hdf5"
preview <- importlib(part, icicle_rows = 1:300, backend = "memory", icicle_ri = FALSE)
meta <- libraryMetadata(preview)
pred <- predictRI(smiles = meta$smiles, id = meta$id)
preview <- annotateLibraryRI(preview, pred, match = "connectivity")
table(retentionIndices(preview)$ri_match)
```

By default, annotation requires a full key in both datasets. With
`match = "connectivity"`, a partial key can match when exactly one full
key is available among the eligible RI records. Connectivity alone
cannot distinguish stereoisomers. Inspect `ri_key`, `ri_match` and
`status`. For very large libraries, work in subsets and benchmark a
representative sample before processing a full part.

## How accurate are the predictions?

The public model combines seven networks using molecular descriptors and
fingerprints with two molecular graph networks. The phase-transfer
models estimate the difference from DB5 using descriptors of polarity
and hydrogen bonding, fingerprints, boosted trees and differences
between network predictions.

The [PubChem
snapshot](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1)
contained 387,463 numeric observations. After matching publicly
available structures, the modelling dataset comprised 74,280
connectivity groups. All records of each group stayed in one split. Of
these groups, 54,776 were allocated to training, 7,864 to model
selection, 8,813 to a connectivity test and 2,827 to a separate test of
unseen ring scaffolds. The models used median indices by phase. The
public annotations can mix RI scales. A screening rule removed values
below 35 times the number of heavy atoms before taking medians. This is
a numerical screen and cannot identify the original convention.

### Direct predictions on held-out connectivity groups

Errors are in RI units. Each row uses groups with an eligible
measurement and a valid CPU prediction. The predictor excluded four test
structures outside its supported element set. The last column shows how
mean absolute error changes when the numerical screen is omitted from
the test measurements. The unscreened sets contain 6,813, 2,764 and
1,094 groups, respectively.

| Phase | Groups | Median absolute error | Mean absolute error | 95th percentile absolute error | Unscreened mean absolute error |
|----|---:|---:|---:|---:|---:|
| DB5 | 6,719 | 7.3 | 24.5 | 95.3 | 54.1 |
| DB1 | 2,744 | 11.5 | 32.5 | 119.6 | 44.7 |
| DBWAX | 1,094 | 20.1 | 55.4 | 229.6 | 55.4 |

Large errors occur more often for unfamiliar chemistry. For the separate
test of unseen ring scaffolds the DB5 mean absolute error rose to 56.9
across 1,755 groups. Small median errors alone can therefore be
misleading when setting a hard RI tolerance.

### Phase transfer on the same compounds

The following comparison restricts each row to test compounds with
measurements on both phases. All three columns report mean absolute
errors on the same compounds within a row.

| Target | Paired groups | Structure alone | Transfer from measured DB5 | Transfer from predicted DB5 |
|----|---:|---:|---:|---:|
| DB1 | 913 | 19.1 | 14.2 | 21.5 |
| DBWAX | 548 | 55.5 | 52.4 | 56.3 |

### Interpreting uncertainty

For a direct estimate, add and subtract `DB5_half95` from `DB5_pred`, or
use the corresponding fields for another phase. Half-widths are
calibrated from held-out absolute residuals divided by the ensemble
standard deviation plus a stabilizing constant. For measured DB5
transfers the half-width is a phase-specific quantile of absolute
transfer errors. Transfers from predicted DB5 have no calibrated
interval and return `NA` for the half-width.

Calibration used a separate subset of the connectivity test groups. The
remaining DB5 observations gave 94.7% coverage (4,340 groups). On unseen
ring scaffolds coverage was 88.1%. These intervals describe average
performance in the populations evaluated. Check standards from the
relevant chemical class and column before using narrow RI windows.
