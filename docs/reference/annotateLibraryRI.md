# Add external retention indices to reference spectra

Match observations from
[`importRI`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
to a spectral library while preserving the original spectra, their
provenance and any existing indices.

## Usage

``` r
annotateLibraryRI(
  x,
  ri,
  phase = c("DB1", "DB5", "DBWAX"),
  source = NULL,
  match = c("inchikey", "connectivity"),
  method = c("median", "all"),
  missing_only = FALSE,
  convention = NULL,
  program = NULL,
  column_type = NULL,
  db_file = NULL,
  in_place = FALSE,
  batch_size = 50000L
)
```

## Arguments

- x:

  A GCMSlibrary created by
  [`importlib`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
  or
  [`openLibrary`](https://tomwenseleers.github.io/GCMSprime/reference/readMSP.md).

- ri:

  A GCMSri object, the path to its SQLite file, or the result of
  [`predictRI`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md).
  Use
  [`asPredictedRI`](https://tomwenseleers.github.io/GCMSprime/reference/asPredictedRI.md)
  to save predictions for reuse.

- phase:

  Column classes to add. Unknown phases are excluded by default.

- source:

  Optional source labels from `ri$sources`.

- match:

  Match complete InChIKeys by default. With `"connectivity"` also accept
  the first 14 characters only if exactly one eligible full key exists
  for the block. Such matches cannot resolve stereochemistry.

- method:

  Use the median per key, phase and source or retain all values.

- missing_only:

  Only add phases absent from a spectrum before this call. Defaults to
  TRUE for a prediction data frame and FALSE for an RI database.

- convention, program, column_type:

  Optional exact filters on the stored method fields, particularly
  useful for local SDF observations.

- db_file:

  For a disk-backed spectral library, a new output file. Defaults to a
  temporary copy. Not used for memory libraries.

- in_place:

  Explicitly update a disk-backed spectral library in one SQLite
  transaction, avoiding a potentially large copy.

- batch_size:

  Number of spectra per disk batch.

## Value

A GCMSlibrary. Inspect added rows with
[`retentionIndices`](https://tomwenseleers.github.io/GCMSprime/reference/retentionIndices.md).

## Details

Rows with conflicting connectivity keys, nonpositive indices, explicitly
labelled Lee indices and scale definitions are never joined. PubChem
values can mix RI conventions, so inspect their spread before relying on
a narrow tolerance. The ri_match, ri_key and ri_n fields record the
matching rule, RI key and number of original observations. For
individual observations raw records the source_record and observation
identifiers separated by a colon. Repeated calls with unchanged inputs
do not duplicate added rows. A spectral library augmented with private
measurements is also private.

## Examples

``` r
if (FALSE) { # \dontrun{
ri <- importRI()
lib <- annotateLibraryRI(importlib("MACE"), ri, phase = "DB5")
retentionIndices(lib)
} # }
```
