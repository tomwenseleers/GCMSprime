# Save predicted indices in a separate SQLite retention-index database

Store the estimates returned by
[`predictRI`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md)
for later use with
[`openRI`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
and
[`annotateLibraryRI`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md).

## Usage

``` r
asPredictedRI(predictions, db_file = tempfile(fileext = ".sqlite"))
```

## Arguments

- predictions:

  A data frame returned by
  [`predictRI`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md).

- db_file:

  New local SQLite file. The default is temporary.

## Value

A `GCMSri` database handle. Only predicted values are written. A
supplied DB5 input is excluded. Source labels retain the model version,
distinguish direct prediction from transfer and record the origin of the
starting index for transfers.

## Details

Repeated estimates for the same full InChIKey and phase are collapsed if
the method agrees and the values differ by at most 0.01 RI units.
Resolve larger differences before exporting. For a one-off annotation
pass the predictions directly to
[`annotateLibraryRI`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md).
SQLite storage requires DBI, RSQLite and jsonlite.

## Examples

``` r
if (FALSE) { # \dontrun{
pred <- predictRI(smiles = c("CCCCCCCC", "CCCCCCCCC"))
model_ri <- asPredictedRI(pred, "predictions.sqlite")
retentionIndices(model_ri)
} # }
```
