# Extract retention indices and their provenance

Extract retention indices and their provenance

## Usage

``` r
retentionIndices(x, which = NULL, phase = NULL)
```

## Arguments

- x:

  A GCMSlibrary or GCMSri object. See
  [`importRI`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md).

- which:

  Spectrum indices, or observation IDs for a GCMSri database.

- phase:

  Optional DB1, DB5, DBWAX or unknown phase filter.

## Value

A long data frame with one row per recorded index.
