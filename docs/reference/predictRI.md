# Predict retention indices from SMILES or InChI

Estimate DB5, DB1 and DBWAX phase-class indices on the local CPU using
networks fitted to public PubChem observations. Run
[`setupRI`](https://tomwenseleers.github.io/GCMSprime/reference/setupRI.md)
once before prediction, or supply an existing interpreter and model
file.

## Usage

``` r
predictRI(
  smiles = NULL,
  inchi = NULL,
  DB5 = NULL,
  phase = c("DB5", "DB1", "DBWAX"),
  method = c("auto", "direct", "transfer"),
  id = NULL,
  DB5_origin = "experimental",
  python = getOption("GCMSprime.python"),
  model_file = getOption("GCMSprime.ri_model"),
  cache_dir = tools::R_user_dir("GCMSprime", "cache")
)
```

## Arguments

- smiles, inchi:

  Character vectors of SMILES strings or InChIs. Supply at least one
  vector. Use `NA` or empty strings for missing entries. If a row has
  both identifiers they must yield the same full InChIKey.

- DB5:

  Optional numeric vector of DB5 indices, one per input. Use `NA` where
  a value is unavailable. Supplied indices are returned in `input_DB5`
  and are never copied into `DB5_pred`.

- phase:

  One or more column classes, `DB5`, `DB1` or `DBWAX`. Hyphens and
  differences in case are accepted.

- method:

  For DB1 and DBWAX, `"auto"` uses a transfer model when a DB5 value is
  supplied and a direct prediction otherwise. `"direct"` always uses the
  structure alone. `"transfer"` replaces missing DB5 inputs with
  predicted DB5 values before conversion. DB5 predictions are always
  computed directly from the structure.

- id:

  Optional vector of labels in input order. Repeated labels are allowed.

- DB5_origin:

  Origin of supplied DB5 values. Use `"experimental"` (default),
  `"predicted"` or `"unknown"`. Supply one label for all inputs or one
  per row. Only experimental inputs receive a calibrated interval for
  the phase transfer.

- python, model_file:

  Optional paths to a configured Python interpreter and the verified
  model file. Defaults use the
  [`setupRI`](https://tomwenseleers.github.io/GCMSprime/reference/setupRI.md)
  cache.

- cache_dir:

  User cache containing the model and Python environment.

## Value

A data frame with class `GCMSriPrediction`. Each input has one row,
including invalid structures. For each requested phase the suffixes
`_pred`, `_origin`, `_method` and `_half95` give the estimate, predicted
origin, calculation method and approximate 95 percent interval
half-width in RI units. The half-width is missing for conversions from a
DB5 value of predicted or unknown origin. See
[`annotateLibraryRI`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md)
and
[`asPredictedRI`](https://tomwenseleers.github.io/GCMSprime/reference/asPredictedRI.md)
for using the estimates in a library.

## Details

Prediction makes no network requests. Identifiers are passed through
temporary local files, removed when the call finishes. The models
describe broad stationary-phase classes. An individual instrument,
column or temperature program may yield different indices.

The model combines seven descriptor and fingerprint networks with two
graph networks. The phase transfers use polarity descriptors, structure
fingerprints and differences between network estimates. Direct intervals
use held-out absolute residuals scaled by ensemble dispersion. Intervals
for transfers from measured DB5 use a phase-specific residual quantile.
These are marginal uncertainty estimates. Coverage can change for new
chemical classes.

The predictor accepts single, connected carbon-containing molecules with
2 to 100 heavy atoms from B, C, N, O, F, Si, P, S, Cl, As, Se, Br and I.
Check `status` for failures or formal charges. Isotope labels, radicals
and disconnected fragments are excluded.

## References

PubChem Kovats Retention Index annotations.
<https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1>

## Examples

``` r
if (FALSE) { # \dontrun{
setupRI()
pred <- predictRI(smiles = c("CCCCCCCC", NA),
                  inchi = c(NA, "InChI=1S/C3H6O/c1-3(2)4/h1-2H3"),
                  DB5 = c(800, NA))
pred[, c("DB5_pred", "DB1_pred", "DB1_method", "DBWAX_pred")]
} # }
```
