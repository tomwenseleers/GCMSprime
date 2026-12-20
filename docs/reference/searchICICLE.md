# Search predicted EI spectra with measured retention indices

Rank distinct molecular connectivities in a reusable
[`setupICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
index. For a coupled sample batch the search runs once per shared
spectrum.

## Usage

``` r
searchICICLE(
  x,
  ri = NULL,
  index = openICICLE(),
  calibration = NULL,
  preset = c("fast", "balanced", "sensitive", "extended", "simple"),
  n_matches = 5L,
  ncores = NULL,
  extrapolate = FALSE,
  confidence = NULL,
  audit = FALSE
)
```

## Arguments

- x:

  A named intensity vector, a matrix with spectra in rows and nominal
  m/z in the column names, a `GCMSdeco` fit or a coupled `GCMSbatch`.
  Unnamed spectra must contain exactly the 518 bins 33 through 550.

- ri:

  Measured DB-5-family retention indices in query order. One per
  distinct component for a joint fit. Omit for a fit annotated by
  [`annotateRI()`](https://tomwenseleers.github.io/GCMSprime/reference/annotateRI.md).
  An `NA` leaves that component unsearched.

- index:

  The object returned by
  [`setupICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
  or
  [`openICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md).
  By default, reopen every installed part in the default index
  directory.

- calibration:

  Alternatively, an
  [RIcalibration](https://tomwenseleers.github.io/GCMSprime/reference/calibrateRI.md)
  object, or a list of these in sample order for a coupled batch.

- preset:

  Search strategy. `"fast"` is the default. `"extended"` considers more
  alternatives when a longer list matters.

- n_matches:

  Maximum distinct connectivities to report per query, 1 to 20.

- ncores:

  Number of native search threads. Defaults to physical cores where
  available. Builds without OpenMP run serially.

- extrapolate:

  Allow RI extrapolation outside the alkane anchors.

- confidence:

  Optional model fitted with
  [`calibrateICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateICICLE.md)
  on independent standards from the same population using this index and
  preset.

- audit:

  If TRUE, retain the shortlisted records and the comparison matrix for
  diagnostics or training a local ranking adjustment.

## Value

A `GCMSmatches` object. `matches` includes the query and compound
numbers, rank, `inchikey14`, SMILES, score, spectral similarities,
measured and predicted RIs and `delta_RI` (predicted minus measured).
`part` is zero-based, `source_record` is the one-based HDF5 row, and
`library_id` is `part * 1e7 + source_record`. `queries` retains all
inputs and their search status. `timings` separates screening, reading
and ranking. `counts` reports the number of pairs at successive stages.
With `audit=TRUE`, `candidates` contains the distinct retrieved library
records for each query and `evidence` holds their model covariates in
the same order.

## Details

The index covers nominal m/z 33 to 550. Test A asks whether any of the
three strongest positive query ions occurs among the five strongest
reference ions. Lower m/z breaks intensity ties. Test B compares the
highest observed positive m/z values to within four nominal units (two
for `"simple"`). Neither test needs the molecular ion.

The table gives nested absolute RI limits. Moving outwards, keep every
reference inside the inner band, require A or B in the middle band and
require A and B in the outer band. A dash means the band is absent.

|           |     |        |      |              |            |
|-----------|-----|--------|------|--------------|------------|
| Preset    | All | Either | Both | RI shortlist | Missing RI |
| fast      | –   | 60     | 300  | 96           | 8          |
| balanced  | 15  | 100    | 600  | 96           | 8          |
| sensitive | 15  | 150    | 600  | 192          | 12         |
| extended  | 15  | 150    | 600  | 512          | 12         |
| simple    | –   | 150    | –    | 96           | 0          |

Each query gets a separate list of candidates without predicted RI,
requiring A or B. For fast and extended searches, candidates beyond
position 20 in the primary list must also lie within four preliminary
score units of the leader. The extended preset adds up to 24
Stein-Scott, 30 Hellinger and 12 cosine candidates before removing
duplicate records.

A conditional logistic model first ranks compact approximations
containing up to 32 ions. A second conditional logistic model uses the
original intensities. Both models were trained on simulated queries
generated from ICICLE in-silico predicted EI spectra. The reported score
is the sum of `spectral_score` and `ri_score`. The RI term favours
agreement with precise predictions and is zero for a missing prediction
in the default model. With a local ranking adjustment the RI
contribution can also include a learned coefficient for missing
predictions. Higher scores rank first. The score has no probability
scale. Use independent standards for calibration. A connectivity match
does not resolve stereochemistry. A candidate may be missed during
screening or shortlisting, and the correct structure may be absent from
the library.

## See also

[`setupICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md),
[`calibrateICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateICICLE.md),
[`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md),
[`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)

## Examples

``` r
# An illustrative spectrum in the small, offline example library
q <- c("49"=34,"62"=100,"63"=24,"64"=32,"98"=38,"100"=24)
hits <- searchICICLE(q,ri=637,index=exampleICICLE(),ncores=1)
hits$matches[,c("rank","inchikey14","smiles","cosine","delta_RI")]
#>   rank     inchikey14    smiles    cosine  delta_RI
#> 1    1 WSLDOOZREJYCGB    ClCCCl 0.9915691  -0.31834
#> 2    2 SZIFAVKTNFCBPC     OCCCl 0.2195175  -0.83131
#> 3    3 FOCAUTSVDIKZOP O=C(O)CCl 0.0760175 189.71825
if (FALSE) { # \dontrun{
db <- openICICLE()  # after setupICICLE()
s <- c("43"=100, "57"=83, "71"=50, "85"=27, "142"=9)
hits <- searchICICLE(s, ri=1000, index=db)
hits$matches[,c("rank","inchikey14","cosine","delta_RI")]
# Reuse a joint fit after fitting an alkane ladder
hits <- searchICICLE(batch, calibration=cal, index=db)
} # }
```
