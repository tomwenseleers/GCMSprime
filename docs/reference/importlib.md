# Import one or more GC-EI-MS reference libraries

Combine local spectral files and the optional MACE EI download in input
order. Each spectrum receives a global ID while retaining its source and
original record.

## Usage

``` r
importlib(
  files,
  format = "auto",
  source = names(files),
  origin = "auto",
  backend = c("auto", "memory", "sqlite"),
  db_file = NULL,
  batch_size = 1000L,
  max_spectra = Inf,
  icicle_rows = NULL,
  cache_dir = tools::R_user_dir("GCMSprime", "cache"),
  encoding = "UTF-8",
  strict = TRUE
)
```

## Arguments

- files:

  Character vector of paths. Use `"MACE"` to retrieve the
  checksum-verified conventional EI release. Names can label individual
  inputs.

- format:

  One format or one per input. `"auto"` detects MSP (including NIST,
  OpenChrom, MoNA and Golm exports), MACE, GCMS-ID CSV and ICICLE HDF5.
  Explicit choices are `msp`, `nist`, `openchrom`, `mona`, `golm`,
  `mace`, `gcmsid` and `icicle`.

- source:

  Optional unique display labels, one per file.

- origin:

  One value or one per input. Use `auto`, `experimental`, `predicted` or
  `unknown`. Auto uses recognized source conventions and explicit
  spectrum origin tags. Unlabelled generic MSP remains unknown.

- backend:

  Storage type, `auto`, `memory` or `sqlite`. Auto selects SQLite for
  inputs totalling over 100 MB or when db_file is given.

- db_file:

  Path for a new SQLite library. Defaults to the first local input path
  with .sqlite appended. Reopen with
  [`openLibrary`](https://tomwenseleers.github.io/GCMSprime/reference/readMSP.md).

- batch_size:

  Number of spectra processed at a time.

- max_spectra:

  Positive limit per input, or one limit per file.

- icicle_rows:

  Optional positive, increasing, one-based row numbers within each
  ICICLE part. Subsetting precedes max_spectra.

- cache_dir:

  MACE download directory, see
  [`readMACE`](https://tomwenseleers.github.io/GCMSprime/reference/readMACE.md).

- encoding:

  Character encoding for MSP text.

- strict:

  Check declared MSP peak counts.

## Value

A `GCMSlibrary` for
[`librarySearch`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
or
[`gcmsDeco`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md).

## Details

Use
[`libraryMetadata`](https://tomwenseleers.github.io/GCMSprime/reference/libraryMetadata.md)
to inspect source, source_file, source_record (one-based within each
file), source_id, format and origin. Repeated compounds are retained.
The origin of a spectrum is separate from the origin of its retention
index. GCMS-ID and ICICLE are predictions. For ICICLE, install the hdf5r
package and supply local HDF5 parts. The 750 bins correspond to nominal
masses 1 to 750. The 14-character connectivity key is stored in
inchikey14, never as a full InChIKey. No RI is supplied. Use
ri_tolerance = Inf for an unrestricted search. Individual MACE licence
labels vary, including CC BY-NC-SA.

## References

<https://www.nist.gov/srd/nist-standard-reference-database-1a>

<https://www.openchrom.net/>,
<https://mona.fiehnlab.ucdavis.edu/downloads>,
<http://gmd.mpimp-golm.mpg.de/download/>

Schulz and Moellerke (2026), MACE Release 9.
[doi:10.24355/dbbs.084-202608061011-0](https://doi.org/10.24355/dbbs.084-202608061011-0)
.

GCMS-ID (2024).
[doi:10.1093/nar/gkae425](https://doi.org/10.1093/nar/gkae425) .
<https://gcms-id.ca/downloads>

Lederbauer, Wang and Coley (2026), ICICLE.
[doi:10.1021/acs.analchem.6c06136](https://doi.org/10.1021/acs.analchem.6c06136)
. Predicted PubChem spectra:
[doi:10.5281/zenodo.22854374](https://doi.org/10.5281/zenodo.22854374) .

## Examples

``` r
f <- tempfile(fileext = ".msp")
writeLines(c("Name: example", "Num Peaks: 2", "43 100; 57 20;"), f)
lib <- importlib(c(Standards = f), origin = "experimental")
libraryMetadata(lib)
#>   id    name formula  cas inchi inchikey smiles license    source source_id
#> 1  1 example    <NA> <NA>  <NA>     <NA>   <NA>    <NA> Standards      <NA>
#>         origin source_line npeaks pseudocount         source_file source_record
#> 1 experimental           1      2          NA file9b6c50f5566.msp             1
#>   format inchikey14
#> 1    msp       <NA>
if (FALSE) { # \dontrun{
mix <- importlib(c("MACE", "Golm.msp", "NP-Atlas.csv"),
                 db_file = "combined.sqlite")
subset <- importlib("icicle_random_split_predictions_part00.hdf5",
                    icicle_rows = 1:1000, backend = "memory")
} # }
```
