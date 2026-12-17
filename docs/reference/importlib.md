# Import one or more GC-EI-MS reference libraries

Combine local spectral files and optional downloads in input order. Each
spectrum receives a global ID while retaining its source and original
record.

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
  strict = TRUE,
  icicle_parts = NULL,
  gcmsid_sets = "all",
  golm_column = "VAR5",
  download_only = FALSE
)
```

## Arguments

- files:

  Paths or download names `MACE`, `MoNA`, `Golm`, `GCMS-ID` and
  `ICICLE`. Vector names label individual inputs.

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
  with .sqlite appended for local files. With downloads the default is a
  temporary SQLite file. Reopen persistent indices with
  [`openLibrary`](https://tomwenseleers.github.io/GCMSprime/reference/readMSP.md).

- batch_size:

  Number of spectra processed at a time.

- max_spectra:

  Positive limit per input, or one limit per file.

- icicle_rows:

  Optional positive, increasing, one-based row numbers within each
  ICICLE part. Subsetting precedes max_spectra.

- cache_dir:

  Directory for reusable downloads. Use a new directory to refresh a
  snapshot. MoNA catalogue lookup requires jsonlite.

- encoding:

  Character encoding for MSP text.

- strict:

  Check declared MSP peak counts.

- icicle_parts:

  Required for the ICICLE download. Choose distinct part numbers from 0
  to 9, e.g. `c(0,3)`. Each part is about 9 to 11 GB.

- gcmsid_sets:

  Collections to download. Default `"all"` selects NIST20, HMDB,
  NP-MRD_Plants, NP-Atlas and NSLE. Use a subset for previews.

- golm_column:

  Golm alkane-index library, VAR5 (default), MDN35 or both.

- download_only:

  If TRUE, return resolved file paths without importing. Row limits
  affect import only. Downloads always contain whole files.

## Value

File paths for download_only, otherwise a `GCMSlibrary` for
[`librarySearch`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
or
[`gcmsDeco`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md).

## Details

Use
[`libraryMetadata`](https://tomwenseleers.github.io/GCMSprime/reference/libraryMetadata.md)
to inspect source, source_file, source_record (one-based within each
file), source_id, format and origin. Repeated compounds are retained.
The origin of a spectrum is separate from the origin of its retention
index. GCMS-ID and ICICLE are predictions. In MSP files, use `RI Origin`
and `RI Source` to describe the index independently of the spectrum. For
example, a predicted spectrum may have an experimental index. Fields
such as `RI DB5 Origin` and `RI DB5 Source` take precedence for that
phase. Without an explicit RI origin, a predicted spectrum retains the
default predicted index status. Other unlabelled indices remain of
unknown origin. For ICICLE import, install hdf5r. Select remote parts or
supply local HDF5. MACE and ICICLE files are checked against repository
MD5 values. Other files are checked against local checksums recorded on
first use. The 750 bins correspond to nominal masses 1 to 750. The
14-character connectivity key is stored in inchikey14, never as a full
InChIKey. The ICICLE release contains no RI. The authors used separate
AIRI predictions for RI filtering. Use ri_tolerance = Inf for an
unrestricted search. Individual MACE licence labels vary, including CC
BY-NC-SA.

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
Retrieval workflow: <https://github.com/coleygroup/icicle>.

## Examples

``` r
f <- tempfile(fileext = ".msp")
writeLines(c("Name: example", "Num Peaks: 2", "43 100; 57 20;"), f)
lib <- importlib(c(Standards = f), origin = "experimental")
libraryMetadata(lib)
#>   id    name formula  cas inchi inchikey smiles license    source source_id
#> 1  1 example    <NA> <NA>  <NA>     <NA>   <NA>    <NA> Standards      <NA>
#>         origin source_line npeaks pseudocount          source_file
#> 1 experimental           1      2          NA file447c700d2be4.msp
#>   source_record format inchikey14
#> 1             1    msp       <NA>
if (FALSE) { # \dontrun{
importlib("MoNA", max_spectra = 100)
paths <- importlib("ICICLE", icicle_parts = c(0,3), download_only = TRUE)
mix <- importlib(c("MACE", "Golm", "GCMS-ID"), gcmsid_sets = "NP-Atlas",
                 db_file = "combined.sqlite")
subset <- importlib("icicle_random_split_predictions_part00.hdf5",
                    icicle_rows = 1:1000, backend = "memory")
} # }
```
