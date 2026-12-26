# Import one or more GC-EI-MS reference libraries

Combine local spectral files, the bundled methylalkane library and
optional downloads in input order. Each spectrum receives a global ID
while retaining its source and original record.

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
  download_only = FALSE,
  icicle_ri = TRUE
)
```

## Arguments

- files:

  Paths, `"methylalkanes"` for the bundled MSP, or the download names
  `MACE`, `MoNA`, `Golm`, `GCMS-ID` and `ICICLE`. Vector names label
  individual inputs.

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
  with .sqlite appended for local files. With bundled files or downloads
  the default is a temporary SQLite file. Reopen persistent indices with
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

  Choose distinct ICICLE part numbers from 0 to 9, e.g. `c(0,3)`. Each
  part is about 9 to 11 GB. Select parts here or set
  `options(GCMSprime.icicle_parts = 0)` once for the session before
  calling `importlib("ICICLE")`.

- gcmsid_sets:

  Collections to download. Default `"all"` selects NIST20, HMDB,
  NP-MRD_Plants, NP-Atlas and NSLE. Use a subset for previews.

- golm_column:

  Golm alkane-index library, VAR5 (default), MDN35 or both.

- download_only:

  If TRUE, return resolved file paths without importing. Row limits
  affect import only. Downloads always contain whole files.

- icicle_ri:

  Download and attach precomputed DB1, DB5 and DBWAX indices for each
  selected ICICLE part (default TRUE). This adds about 265 to 285 MB per
  part. Set FALSE to read spectra alone.

## Value

A `GCMSlibrary` for
[`librarySearch`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
or
[`gcmsDeco`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md).
With `download_only = TRUE`, the result is a vector of spectral file
paths. When ICICLE indices are included, its `icicle_ri` attribute gives
the corresponding RI paths, with `NA` for other inputs.

## Details

Use
[`libraryMetadata`](https://tomwenseleers.github.io/GCMSprime/reference/libraryMetadata.md)
to inspect source, source_file, source_record (one-based within each
file), source_id, format and origin. Repeated compounds are retained.
The origin of a spectrum is separate from the origin of its retention
index. GCMS-ID and ICICLE are predictions.

`importlib("methylalkanes")` reads 541 predicted EI spectra offline. Use
`download_only = TRUE` to obtain the installed MSP path. The 304
monomethylalkanes (8 to 38 total carbons) and 237 dimethylalkanes (8 to
25 total carbons) have DB1 and DB5 class indices. These are medians of
checked experimental PubChem observations or in silico predictions from
a separate model fitted to PubChem indices for methylalkanes. DBWAX
indices are included only for 47 compounds with accepted observations.
Use
[`retentionIndices`](https://tomwenseleers.github.io/GCMSprime/reference/retentionIndices.md)
to inspect each value's origin and source. The library is intended for
ranking candidates. Isomers can be hard to distinguish and the names
leave stereochemistry unspecified. See
[`predictRI`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md)
for prediction on other structures.

In MSP files, use `RI Origin` and `RI Source` to describe the index
independently of the spectrum. For example, a predicted spectrum may
have an experimental index. Fields such as `RI DB5 Origin` and
`RI DB5 Source` take precedence for that phase. Without an explicit RI
origin, a predicted spectrum retains the default predicted index status.
Other unlabelled indices remain of unknown origin. For ICICLE import,
install a current version of hdf5r. Select remote parts or supply local
HDF5. If the LZF filter is unavailable GCMSprime decodes the
connectivity keys directly from the stored HDF5 chunks. MACE and ICICLE
files are checked against repository MD5 values. Other files are checked
against local checksums recorded on first use. Published ICICLE files
declare 750 bins starting at m/z 0. GCMSprime imports positive masses 1
to 749. Custom files without the `spectrum_binning` attribute retain
masses 1 to 750. The 14-character connectivity key is stored in
inchikey14, never as a full InChIKey. GCMSprime pairs each original part
with its [precomputed
indices](https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1)
by source row, checking the connectivity key. Local copies of complete
published parts are recognised by checksum. Keep both files together for
offline use. For custom subsets use `icicle_ri = FALSE`. The GCMSprime
PubChem v1 model predicted each index from SMILES. No local predictor
installation is required. Inspect `ri_status` in
[`libraryMetadata`](https://tomwenseleers.github.io/GCMSprime/reference/libraryMetadata.md)
and `half95` in
[`retentionIndices`](https://tomwenseleers.github.io/GCMSprime/reference/retentionIndices.md).
A spectrum without an estimate for a phase remains available for
searches with `ri_tolerance = Inf`. Individual MACE licence labels vary,
including CC BY-NC-SA.

## References

PubChem Kovats Retention Index annotations.
<https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1>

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
#> 1 experimental           1      2          NA file74105f175ed2.msp
#>   source_record format inchikey14
#> 1             1    msp       <NA>
branched <- importlib("methylalkanes", max_spectra = 3)
retentionIndices(branched, phase = "DB5")
#>   id value phase_class column convention       origin
#> 1  1 765.0         DB5 RI_DB5    unknown experimental
#> 4  2 772.8         DB5 RI_DB5    unknown experimental
#> 7  3 767.0         DB5 RI_DB5    unknown experimental
#>                               source   raw
#> 1 PubChem ANID 304027 (median, n=65)   765
#> 4 PubChem ANID 303932 (median, n=66) 772.8
#> 7 PubChem ANID 303924 (median, n=64)   767
if (FALSE) { # \dontrun{
importlib("MoNA", max_spectra = 100)
paths <- importlib("ICICLE", icicle_parts = c(0,3), download_only = TRUE)
attr(paths, "icicle_ri")
preview <- importlib(paths[1], icicle_rows = 1:1000, backend = "memory")
head(retentionIndices(preview, phase = "DB5"))
mix <- importlib(c("MACE", "Golm", "GCMS-ID"), gcmsid_sets = "NP-Atlas",
                 db_file = "combined.sqlite")
subset <- importlib("icicle_random_split_predictions_part00.hdf5",
                    icicle_rows = 1:1000, backend = "memory")
} # }
```
