# Import and combine retention indices in SQLite

Download the complete PubChem Kovats Retention Index heading or read
NIST-style RI records locally. Multiple sources and phases can share one
database. Molecular structure blocks are skipped.

## Usage

``` r
importRI(
  source = if (is.null(sdf)) "pubchem" else "sdf",
  sdf = NULL,
  db_file = file.path(cache_dir, "retention-indices.sqlite"),
  phase = NULL,
  label = if (!is.null(sdf)) basename(sdf) else NULL,
  cache_dir = tools::R_user_dir("GCMSprime", "cache"),
  refresh = FALSE,
  batch_size = 20000L
)

openRI(db_file)

# S3 method for class 'GCMSri'
print(x, ...)
```

## Arguments

- source:

  `"pubchem"` (default), `"sdf"` or both. Supplying `sdf` alone selects
  local import without network access.

- sdf:

  Path to a local SD file with one KOVATS INDEX per record.

- db_file:

  RI database path, separate from any spectral SQLite library.

- phase:

  Optional selection of DB1, DB5, DBWAX and unknown. NULL imports all
  phases, including records without a phase assignment.

- label:

  Source label for a local file, defaulting to its basename. Use
  distinct labels for independently acquired collections.

- cache_dir:

  Directory for cached public pages and the default database.

- refresh:

  Fetch a fresh public snapshot or replace a changed local source.
  Replacement requires all phases when the source has changed.

- batch_size:

  Number of local SD records to read per batch.

- x:

  A retention-index database handle.

- ...:

  Other printing arguments.

## Value

A `GCMSri` handle with `path`, `n` and a `sources` table. Use
[`retentionIndices`](https://tomwenseleers.github.io/GCMSprime/reference/retentionIndices.md)
for observations or
[`annotateLibraryRI`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md)
to join them to reference spectra.

## Details

Reimporting unchanged phases is idempotent. Imports are transactional.
The ri_values table retains repeated observations, raw phase labels,
available method information and source identifiers. PubChem annotation
IDs are stored in source_record. CID links in ri_cids join on source and
source_record. PubChem's depositor InChIKey is extracted from SourceID.
No CID or structure lookup is required. The public heading does not
consistently distinguish RI conventions. Overlapping sources need not
represent independent measurements.

Local SD files are never sent to PubChem. Standard and supplied
InChIKeys are compared when present. A connectivity conflict is retained
for audit and excluded from annotation. Missing keys remain unassigned.
Local data stay in the database you specify, so keep private indices
outside shared directories.

## References

<https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1>

<https://chemdata.nist.gov/dokuwiki/doku.php?id=chemdata:ridatabase>

## Examples

``` r
f <- tempfile(fileext = ".sdf")
writeLines(c("Example", "M  END", ">  <KOVATS INDEX>", "1050", "",
             ">  <COLUMN CLASS>", "Semi-standard non-polar", "", "$$$$"), f)
db <- tempfile(fileext = ".sqlite")
if (all(vapply(c("DBI", "RSQLite", "jsonlite"), requireNamespace,
               logical(1), quietly = TRUE))) {
  ri <- importRI(sdf = f, db_file = db)
  retentionIndices(ri, phase = "DB5")
}
#>   id               source source_record source_id observation provider name
#> 1  1 filebb1c2a927727.sdf             1      <NA>           1      SDF <NA>
#>   inchikey reported_key key_status value            column_class phase_class
#> 1     <NA>         <NA>    missing  1050 Semi-standard non-polar         DB5
#>    convention column column_type program       origin
#> 1 unspecified   <NA>        <NA>    <NA> experimental
if (FALSE) { # \dontrun{
ri <- importRI()
ri <- importRI(source = "pubchem", db_file = "indices.sqlite")
ri <- importRI(sdf = "observations.sdf", db_file = ri$path, phase = "DB1")
} # }
```
