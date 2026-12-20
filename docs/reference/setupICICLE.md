# Set up or reopen an indexed ICICLE spectral library

Download and index the requested ICICLE EI predictions and matching
GCMSprime retention indices once. Reopen the index in a later R session
without downloading or converting any data. Run `exampleICICLE()` for an
offline example with the first 256 predictions from part 00.

## Usage

``` r
setupICICLE(
  parts = 0L,
  cache_dir = tools::R_user_dir("GCMSprime", "cache"),
  index_dir = icicle_directory(cache_dir),
  ncores = NULL,
  quiet = FALSE
)

openICICLE(index_dir = icicle_directory(), parts = NULL)

exampleICICLE()

# S3 method for class 'ICICLEindex'
print(x, ...)
```

## Arguments

- parts:

  Zero-based part numbers, for example `0` or `0:9`. The string `"all"`
  selects all ten parts. `openICICLE()` uses every locally indexed part
  when `parts = NULL`.

- cache_dir:

  Folder for the original HDF5 downloads. This is the same cache used by
  [`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md).

- index_dir:

  Directory for paired SQLite and compact index files. Defaults to the
  `icicle-index` subdirectory of the GCMSprime cache. Set
  `options(GCMSprime.icicle_dir = "...")` to use a different drive.

- ncores:

  Number of native threads for building the index.

- quiet:

  Suppress setup progress messages.

- x:

  An ICICLE index.

- ...:

  Additional print arguments.

## Value

An `ICICLEindex` containing paths, part numbers and record counts. Pass
it to
[`searchICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md)
or
[`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md).

## Details

The default builds part 00 only. Allow about 24 GB of free disk space
for this part or 230 GB for all ten parts including the source
downloads. Setup requires the optional package hdf5r. Searching an
existing index uses compiled code included with GCMSprime. No Python
installation, spectral prediction model, internet connection or original
HDF5 files are needed for a search. Keep both files of each indexed part
together.

Each part is verified before use. If setup is interrupted, rerun the
same command to reuse completed parts. A shorter selection of parts
searches a smaller set of structures. The index covers nominal m/z 33 to
550 and DB-5-family retention indices. Use
[`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
for custom mass ranges or other column classes.

## References

Lederbauer M, Wang R and Coley CW (2026). Fragment-Grounded Neural
Simulation of Electron Ionization Mass Spectra at Library Scale.
[doi:10.1021/acs.analchem.6c06136](https://doi.org/10.1021/acs.analchem.6c06136)
. Predictions at
[doi:10.5281/zenodo.22854374](https://doi.org/10.5281/zenodo.22854374) .

## Examples

``` r
db <- exampleICICLE()
sum(db$rows)
#> [1] 256
if (FALSE) { # \dontrun{
install.packages("hdf5r")
db <- setupICICLE()            # first part, once
db <- openICICLE()             # later, offline
db <- setupICICLE(parts=0:9)   # optional full library
} # }
```
