# Download and import the MACE EI reference library

Retrieve the conventional electron ionization spectra from Mass Spectra
for Chemical Ecology (MACE), Release 9. The separate Orbitrap file is
excluded.

## Usage

``` r
readMACE(cache_dir = tools::R_user_dir("GCMSprime", "cache"))
```

## Arguments

- cache_dir:

  Directory for the original `04_MACE_r9.mspec` file. Created if needed.
  The default is the per-user GCMSprime cache.

## Value

An in-memory `GCMSlibrary` for
[`librarySearch`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
or
[`gcmsDeco`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md).

## Details

The first call downloads about 1.1 MB from TU Braunschweig. Subsequent
calls reuse the file offline after checking the repository MD5. A
mismatched file is left untouched. Move it aside or choose a new
directory. For offline installation, copy the original file into
`cache_dir`.

The 803 experimental spectra have 794 distinct full InChIKeys. The 424
spectra with positive indices supply 469 phase-specific entries. The
normalized metadata use the complete key for one record with two
InChIKey fields. Original fields and contributor credits remain
available via `libraryMetadata(x, raw = TRUE)`.

The repository lists CC BY-SA 4.0. Individual spectrum labels vary,
including CC BY-NC-SA. Check the original terms before reuse.

## References

Stefan Schulz and Anton Moellerke (2026). MACE - Mass Spectra for
Chemical Ecology (Release 9).
[doi:10.24355/dbbs.084-202608061011-0](https://doi.org/10.24355/dbbs.084-202608061011-0)
.

## See also

[`readMSP`](https://tomwenseleers.github.io/GCMSprime/reference/readMSP.md),
[`retentionIndices`](https://tomwenseleers.github.io/GCMSprime/reference/retentionIndices.md)

## Examples

``` r
if (FALSE) { # \dontrun{
mace <- readMACE()
libraryMetadata(mace, which = 1L)
retentionIndices(mace, phase = "DB5")
} # }
```
