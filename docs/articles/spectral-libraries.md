# Spectral library import

## Combine measured and predicted spectra

Use
[`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
for a single library or a mixture of measured and predicted EI spectra.
Combine file paths and download names in one vector. GCMSprime caches
the original spectral files for offline use. The recognized downloads
are `"MACE"`, `"MoNA"`, `"Golm"`, `"GCMS-ID"` and `"ICICLE"`.

``` r

library(GCMSprime)
mace <- importlib("MACE")
lib <- importlib(c("MACE", "MoNA", "Golm", "GCMS-ID"),
                 gcmsid_sets = "NP-Atlas", golm_column = "VAR5",
                 db_file = "combined.sqlite")
# In later sessions
lib <- openLibrary("combined.sqlite")
libraryMetadata(lib, which = 1:3)
```

GCMSprime records the source file, original record number, identifiers
and experimental or predicted origin of each spectrum. A generic MSP
export without evidence of origin is labelled `unknown`. Each spectrum
remains searchable even when other sources contain the same compound.

| Library or export | Input | Reference |
|----|----|----|
| NIST EI and OpenChrom exports | MSP text | [NIST SRD 1A](https://www.nist.gov/srd/nist-standard-reference-database-1a), [OpenChrom](https://www.openchrom.net/) |
| Golm and MoNA | Automatic download or GC-MS MSP text | [Golm Metabolome Database](http://gmd.mpimp-golm.mpg.de/download/), [MoNA](https://mona.fiehnlab.ucdavis.edu/downloads) |
| MACE Release 9 | `"MACE"` or local EI .mspec | [Schulz and Möllerke (2026)](https://doi.org/10.24355/dbbs.084-202608061011-0) |
| GCMS-ID predictions | Selected downloads or extracted CSV | [Paper](https://doi.org/10.1093/nar/gkae425), [downloads](https://gcms-id.ca/downloads) |
| ICICLE in-silico predicted EI spectra | Selected or local HDF5 parts, optional `hdf5r` | [Lederbauer et al. (2026)](https://doi.org/10.1021/acs.analchem.6c06136), [Zenodo data](https://zenodo.org/records/22854374), [code](https://github.com/coleygroup/icicle) |
| GCMSprime methylalkanes | `"methylalkanes"` or [bundled MSP](https://raw.githubusercontent.com/tomwenseleers/GCMSprime/master/GCMSprime/inst/extdata/methylalkanes.msp) | Predicted EI spectra. Checked [PubChem RI annotations](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1) and phase-specific estimates |

The combination of `source` and `source_record` locates an input
spectrum. The global `id` is its position in the combined library.
`source_id` holds the supplied identifier when available. `source_file`
preserves the filename even if you assign a shorter display label. For
example, use
`importlib(c(Lab = "lab.msp", Atlas = "NP-Atlas.csv"), origin = c("experimental", "auto"))`.
Use unique labels when importing files with the same basename.

NIST and Golm EI exports are treated as experimental by default. File
names such as `Golm.msp`, recognizable metadata and explicit spectrum
origin tags help distinguish MSP sources. For ambiguous exports specify
a known format or origin explicitly. OpenChrom identifies the converter,
and a generic export may contain predictions. GCMS-ID and ICICLE are
always predicted. The measured or predicted status of a spectrum is
independent of the status of its retention index. Examine both in the
ranked results.

In an MSP file, use `RI Origin` and `RI Source` when you know how an
index was obtained. A predicted EI spectrum can carry a measured RI. For
example, the following synthetic record includes two phases.

``` text
Name: Demonstration
Spectrum Origin: predicted
RI_DB5: 1200
RI_DBWAX: 1700
RI DB5 Origin: experimental
RI DB5 Source: Standard mixture
RI DBWAX Origin: predicted
RI DBWAX Source: Example model
Num Peaks: 2
43 100; 57 70;
```

A phase-specific field overrides a record-wide RI field. An explicit
`unknown` or conflicting origin labels leave the RI origin unknown. With
no RI origin field, indices on predicted spectra default to predicted.
Other unlabelled indices have unknown origin.
[`libraryMetadata()`](https://tomwenseleers.github.io/GCMSprime/reference/libraryMetadata.md)
reports the spectrum source and
[`retentionIndices()`](https://tomwenseleers.github.io/GCMSprime/reference/retentionIndices.md)
reports the RI source.

``` r

hits <- librarySearch(query, lib, ri_tolerance = Inf)
hits$matches[, c("query", "rank", "name", "source", "source_record",
                 "origin", "ri_origin", "score")]
```

Here `query` is a numeric matrix with one spectrum per row and nominal
masses as column names. A high score gives a candidate identification.
Predictions alone cannot confirm a compound’s identity.

## Search the bundled methylalkane library

``` r

library(GCMSprime)
branched <- importlib("methylalkanes")
meta <- libraryMetadata(branched)
indices <- retentionIndices(branched)
table(meta$origin)
table(indices$phase_class, indices$origin)

# Combine the predictions with your standards or locate the installed MSP
mixed <- importlib(c(Standards = "lab.msp", Branched = "methylalkanes"))
path <- importlib("methylalkanes", download_only = TRUE)
```

The [MSP
file](https://raw.githubusercontent.com/tomwenseleers/GCMSprime/master/GCMSprime/inst/extdata/methylalkanes.msp)
ships with GCMSprime. It contains 304 monomethylalkanes with 8–38 total
carbon atoms and 237 dimethylalkanes with 8–25. The selection covers a
subset of the possible branch positions. All 541 EI spectra are **in
silico predictions**. No download or Python installation is needed to
search them.

| Phase class | Experimental PubChem medians | Predicted indices | Missing |
|----|---:|---:|---:|
| DB1, standard nonpolar | 311 | 230 | 0 |
| DB5, semistandard nonpolar | 243 | 298 | 0 |
| DBWAX, standard polar | 47 | 0 | 494 |

The experimental values are medians of 3,578 observations in the
[PubChem Kovats Retention Index
annotations](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1).
Each experimental RI source gives the public annotation identifier
(ANID) and observation count. The match requires the full InChIKey with
unspecified stereochemistry and a consistent compound name or verified
synonym. The screen also checks the RI against the parent-chain and
total carbon counts and excludes discordant pairs. These classes pool
measurements from different columns and temperature programs.

For missing DB1 and DB5 values, a separate methylalkane model fitted to
PubChem estimates the deviation from 100 times the parent-chain carbon
count. The estimate is the median of a robust regression, a boosted-tree
model and an additive model of branch effects. There were too few
suitable polar observations to estimate missing DBWAX values reliably.
The MSP fields `RI DB5 Origin` and `RI DB5 Source`, and their
counterparts for the other phases, keep the evidence for each RI
separate from the EI prediction.

For the library members with a checked experimental index, the following
errors were obtained by withholding entire carbon counts. The reported
errors compare estimates with PubChem medians in RI units. These are
cross-validation results used to compare models. Accuracy for compounds
without an experimental RI is less certain, especially for
dimethylalkanes.

| Phase | Branches | Compounds | Median absolute error | Mean absolute error |
|-------|----------|----------:|----------------------:|--------------------:|
| DB1   | One      |       262 |                   1.0 |                 1.3 |
| DB1   | Two      |        49 |                   2.6 |                 3.5 |
| DB5   | One      |       208 |                   1.5 |                 2.4 |
| DB5   | Two      |        35 |                   2.9 |                 6.2 |

### Compare two positional isomers

The DB5 indices for 9-methylnonacosane and 10-methylnonacosane differ by
just 0.9 units. The first is a PubChem median, the second a prediction.
This difference is smaller than the typical prediction error. In the
predicted spectra the most informative pairs move from m/z 140/141 and
308/309 to 154/155 and 294/295 when the branch moves one carbon along
the chain. The mirror plot shows the same mass range for the two
spectra.

![Mirror plot of two predicted methylalkane EI spectra with nearly equal
DB5 indices and different branch-specific
ions.](spectral-libraries_files/figure-html/methylalkane-isomers-1.png)

### What the spectra can distinguish

The EI model predicts relative ion intensities from carbon count, branch
positions, possible bond cleavages and neutral losses. It restores
isotope envelopes at nominal mass resolution. Peaks span m/z 41 through
M+2 and are retained from 0.1 on a base-peak scale of 1,000. The
molecular structures used to generate the names and keys have
unspecified stereochemistry.

In five-fold cross-validation, all isomers with the same total number of
carbons were held out together. For 162 reference spectra the median
cosine of square-root intensities was 0.985. Weighting each transformed
intensity by `(m/z)^1.5` gave a median cosine of 0.966. For the 139
queries with a checked DB5 measurement, EI alone placed the correct
candidate first in 122 searches across 541 candidates. Adding RI raised
this to 134 of 139. The analogous DB1 results were 129 and 142 of 146.

In this comparison every candidate RI was predicted without fitting on
the query’s carbon count. The joint score was 50s - 2\log\[1+(\Delta
RI/10)^2/3\], with s the weighted cosine. This benchmark used a fixed
score for methylalkanes. The scale of 10 RI units is specific to this
comparison. In a standard
[`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
call, `ri_tolerance` filters candidates before spectral ranking. Treat a
high-ranking isomer as a candidate and confirm branch placement
independently where possible.

For other chemical classes, see [Predict retention indices from
structures](https://tomwenseleers.github.io/GCMSprime/articles/retention-prediction.md).

## Download selected collections

``` r

mona <- importlib("MoNA", max_spectra = 100)
golm <- importlib("Golm", golm_column = c("VAR5", "MDN35"))
csv <- importlib("GCMS-ID", gcmsid_sets = c("HMDB", "NP-Atlas"),
                 download_only = TRUE)
```

MoNA uses the GC-MS MSP export listed in its current catalogue. Install
`jsonlite` for the first lookup. Golm defaults to VAR5 with alkane
indices. MDN35 indices keep their column label and have no automatic DB5
assignment. GCMS-ID downloads all five sets by default. Select any
combination of `NIST20`, `HMDB`, `NP-MRD_Plants`, `NP-Atlas` and `NSLE`.
When one name expands to multiple files, each file retains its own
source label.

`download_only = TRUE` returns the local paths without building a
library. The cache defaults to
`tools::R_user_dir("GCMSprime", "cache")`. Supply a different
`cache_dir` for a fresh snapshot. GCMSprime verifies MACE and ICICLE
against published MD5 values. For changing releases, it records a local
checksum after the first successful extraction and checks it on reuse.
If a server is unavailable, pass a trusted local file directly or copy
the extracted file into the cache using the filename given in the error.
For a reusable SQLite index specify a new `db_file`. Automatic SQLite
storage for downloads otherwise uses a temporary file.

## Select ICICLE in-silico predicted EI spectra for download or local import

For **indexed DB-5 searches**, use `db <- setupICICLE()` once and
`db <- openICICLE()` in later sessions. Search with
`searchICICLE(fit, index=db)`. See the [offline example and full-library
tutorial](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.md).
The importer below gives access to individual spectra and all three RI
column classes.

The [ICICLE PubChem release](https://doi.org/10.5281/zenodo.22854374)
contains 87,260,988 predicted EI spectra in ten HDF5 files. For each
part you choose,
[`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
automatically downloads the corresponding [GCMSprime retention
indices](https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1).
These are direct predictions from SMILES using the [GCMSprime PubChem v1
model](https://tomwenseleers.github.io/GCMSprime/articles/retention-prediction.md).
You can use them without installing Python or running
[`setupRI()`](https://tomwenseleers.github.io/GCMSprime/reference/setupRI.md).

``` r

install.packages("hdf5r")  # once
preview <- importlib("ICICLE", icicle_parts = 0, icicle_rows = 1:1000,
                     backend = "memory")
table(libraryMetadata(preview)$ri_status)
db5 <- retentionIndices(preview, phase = "DB5")
head(db5[, c("id", "value", "half95", "origin", "source")])
```

**Download size.** Each part takes 9–11 GB for the spectra plus 265–285
MB for the indices. The first call downloads both files in full and
caches them. `icicle_rows` selects increasing, one-based row numbers
within each part. `max_spectra` limits the number imported per file
after row selection. Choose parts explicitly from 0 to 9. Use
`icicle_parts = 0:9` for the entire collection (about 103 GB before
indexing). For a large import, specify a new `db_file` to keep the
SQLite index and allow extra disk space for the uncompressed records and
search indices. If you regularly use the same parts, set
`options(GCMSprime.icicle_parts = c(0, 3))` once per R session. Then
`importlib("ICICLE")` uses those parts. An explicit `icicle_parts`
argument takes precedence.

``` r

# Download without building the index
paths <- importlib("ICICLE", icicle_parts = c(0, 3), download_only = TRUE)
attr(paths, "icicle_ri")

# Reuse both parts and keep the selected spectra in a searchable database
candidates <- importlib(paths, icicle_rows = c(5, 23, 100),
                        db_file = "candidates.sqlite")
retentionIndices(candidates, phase = "DBWAX")
```

**Matching the records.** The original files use LZF compression for the
connectivity keys. GCMSprime 0.1.0.9024 and later can read these keys
with the current Windows build of `hdf5r` without a separate compression
plug-in. For offline use keep the two original files for each part
together and pass the spectral file to
[`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md).
The import checks the file sizes and MD5 checksums, then matches the
original part and row and checks each 14-character connectivity key.
Several stereoisomers can share a key. Each keeps its own record. The
original positions remain available as `source_file` and `source_record`
in
[`libraryMetadata()`](https://tomwenseleers.github.io/GCMSprime/reference/libraryMetadata.md).
Set `icicle_ri = FALSE` to import spectra alone, for example when using
a reordered copy of the original file.

**Coverage and uncertainty.** Of the 87,260,988 spectra, 86,872,053
(99.55%) have estimates for all three phases. The separate counts are
86,874,803 for DB1, 86,874,798 for DB5 and 86,872,054 for DBWAX. All
these values have `origin = "predicted"`. The `half95` column gives the
half-width of the model’s 95% prediction interval in RI units. For
example, the interval for a DB5 estimate is `value - half95` to
`value + half95`. The [model
validation](https://tomwenseleers.github.io/GCMSprime/articles/retention-prediction.html#how-accurate-are-the-predictions)
describes the calibration data. Check `ri_status` for exclusions and for
structures with formal charges, as some may be unsuitable for GC.

**Searching.**
[`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
reports `ri_prediction_status` and `ri_half95` for matches with these
predictions. The search uses the requested `ri_tolerance`. A narrow
tolerance can discard a true match if the prediction error is large.
Spectra without a prediction for the chosen phase remain in the library.
Use `ri_tolerance = Inf` for a spectral search that includes them. In
[`librarySearchEvidence()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearchEvidence.md),
`ri_status` tells you whether the reference index agrees with the query.
The separate `ri_prediction_status` describes the prediction for the
reference structure.

The [published HDF5 files](https://doi.org/10.5281/zenodo.22854374)
declare 750 bins starting at m/z 0 in the `spectrum_binning` attribute.
GCMSprime skips the zero bin and reads m/z 1 through 749. If you
imported these files with GCMSprime 0.1.0.9024 or earlier, rebuild the
library from the cached HDF5 files to correct a one-unit shift in the
ion masses. The predicted retention indices are unaffected. For custom
files without this attribute, the assumed range is m/z 1 through 750.
SMILES serves as the display name. The original `inchikey14` is
available alongside SMILES. ICICLE provides no full InChIKey. To inspect
nominal molecular weight and fragment count use
`libraryMetadata(preview, which = 1, raw = TRUE)`.

## Prepare vendor exports

GCMSprime can use **Agilent ChemStation (`.L`) and Shimadzu MS Database
(`.spc`)** libraries, including vendor-formatted editions of NIST. First
export the library from OpenChrom as a NIST text file (`.msp`), then
import that file with
[`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md).
If you already have an `.msp` file, go straight to [Import the MSP file
in R](#import-the-msp-file-in-r).

## Download the MACE EI library

[Mass Spectra for Chemical Ecology, Release
9](https://doi.org/10.24355/dbbs.084-202608061011-0) by Stefan Schulz
and Anton Möllerke (2026) covers natural products including terpenoids,
pheromones and nonpolar lipids. Call `importlib("MACE")` to download
only the conventional EI file (1.1 MB). Installation and package loading
require no MACE download.

``` r

library(GCMSprime)
mace <- importlib("MACE")
meta <- libraryMetadata(mace)
length(unique(meta$inchikey))  # 794 distinct full keys across 803 spectra
table(meta$license, useNA = "always")
table(retentionIndices(mace)$phase_class)
```

For offline use, the function checks the cached file against the
repository MD5 checksum on every call. To prepopulate a cache, place the
unmodified
[04_MACE_r9.mspec](https://leopard.tu-braunschweig.de/api/v2/objects/dbbs_mods_00080193/derivates/dbbs_derivate_00058143/contents/04_MACE_r9.mspec)
in a directory and pass that directory to
`importlib("MACE", cache_dir = "my-cache")`. If verification fails, move
the suspect file aside and call the function again.

The 424 spectra with positive RIs have 469 phase-specific values,
including 376 in the DB5 class. Import the original file again if you
indexed it with a version older than 0.1.0.9020, which could miss phases
on multi-index lines. For a first pass, search all spectra by setting
`ri_tolerance = Inf`. For a DB5 analysis with calibrated query indices,
a finite tolerance restricts the search to compatible references. Here
`query` is a matrix with spectra in rows and nominal masses as column
names.

``` r

hits <- librarySearch(query, mace, ri_tolerance = Inf)
filtered <- librarySearch(query, mace, ri = query_ri, phase = "DB5",
                          ri_tolerance = 30)
```

The repository lists CC BY-SA 4.0. The spectrum comments include 14 CC
BY-NC-SA labels and one record without a licence label. Review the
original terms and contributor credits before reuse. Inspect the
original fields with `libraryMetadata(mace, which = 1L, raw = TRUE)`.
GCMSprime retains both InChIKey fields for one record with a truncated
key and uses the complete key in `meta$inchikey`.

## Convert an Agilent or Shimadzu library with OpenChrom

Install OpenChrom from the [OpenChrom download
page](https://www.openchrom.net/download) or use the command for your
operating system.

| Operating system    | Install command                                   |
|---------------------|---------------------------------------------------|
| Windows (WinGet)    | `winget install --id Lablicate.OpenChrom --exact` |
| Linux with Snap     | `sudo snap install openchrom`                     |
| macOS with Homebrew | `brew install --cask openchrom`                   |

1.  Start OpenChrom. When the **Vendor plugins missing** prompt asks
    whether to install converter plug-ins, choose **Yes**.
2.  Select **Agilent ChemStation GC-MS** for an Agilent library or
    **Shimadzu MS Database** for a Shimadzu library. You can select
    both. Install the selected converters and restart OpenChrom.
3.  Open **Data Analysis**. In its file browser, navigate to the library
    and double-click the Agilent `.L` library (which may appear as a
    folder) or the Shimadzu `.spc` database file.
4.  With the library open, choose **File → Save As…**. Select the NIST
    text (`*.msp`) output format and save the file, for example as
    `library.msp`.

## Import the MSP file in R

For a full NIST library, run
[`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
once to create a SQLite database. GCMSprime imports spectra in batches
and keeps their raw peaks, chemical identifiers and retention-index
annotations together.

``` r

library(GCMSprime)
lib <- importlib("library.msp", backend = "sqlite", db_file = "library.sqlite")
```

In later sessions, reopen the database and inspect a spectrum and its
available retention indices.

``` r

lib <- openLibrary("library.sqlite")
libraryMetadata(lib, which = 1L)
spectra(lib, which = 1L, nominal = TRUE, normalize = "l2")
retentionIndices(lib, which = 1L)
```

For a small MSP file, `importlib("library.msp", backend = "memory")`
keeps the library in memory. Matrix rows identify mass values and
columns identify library spectra. Raw extraction with `format="list"`
preserves the input mass/intensity arrays, including duplicate masses.
Sparse extraction sums duplicate masses. Nominal binning and
normalization are explicit choices.

## Source formats

- For MSP files exported by OpenChrom, repeated `Synon` and `Comments`
  tags and unknown fields remain available with
  `libraryMetadata(lib, raw=TRUE)`.
- [MoNA](https://mona.fiehnlab.ucdavis.edu/downloads) provides
  NIST-compatible MSP exports, including its GC-MS collection. Those
  exports use
  [`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md).
- [Golm](http://gmd.mpimp-golm.mpg.de/download/) MSP exports use the
  same interface. Source-specific annotations remain in the raw
  metadata; column and index conventions should be verified from the
  library’s accompanying metadata.
- [GCMS-ID](https://gcms-id.ca/downloads) provides predicted spectra and
  retention indices as CSV archives. After extraction, use
  `importlib("NP-Atlas.csv", backend="sqlite", db_file="NP-Atlas.sqlite")`.
  Their predicted origin is recorded explicitly.

## Import a common retention-index database

Install `DBI`, `RSQLite` and `jsonlite`. Without arguments,
[`importRI()`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
retrieves every page of the [PubChem Kovats Retention Index
heading](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1).
The first call caches the public pages and creates an indexed SQLite
file in the user cache. Use `refresh = TRUE` to replace the public
snapshot. Use
[`openRI()`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
to reopen a database without accessing the network.

``` r

ri <- importRI(source = "pubchem", db_file = "indices.sqlite")
ri$sources
ri <- openRI("indices.sqlite")
head(retentionIndices(ri, phase = "DB5"))
```

The public snapshot checked on 17 December 2026 contained 387,463
numeric observations for 79,969 source InChIKeys across 80 pages. The
importer preserves the source key, including annotations without a
linked CID. The SQLite table `ri_values` holds each observation once.
Join `ri_cids` by `source` and `source_record` when you need the PubChem
links. There can be several measurements per compound and multiple links
per annotation. A CID join can change row counts.

The [NIST retention-index
database](https://chemdata.nist.gov/dokuwiki/doku.php?id=chemdata:ridatabase)
uses several index conventions. The SDF reader streams one record per
measurement and reads KOVATS INDEX, COLUMN CLASS, INCHIKEY or
StdInChIKey and the available experimental metadata. This example
appends two phases to the same database. Repeating the import skips
phases already stored for that file. A changed input requires a new
label or a complete refresh.

``` r

ri <- importRI(sdf = "observations.sdf", label = "Local measurements",
               db_file = ri$path, phase = "DB5")
ri <- importRI(sdf = "observations.sdf", label = "Local measurements",
               db_file = ri$path, phase = "DBWAX")
```

A local SDF import runs offline. Keep the RI database, annotated spectra
and downstream reports local when the inputs are confidential. Sources
can overlap. Compare provenance before combining observations or using
one database to evaluate a model trained on another.

## Add external measurements to spectra

``` r

lib <- importlib("MACE")
augmented <- annotateLibraryRI(lib, ri, source = "PubChem",
                               phase = c("DB1", "DB5", "DBWAX"))
idx <- retentionIndices(augmented)
table(idx$source, idx$phase_class)
```

The default uses a median for each full InChIKey, source and phase.
`ri_n` counts observations, including repeats. Use `method = "all"` for
individual measurements or `missing_only = TRUE` to fill absent phases.
The original indices stay in the library. Source-specific medians do not
guarantee independent evidence. The public heading does not always
specify the RI convention. Explicitly labelled Lee indices and scale
definitions are excluded from annotation. For temperature-programmed
capillary data, select appropriate methods from the original SDF.

``` r

lab <- annotateLibraryRI(lib, ri, source = "Local measurements",
                         phase = "DB5", column_type = "Capillary",
                         program = c("Ramp", "Complex"),
                         convention = c("Linear RI", "Normal alkane RI"))
```

Full keys provide the strictest available match. The optional
`match = "connectivity"` also uses 14-character keys such as ICICLE’s.
It accepts a partial match only when the eligible RI records have a
single full key for that connectivity. An unlisted stereoisomer can
still have a different RI. Check `ri_match` and `ri_key` in the results.

For SQLite spectra, use `db_file = "annotated.sqlite"` for a new
persistent copy. The default makes a temporary copy. Use
`in_place = TRUE` explicitly to update the existing spectral file
transactionally. Keep the spectral file separate from the RI database.

## Retention indices and chemical information

Agilent and Shimadzu editions of the same NIST release can carry
different retention indices for the same reference spectrum. Inspect the
exported phase annotations before an RI-constrained search. For example,
`retentionIndices(lib, which = 1L, phase = "DBWAX")` returns the
polar-column indices recorded for the first spectrum.

Retention indices form a long table. Multiple index values can belong to
the same spectrum, with a phase class, raw column annotation, index
convention and provenance. DB1, DB5 and DBWAX identify nonpolar,
semi-standard nonpolar and polar classes. Unspecified columns retain an
unknown class. A zero RI placeholder is omitted from the index table
while remaining in the raw source metadata.

Names, CAS numbers, formulae, InChI, InChIKey and supplied SMILES have
normalized columns. Repeated synonyms and additional fields are
retained. Each source record remains distinct, including multiple
spectra or RI predictions for a compound. Supplied SMILES are preserved
in their original form.

## Storage and scale

SQLite stores indexed metadata, a separate retention-index table and one
pair of little-endian float64 peak blobs per spectrum. File-backed
objects retain a path and open read-only connections on demand. Imports
use transactions and publish the completed file only after parsing
succeeds.

A nominal-mass `dgCMatrix` requires approximately 12q+4(N+1) bytes for q
nonzero peaks across N spectra, excluding metadata. For one million
spectra with 80 nonzero peaks each this is about 964 MB; a dense matrix
with 1,200 mass rows would require about 9.6 GB. SQLite allows raw
high-resolution peaks and metadata to remain on disk while matrix blocks
are assembled for subsequent analysis.

Library matching and compound identification can build on this storage
layer. The import functions expose both raw peaks and normalized sparse
blocks for those analyses.

## Search recovered spectra

Use [RI calibration and spectral
search](https://tomwenseleers.github.io/GCMSprime/articles/library-search.md)
to identify recovered compounds with column-specific RI constraints,
Stein–Scott similarity and symmetric multinomial distances.
