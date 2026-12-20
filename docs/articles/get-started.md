# Getting started with GCMSprime

[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
takes a CDF file for one sample or a directory of CDF files for a batch.
With a directory, it estimates one mass spectrum per compound across the
batch and integrates a separate elution profile in each sample where the
compound occurs. The example below fits the batch once and searches each
shared spectrum once.

## Install R, RStudio and GCMSprime

### Windows x64 with R 4.5 or 4.6

1.  Install [R for
    Windows](https://cran.r-project.org/bin/windows/base/) if needed.
2.  Install [RStudio
    Desktop](https://docs.posit.co/ide/user/download.html) if you would
    like to use it.
3.  Start a fresh R session and paste the block below into the
    **Console**. **No Rtools required.**

R selects the matching Windows binaries for L0glm, logconNMF and
GCMSprime. The command also installs the packages used below to read CDF
files, export spreadsheets and search spectral libraries.

``` r

install.packages(
  c("L0glm", "logconNMF", "GCMSprime", "ncdf4", "openxlsx",
    "DBI", "RSQLite", "jsonlite"),
  repos = c("https://tomwenseleers.github.io/L0glm",
            "https://tomwenseleers.github.io/logconNMF",
            "https://tomwenseleers.github.io/GCMSprime",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(GCMSprime)
```

In later sessions, just run
[`library(GCMSprime)`](https://tomwenseleers.github.io/GCMSprime/).

If you already have the dependencies, you can also download GCMSprime
0.1.0.9025 for manual installation. Choose the ZIP that matches your R
version.

[R 4.5.x
ZIP](https://raw.githubusercontent.com/tomwenseleers/GCMSprime/master/docs/bin/windows/contrib/4.5/GCMSprime_0.1.0.9025.zip)
· [R 4.6.x
ZIP](https://raw.githubusercontent.com/tomwenseleers/GCMSprime/master/docs/bin/windows/contrib/4.6/GCMSprime_0.1.0.9025.zip)

### Building from source

GCMSprime links to SQLite. On Debian or Ubuntu install `libsqlite3-dev`.
On macOS the command line developer tools supply SQLite. On Windows the
precompiled ZIP above includes the search code and needs no separate
SQLite installation.

Use this option on macOS or Linux with the R build tools installed, or
to compile the development version on Windows. Windows source builds
require [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
(Rtools45 for R 4.5 and 4.6).

``` r

install.packages(c("remotes", "ncdf4", "openxlsx", "DBI", "RSQLite", "jsonlite"))
remotes::install_github(c(
  "tomwenseleers/L0glm/L0glm",
  "tomwenseleers/logconNMF/logconNMF",
  "tomwenseleers/GCMSprime/GCMSprime"
))
```

## Try a library search immediately

GCMSprime includes a small example library. You can try it before
preparing a chromatogram or downloading any data.

``` r

s <- c("49"=34, "62"=100, "63"=24, "64"=32, "98"=38, "100"=24)
demo <- searchICICLE(s, ri=637, index=exampleICICLE())
demo$matches[, c("rank", "smiles", "cosine", "delta_RI")]
```

The six rounded intensities come from the example prediction for
1,2-dichloroethane. To use the [large ICICLE
index](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.md)
for DB-5 data, you can skip the MSP import below and go straight to
[fitting a batch](#fit-a-batch-of-chromatograms).

## Prepare a reference library

If your reference library is already in MSP format, use it directly. To
convert a vendor-formatted Agilent or Shimadzu library, including a
licensed NIST library, use
[OpenChrom](https://www.openchrom.net/download).

1.  At first launch, choose **Yes** at the **Vendor plugins missing**
    prompt. Select **Agilent ChemStation GC-MS** for an Agilent library
    or **Shimadzu MS Database** for a Shimadzu library. Install the
    converter and restart OpenChrom.
2.  Open **Data Analysis**. In the file browser, double-click the
    Agilent `.L` library folder or the Shimadzu `.spc` file.
3.  Choose **File → Save As…**, select the NIST text format (`*.msp`)
    and save the library as `library.msp`.

From the R working directory containing `library.msp`, import it once.
SQLite is convenient for a full NIST library.

``` r

library(GCMSprime)
lib <- importlib("library.msp", backend = "sqlite", db_file = "library.sqlite")
```

For a small reference library, `lib <- importlib("MACE")` downloads the
experimental EI spectra from [MACE Release
9](https://doi.org/10.24355/dbbs.084-202608061011-0). For branched
hydrocarbons, `lib <- importlib("methylalkanes")` opens 541 predicted
spectra offline. Use `retentionIndices(lib)` to check which indices are
experimental and which are predicted. For compounds with known
structures, you can also [predict missing
indices](https://tomwenseleers.github.io/GCMSprime/articles/retention-prediction.md)
from SMILES or InChI. The [library import
guide](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.md)
also covers mixed libraries, GCMS-ID CSV and ICICLE HDF5 predictions.
For
[ICICLE](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html#select-icicle-predictions-for-download-or-local-import),
[`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
downloads and attaches precomputed DB1, DB5 and DBWAX retention indices
for the selected parts. Install `hdf5r` for this option.

For the SQLite example, in a later session run
[`library(GCMSprime)`](https://tomwenseleers.github.io/GCMSprime/) and
`lib <- openLibrary("library.sqlite")` to reopen the index.

## Fit a batch of chromatograms

Run this command in the R console to see your current working directory.

``` r

getwd()
```

Open the folder shown by [`getwd()`](https://rdrr.io/r/base/getwd.html)
in File Explorer (Windows) or Finder (macOS). Create a folder named
`chromatograms` inside it. Export at least two samples as ANDI-MS
(`.cdf`) files and put them directly in `chromatograms`. Keep your own
filenames. If you have alkane standards, create a `standards` folder
inside `chromatograms` and put the standard files there.

**The list below shows an example folder structure. Do not copy it into
R.**

- **chromatograms**
  - sample01.cdf
  - sample02.cdf
  - **standards** (optional)
    - alkanes.cdf

Back in the R console, check that R can see your sample files.

``` r

list.files("chromatograms")
```

If you see `character(0)`, check that
[`getwd()`](https://rdrr.io/r/base/getwd.html) points to the folder
containing `chromatograms` and that the sample files are inside
`chromatograms`.

Once your sample filenames appear, run the following command. Keep the
quotation marks around `"chromatograms"` so R treats it as a folder
name.

``` r

fit <- gcmsDeco("chromatograms", output_dir = "results")
```

GCMSprime orders samples by acquisition time and uses the nearest
standard if several were run. If the CDFs lack acquisition dates, supply
their order explicitly, for example by adding
`batch = list(sample_order = c("sample01.cdf", "sample02.cdf"))` to the
call.

Open `results/experiment.xlsx` for the compound and area tables.
`results/areas.csv` gives integrated areas by sample and compound, and
`results/consensus.msp` contains the shared spectra. In R, `coef(fit)`
returns those spectra as a compound-by-ion matrix.

## Search the shared spectra

With an alkane standard, use the column phase to restrict the search by
retention index (RI). Here the samples were run on a DB-5-type column.
Use `"DBWAX"` or `"DB1"` for the corresponding phases. GCMSprime
calibrates each sample against its standard, then takes the median RI
across occurrences of each compound. The search returns up to five
reference spectra within ±30 RI units on that phase.

``` r

phase <- "DB5"
fit <- annotateRI(fit, phase = phase)
hits <- librarySearch(coef(fit), lib,
  ri = fit$retentionIndices$retention_index,
  phase = phase, ri_tolerance = 30, n_matches = 5L)
```

If you have no alkane standard or the library lacks RIs for your column,
use this spectral-only search instead.

``` r

hits <- librarySearch(coef(fit), lib, ri_tolerance = Inf, n_matches = 5L)
```

Save the ranked candidates alongside the area table. The `compound`
column identifies the fitted compound, `rank` orders its candidate
matches, and `delta_RI` gives the library RI minus the measured RI when
both are available.

``` r

write.csv(hits$matches, "results/library_matches.csv", row.names = FALSE)
```

### Search predicted ICICLE spectra for the same batch

For a DB-5-type column you can search millions of predicted spectra
without a commercial library. The following setup downloads and indexes
the first 8.7 million spectra. Allow about 24 GB, or about 230 GB if you
request all ten parts with `parts=0:9`. In a later R session use
`db <- openICICLE()`.

``` r

install.packages("hdf5r")
db <- setupICICLE()                 # once
fit <- annotateRI(fit, phase="DB5") # once per fit, if needed
hits <- searchICICLE(fit, index=db)
write.csv(hits$matches, "results/icicle_candidates.csv", row.names=FALSE)
```

GCMSprime searches each shared spectrum once. The [ICICLE
tutorial](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.md)
shows how to inspect alternative structures and calibrate first-hit
probabilities. See also the [identification
benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification).
