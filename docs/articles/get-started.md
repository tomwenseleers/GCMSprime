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

R selects the matching Windows binaries for `autoSelect`, `autoCluster`,
`logconNMF` and `GCMSprime`. The command also installs the packages used
below to read CDF files, export spreadsheets and search spectral
libraries.

``` r

install.packages(
  c("autoSelect", "autoCluster", "logconNMF", "GCMSprime", "ncdf4", "openxlsx",
    "DBI", "RSQLite", "jsonlite"),
  repos = c("https://tomwenseleers.github.io/autoSelect",
            "https://tomwenseleers.github.io/autoCluster",
            "https://tomwenseleers.github.io/logconNMF",
            "https://tomwenseleers.github.io/GCMSprime",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(GCMSprime)
```

If you have an earlier installation, run the same installation command
in a fresh R session to update all four packages together. GCMSprime
0.2.3 requires logconNMF ≥ 0.2.3, autoSelect ≥ 0.1.3 and autoCluster ≥
0.1.1.

In later sessions, just run
[`library(GCMSprime)`](https://tomwenseleers.github.io/GCMSprime/).

If you already have the dependencies, you can also download GCMSprime
0.2.3 for manual installation. Choose the ZIP that matches your R
version.

[R 4.5.x
ZIP](https://tomwenseleers.github.io/GCMSprime/bin/windows/contrib/4.5/GCMSprime_0.2.3.zip)
· [R 4.6.x
ZIP](https://tomwenseleers.github.io/GCMSprime/bin/windows/contrib/4.6/GCMSprime_0.2.3.zip)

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
  "tomwenseleers/autoSelect/autoSelect",
  "tomwenseleers/autoCluster/autoCluster",
  "tomwenseleers/logconNMF/logconNMF",
  "tomwenseleers/GCMSprime/GCMSprime"
))
```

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

For comparable count data the [batch
workflow](https://tomwenseleers.github.io/GCMSprime/articles/multisample.html#aligning-and-fitting-the-samples)
finds candidates in triplets, or a single doublet for two samples, then
matches spectra and refines the entire batch. It tests whether nearby
peaks should share a spectrum. Incompatible scan grids use separate
grouped PSF regressions to find candidates.

Open `results/experiment.xlsx` for the compound and area tables.
`results/areas.csv` gives integrated areas by sample and compound, and
`results/consensus.msp` contains the shared spectra. In R, `coef(fit)`
returns those spectra as a compound-by-ion matrix.

## Prepare a reference library

Choose one of the following options for `lib`. If you want to search
only ICICLE, go straight to the [complete ICICLE
index](#search-predicted-icicle-spectra-for-the-same-batch).

``` r

lib <- importlib("methylalkanes")   # 541 spectra included with GCMSprime
# lib <- importlib("MACE")          # open experimental EI library
# lib <- importlib("MoNA")          # MassBank of North America
# lib <- importlib("library.msp")   # local MSP file
```

Use `retentionIndices(lib)` to see which column types have measured or
predicted retention indices. See [supported
libraries](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.md)
or [predict missing indices from
structures](https://tomwenseleers.github.io/GCMSprime/articles/retention-prediction.md).

Convert an Agilent or Shimadzu library and keep a local SQLite copy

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

In later sessions, use `lib <- openLibrary("library.sqlite")`.

## Estimate amounts in the extracts

If you ran several concentrations of the alkane ladder, use those
standards to convert areas to µg per extract. For example, with 1 µL
standard injections, 2 µL sample injections and 100 µL extracts, the
following code uses the nearest eluting alkane and assumes equal
detector response.

``` r

cal <- calibrateAmounts(fit$standards, injection_volume = 1)
q <- quantify(fit, cal, injection_volume = 2, extraction_volume = 100)
write.csv(q, "results/amounts.csv", row.names = FALSE)
```

The [external standards
tutorial](https://tomwenseleers.github.io/GCMSprime/articles/quantification.md)
covers filename conventions, reviewing standards, relative response
factors and calibration against pure compounds. Keep pure standards in
`standards/pure/`.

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

### Search ICICLE in-silico predicted EI spectra for the same batch

For a DB-5-type column, search the full set of 87,260,988 predicted EI
spectra with precomputed GCMSprime retention indices. Allow about **230
GB** for downloads and the index. This one-time setup can take several
hours.

``` r

install.packages("hdf5r")
db <- setupICICLE(parts = 0:9)
```

In later sessions use `db <- openICICLE()`. If you skipped the library
search above, first run `fit <- annotateRI(fit, phase = "DB5")` using
your alkane standard.

``` r

hits <- searchICICLE(fit, index = db)
write.csv(hits$matches, "results/icicle_candidates.csv", row.names = FALSE)
```

[Try the offline
example](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html#try-it-without-downloading-a-library)
· [Calibrate first-hit
probabilities](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html#estimate-first-hit-probabilities-from-standards)
· [Identification
benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification)
