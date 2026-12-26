# Search 87 million ICICLE in-silico predicted EI spectra

GCMSprime can search [87,260,988 ICICLE in-silico predicted EI
spectra](https://doi.org/10.5281/zenodo.22854374) with [precomputed
retention
indices](https://tomwenseleers.github.io/GCMSprime/articles/retention-prediction.md)
for DB-5-type columns. A batch of 16 samples containing the same
compound in eight samples contributes one shared spectrum and one median
retention index (RI) for that compound. The search runs locally in R
with compiled C++ code. It requires neither a GPU nor Python.

## Try it without downloading a library

The package includes the first 256 spectra from part 00. This example
uses six rounded intensities from spectrum 9. The names of the vector
are the nominal ion masses.

``` r

library(GCMSprime)
s <- c("49"=34, "62"=100, "63"=24, "64"=32, "98"=38, "100"=24)
hits <- searchICICLE(s, ri=637, index=exampleICICLE(), ncores=1)
hits$matches[, c("rank", "inchikey14", "smiles", "cosine", "delta_RI")]
```

    ##   rank     inchikey14    smiles    cosine  delta_RI
    ## 1    1 WSLDOOZREJYCGB    ClCCCl 0.9915691  -0.31834
    ## 2    2 SZIFAVKTNFCBPC     OCCCl 0.2195175  -0.83131
    ## 3    3 FOCAUTSVDIKZOP O=C(O)CCl 0.0760175 189.71825

The first hit is 1,2-dichloroethane (`ClCCCl`). Its predicted RI is
approximately 636.68, so `delta_RI` is about −0.32. This is a lookup
example. The [identification
benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification)
uses independent experimental spectra.

## Set up the library once

To search **all 87,260,988 spectra**, allow about **230 GB** for the
original downloads and the index together. Setup verifies checksums,
checks the connectivity keys row by row and reuses completed parts. If
interrupted between parts, resume with the same call.

``` r

install.packages("hdf5r")
db <- setupICICLE(parts = 0:9)
```

In a new R session, `db <- openICICLE()` opens all the installed parts.
Use `openICICLE(parts=0)` for just the first one. You can search offline
using only the paired `.sqlite` and `.idx` files. To keep the originals
and index on a separate drive, use
e.g. `setupICICLE(parts=0:9, cache_dir="D:/GCMS")` and subsequently
`openICICLE("D:/GCMS/icicle-index")`.

Use a smaller collection

If disk space is limited, `db <- setupICICLE(parts = 0)` indexes the
first 8,726,099 spectra only. Allow about 24 GB including downloads.
This search considers fewer structures.

## Search one sample or a complete batch

After [fitting the
chromatograms](https://tomwenseleers.github.io/GCMSprime/articles/get-started.html#fit-a-batch-of-chromatograms),
use the alkane standard to calibrate the measured RIs. For an already
annotated fit, skip the first line.

``` r

fit <- annotateRI(fit, phase="DB5")
hits <- searchICICLE(fit, index=db, n_matches=5)
first <- subset(hits$matches, rank==1)
head(first[, c("compound", "inchikey14", "smiles", "cosine",
               "query_RI", "library_RI", "delta_RI")])
table(hits$queries$status)
write.csv(hits$matches, "icicle_candidates.csv", row.names=FALSE)
```

`librarySearch(fit, db)` performs the same indexed search. For a single
sample
`identifyCompounds(fit, db, msp_file="annotated.msp", xlsx_file="annotated.xlsx")`
also writes the annotations. A query with no measured RI is marked
`uncalibrated`. For DB-1 or wax columns use the [general ICICLE
importer](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html#select-icicle-predictions-for-download-or-local-import)
and
[`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
with the appropriate phase.

If you already have spectra in a matrix `S`, put compounds in rows and
label each column with its m/z. Supply one measured DB-5 RI per row in
`ri`.

``` r

hits <- searchICICLE(S, ri=ri, index=db, preset="extended",
                     n_matches=20, ncores=16, audit=TRUE)
hits$timings
hits$counts
head(hits$candidates)
```

## Interpret the results

The default `fast` search checks for overlap between the three most
intense query ions and the five most intense reference ions. A second
check compares the highest observed m/z values to within four nominal
units. Within 60 RI units either check suffices. Between 60 and 300 RI
units both must pass. The highest observed ion can be a fragment. No
molecular mass or formula is required.

A compact index selects promising structures. GCMSprime then scores the
original intensities at **m/z 33–550**. `spectral_score` and `ri_score`
add up to `score`. Candidates with no predicted DB-5 RI enter a separate
shortlist and receive zero RI contribution. The `extended` search allows
larger RI differences and scores more candidates. See the [five search
presets](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md)
and [scoring
equations](https://tomwenseleers.github.io/GCMSprime/articles/identification-theory.html#indexed-icicle-scoring).

A hit identifies a candidate connectivity. Several stereoisomers can
share the same 14-letter InChIKey prefix. Inspect the alternative
candidates and, where possible, confirm the assignment with an authentic
standard.

## Estimate first-hit probabilities from standards

Search an independent panel of standards with the **same library parts
and preset**. Supply the verified InChIKeys or their first 14 letters in
query order. Mark known out-of-library standards as `"absent"` and
unknown identities as `NA`. Include representative failures as well as
successes.

``` r

training <- searchICICLE(standards, ri=standard_ri, index=db, audit=TRUE)
model <- calibrateICICLE(training, truth=known_keys)
saveRDS(model, "icicle_confidence.rds")

hits <- searchICICLE(fit, index=db, confidence=model)
head(subset(hits$matches, rank==1,
            select=c(compound, inchikey14, score, p_correct)))
```

`p_correct` estimates the probability that the first hit has the correct
connectivity, conditional on a returned hit. The remaining candidates
have no assigned probability. Check the calibration on different
compounds, keeping replicate spectra together. For example, among hits
assigned about 90% probability, roughly nine out of ten should be
correct.

## Adapt the ranking to your standards

If you have a representative set of identified standards, you can also
use them to change the order of the candidates. Reuse the search with
`audit=TRUE` from the previous section.

``` r

local_model <- calibrateICICLE(training, truth=known_keys, rerank=TRUE)
hits <- searchICICLE(fit, index=db, confidence=local_model)
```

This fits a correction to the original score and then calibrates
first-hit probabilities using predictions for held-out compounds. You
can save the model with
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html). It contains
coefficients and search settings, so you need not distribute your
standards or rerun their searches.

Evaluate the adjustment on independent samples before adopting it. In
the
[benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification)
the adjustment improved first-hit accuracy on a second set of NIST
replicates but reduced it on an external collection. Probabilities
calibrated on the NIST panel were too high on that collection.
Recalibrate when library coverage or sample composition changes
appreciably.

## Check calibration

On 1,000 independent NIST replicate spectra the locally adjusted model
assigned a mean first-hit probability of **69.0%**. The first hit was
correct for **69.2%** of queries. The Brier score (mean squared error of
the predicted probabilities) was 0.149. On 156 external MACE spectra the
mean prediction was 47.3% and 22.4% were correct. These panels contain
compounds known to occur in the full library. Unknowns outside the
library can further reduce the probability of a correct assignment.

![First-hit accuracy against estimated probability in two independent
sets of spectra, with Wilson intervals and counts per
bin.](figures/icicle-calibration.png)

First-hit accuracy against estimated probability in two independent sets
of spectra, with Wilson intervals and counts per bin.

To check your own calibration, search a separate set of verified
standards. `test_keys` must be in query order. Each row below compares
the average probability with the proportion correct in that interval.

``` r

validation <- searchICICLE(test_spectra, ri=test_ri, index=db,
                           confidence=local_model)
top <- subset(validation$matches, rank==1)
top$correct <- top$inchikey14 == substr(test_keys[top$query], 1, 14)
top$bin <- cut(top$p_correct, breaks=seq(0, 1, 0.2), include.lowest=TRUE)
aggregate(cbind(p_correct, correct) ~ bin, top, mean)
```
