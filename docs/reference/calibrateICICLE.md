# Calibrate the probability that the first ICICLE hit is correct

Fit a small ridge logistic model on identified standards. The outcome is
a correct first-ranked connectivity, conditional on a returned hit. Only
the first hit gets an estimated probability.

## Usage

``` r
calibrateICICLE(results, truth, rerank = FALSE)
```

## Arguments

- results:

  Output of
  [`searchICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md)
  with at least two matches requested.

- truth:

  Character vector in the original query order. Supply verified
  14-letter connectivity keys or full InChIKeys. Use `"absent"` for a
  structure known to be outside the searched library, and `NA` when the
  identity is unknown. A named vector is also interpreted by position.

- rerank:

  Set TRUE to learn a local correction to the candidate scores. First
  call
  [`searchICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md)
  with `audit=TRUE` on the standards. By default, only the probabilities
  are calibrated.

## Value

An `ICICLEcalibration` for the `confidence` argument of
[`searchICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md).
The object contains coefficients, centring and scaling constants, counts
and search settings. It contains no spectra or keys.

## Details

The calibration set must contain both correct and incorrect first hits.
Include representative out-of-library standards if these occur in the
intended application. Unknown standards and queries without hits are
omitted. A first hit for a known absent compound counts as incorrect.
Split training and validation by compound, keeping replicate spectra
together. Check calibration again if library coverage, instrumentation,
column chemistry or sample composition changes.

The logistic model uses the leading score, the log of one plus the lead
over the runner-up, Hellinger affinity, RI agreement and whether the
reference RI or runner-up was missing. The six standardised slopes
receive unit ridge penalties. The intercept is unpenalised. Use the same
library parts and preset when applying it to independent samples.

With `rerank=TRUE`, a conditional logistic regression learns how to
adjust the spectral and RI contributions. Each query competes against
its own shortlist. The default score is an offset, and the adjustment
slopes receive a ridge penalty. Out-of-fold scores grouped by
connectivity train the confidence model. A final ranking adjustment uses
all eligible standards. The local fit does not change the initial screen
or the library index.

## Examples

``` r
if (FALSE) { # \dontrun{
db <- openICICLE()
training <- searchICICLE(standards, ri=standard_ri, index=db, audit=TRUE)
confidence <- calibrateICICLE(training, known_keys)
adjusted <- calibrateICICLE(training, known_keys, rerank=TRUE)
test <- searchICICLE(unknowns, ri=measured_ri, index=db, confidence=confidence)
subset(test$matches,rank==1,select=c(compound,inchikey14,p_correct))
} # }
```
