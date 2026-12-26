# Quantify compounds with external standards

An injection of 2 µL that contains 0.006 µg represents **0.30 µg in a
100 µL extract**, provided the extract was injected directly and was
well mixed. GCMSprime estimates the mass in that injection from
standards of known concentration. The result you want is `amount_ug`.

| Standards available | How GCMSprime estimates an amount |
|----|----|
| An alkane ladder at several concentrations | Use the nearest eluting linear alkane. This gives a semi-quantitative estimate assuming equal responses. |
| A ladder and relative response factors | Correct each identified compound’s area for its relative sensitivity, then use the alkane curve. |
| The pure analyte at several concentrations | Use the analyte’s own calibration curve for quantitative analysis. |

## From chromatograms to amounts

Run [the sample
deconvolution](https://tomwenseleers.github.io/GCMSprime/articles/get-started.html#fit-a-batch-of-chromatograms)
once. In the example below, `fit` is the result of
`gcmsDeco("chromatograms")`. Put the ladders directly in `standards/`
and any pure standards in `standards/pure/`. The following tree shows an
example of the **files on disk**.

``` text
chromatograms/
  sample_01.cdf
  sample_02.cdf
  standards/
    alkanes_0,001.cdf
    alkanes_0,002.cdf
    alkanes_0,004.cdf
    alkanes_0,008.cdf
    pure/
      limonene_0.001.cdf
      limonene_0.002.cdf
      limonene_0.004.cdf
      limonene_0.008.cdf
```

``` r

library(GCMSprime)
fit <- gcmsDeco("chromatograms", output_dir = "results")
ladder <- standardPeaks(fit$standards)
ladder[, c("sample", "carbon", "concentration", "retention_time",
           "area", "n_components", "status", "use")]

cal <- calibrateAmounts(ladder, injection_volume = 1)
amounts <- quantify(fit, cal, injection_volume = 2, extraction_volume = 100)
write.csv(amounts, "results/amounts.csv", row.names = FALSE)
```

The batch fit keeps pure standards out of the samples and the retention
index calibration. A single ladder can calibrate retention indices.
Estimating detector response requires several known injected masses. Use
the same acquisition method, scan range, signal definition and
deconvolution settings for standards and samples. Pass settings such as
`deco = list(ncores = 4L)` to
[`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md).

If several ladders lack acquisition timestamps, choose a suitable
`alkanes_file` explicitly in
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
for retention calibration. Supply the full concentration series to
[`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md).
For raw scan totals use the same scan rate across runs. For intensities
recorded per unit time, `area = "area_min"` uses areas integrated over
the recorded scan times. Check the exported intensity units first.

### Check the standards

A decimal point or comma in a filename denotes concentration in **µg/µL
of each compound**. A ladder labelled 0.001 must contain 0.001 µg/µL of
each alkane if that value is used for all of them. A label such as
`ladder_100.cdf` could instead be a dilution code. Supply the actual
concentrations in file order when names are ambiguous. If peak areas are
already available, a reviewed table with `file` and `area` can use the
same filename convention. A value in mg/L must be divided by 1,000 to
obtain µg/µL.

For example, `ethyl_acetate_0,001_1.5uL_231205143000.cdf` gives the name
`ethyl acetate` and concentration 0.001 µg/µL. GCMSprime ignores the
volume label and trailing 12- or 14-digit timestamp when parsing the
name. Specify `injection_volume = 1.5` in
[`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md)
to use that volume. Check the acquisition records if different volumes
were used across runs.

``` r

files <- c("low.cdf", "medium.cdf", "high.cdf")
ladder <- standardPeaks(files, concentration = c(.001, .004, .016))
```

For an isolated alkane ladder,
[`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md)
uses the molecular ion, fragment pattern and elution order from
[calibrateRI()](https://tomwenseleers.github.io/GCMSprime/reference/calibrateRI.md).
One abundant alkane may split into several fitted components. GCMSprime
sums the areas of components with apices inside that anchor’s
boundaries. Inspect `components` and `n_components` for contamination or
coelution. A small [reference
library](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.md)
lets you check the summed spectrum. For example, with DB5 reference
indices use

``` r

lib <- importlib("standards.msp")
ladder <- standardPeaks(fit$standards, library = lib, ri_tolerance = 20)
subset(ladder, !use | n_components > 1)
```

For pure compounds, the expected name comes from the rest of the
filename. The quick spectral check searches each fitted spectrum by
squared cosine, on a scale from 0 to 1,000. The expected name must match
the first hit and meet `min_score` (default 700). A tie between distinct
chemicals leaves the assignment unconfirmed. Verify the threshold with
your own standards and include plausible contaminants in the library.
Similar EI spectra can give high scores for different isomers.

``` r

pure <- standardPeaks(fit$pure_standards, "pure", library = lib)
pure[, c("sample", "analyte", "match_name", "match_score", "use")]
pure_cal <- calibrateAmounts(pure, injection_volume = 1)
```

Use `analyte = "limonene"` to override a name for one series, or supply
a vector for several compounds. Names ignore case and differences
between spaces and underscores. Review synonyms and stereochemistry
yourself. Without a library, one isolated peak can be assigned by
filename alone. Several unlabelled peaks require review. The table shows
the largest and sets `use = FALSE`. Inspect the deconvolution before
correcting an assignment. The fit keeps every excluded row in
`cal$standards`.

### Use reviewed sample identities

A sample table can contain an `analyte` column. For fits annotated with
[`identifyCompounds()`](https://tomwenseleers.github.io/GCMSprime/reference/identifyCompounds.md),
GCMSprime uses `match_name` when `analyte` is absent. For a simultaneous
fit, give a named vector of reviewed shared compound numbers. The
following example assumes that compound 17 was confirmed as limonene.
Replace the ID and name with your assignments.

``` r

ids <- c("17" = "limonene")
q <- quantify(fit, pure_cal, extraction_volume = 100, injection_volume = 2,
              identifications = ids, rt_tolerance = 0.08)
subset(q, status == "ok", c(sample, analyte, amount_ug, lower_ug, upper_ug))
```

The optional retention-time check here allows 0.08 minutes from the
median time of the pure standard in the same batch. Choose a tolerance
that reflects measured retention drift. If two peaks in one injection
still have the same assignment, both are flagged for review.

### Correct relative sensitivity

For a surrogate alkane, define the response factor as the analyte area
divided by the alkane area **at the same injected mass**. If the analyte
gives 1.4 times the signal of its reference, divide the observed area by
1.4 before inverting the curve. For a nonlinear curve, dividing the
final mass by 1.4 would give a different result.

``` r

q <- quantify(fit, cal, extraction_volume = 100, injection_volume = 2,
              identifications = ids, response_factors = c(limonene = 1.4))
```

Here 1.4 is illustrative. Establish the ratio for the reference,
instrument, integration method and working range in use. If the ratio
changes with dose, use a pure calibration. [Rozio et
al. (2025)](https://doi.org/10.1007/s00216-025-05946-5) discuss how
variation in response factors can bias estimates and why the factors
need validation. Omit `response_factors` to assume one for all peaks.
With a named vector, unspecified compounds get `no_factor`. Use
`c(limonene = 1.4, .default = 1)` to make that fallback explicit.

## Try all three calculations in R

This example uses constructed peak areas and runs without CDF files. The
standard series has two replicate injections at each of six levels. The
C14 response bends at 0.004 µg. Standard injections alternate between 1
and 2 µL. Both the known concentration and the injected volume enter the
fit.

``` r

library(GCMSprime)
d <- expand.grid(level = 1:6, replicate = 1:2, carbon = 14:15)
d$sample <- paste(d$level, d$replicate, sep = "-")
d$concentration <- .001 * 2^(d$level - 1)
d$injection_volume <- ifelse(d$replicate == 1, 1, 2)
d$retention_time <- ifelse(d$carbon == 14, 8, 9)
mass <- d$concentration * d$injection_volume
response <- function(m) 400 * (m / .004) / pmax(1, m / .004)^.35
error <- c(-.03, .04, -.06, .02, .05, -.02, .02, -.03, .04, -.05, .01, .02)
d$area <- response(mass) * ifelse(d$carbon == 14, 1, 1.2) * exp(error)

cal <- calibrateAmounts(d, curve = "segmented", knots = .004)
cal$curves[, c("standard", "n", "levels", "min_ug", "max_ug", "lack_of_fit_p")]
```

    ##   standard  n levels min_ug max_ug lack_of_fit_p
    ## 1      C14 12      7  0.001  0.064      0.289215
    ## 2      C15 12      7  0.001  0.064      0.289215

``` r

par(bg = "white", las = 1, bty = "l")
plot(cal, standard = "C14")
```

![A log-log calibration curve bends at 0.004 micrograms. The shaded
region is a pointwise prediction
band.](quantification_files/figure-html/calibration-plot-1.png)

The shaded band shows the expected spread of single future measurements.
Use `plot(cal, "C14", type = "residuals")` to inspect departures from
the assumed response and variance. The next two samples have different
injection and extraction volumes. Named vectors avoid relying on row
order.

``` r

peaks <- data.frame(sample = c("bee1", "bee2"), analyte = c("A", "B"),
                    retention_time = c(8.15, 8.73), area = c(540, 610))
inj <- c(bee1 = 2, bee2 = 1)
vol <- c(bee1 = 100, bee2 = 75)
semi <- quantify(peaks, cal, extraction_volume = vol, injection_volume = inj)
corrected <- quantify(peaks, cal, extraction_volume = vol, injection_volume = inj,
                      response_factors = c(A = 1.4, B = 0.9))
data.frame(sample = peaks$sample, standard = semi$standard,
           uncorrected_ug = semi$amount_ug, corrected_ug = corrected$amount_ug)
```

    ##   sample standard uncorrected_ug corrected_ug
    ## 1   bee1      C14      0.3196779    0.1944653
    ## 2   bee2      C15      0.4374442    0.5133978

For a pure series, replace the carbon number with the identity of the
compound. The same calls work for a mixture with a known concentration
on each compound row. An unmatched analyte remains in the result.

``` r

pure <- data.frame(analyte = "A",
                   concentration = rep(c(.001, .002, .004, .008, .016), 2),
                   area = c(105, 192, 390, 823, 1610, 98, 201, 412, 799, 1575))
target <- calibrateAmounts(pure, injection_volume = 1)
q <- quantify(peaks, target, extraction_volume = vol, injection_volume = inj)
q[, c("sample", "analyte", "amount_ug", "lower_ug", "upper_ug", "status")]
```

    ##   sample analyte amount_ug lower_ug  upper_ug      status
    ## 1   bee1       A 0.2696841 0.250931 0.2899235          ok
    ## 2   bee2       B        NA       NA        NA no_standard

## Choose the curve and the error model

The known dose is the design variable. Fit the area conditional on dose
and invert the fitted response. For standard i let m_i = C_i V_i be the
injected mass in µg and x_i = \log(m_i). A lognormal model keeps
responses positive and allows the variance in area to increase with the
signal. In batch b the model is

\log A_i = \alpha_b + \beta x_i + \sum_j \gamma_j (x_i-\kappa_j)\_+ +
\sigma d(x_i) Z_i, \qquad Z_i \sim N(0,1).

The fitted response is the conditional median. The default power curve
estimates \beta. A proportional response fixes \beta=1.
`curve = "segmented"` adds slope changes at the logs of the specified
masses. The default knot is the geometric midpoint of the mass range.
Use `knots = "levels"` with replicated standards when the design
supports estimating a separate mean at every distinct level. Each
segment must increase so the inverse is unique.

With `sd_ratio = 1` the standard deviation of log area is constant. On
the original scale, \mathrm{Var}(A\mid x)= \mathrm{E}(A\mid x)^2
\[\exp(\sigma^2 d(x)^2)-1\]. If validation replicates indicate twice the
log-scale SD at the lowest dose, use `sd_ratio = 2`. The multiplier d(x)
then declines linearly from 2 to 1 across log mass. Weighted least
squares uses 1/d(x)^2. Prespecify the weights and knots using a
validation series. Fitting these choices to a few noisy observations and
treating them as known can make the intervals too narrow.

For example, estimate the low-to-high SD ratio from an **independent**
pilot with replicate injections of one compound in a stable batch.
Inspect the whole precision profile before using this two-endpoint
summary. Replicate SDs can be unreliable with only a few injections.

``` r

mass <- pilot$concentration * pilot$injection_volume
spread <- tapply(log(pilot$area), mass, sd)
ratio <- unname(spread[1] / spread[length(spread)])
cal <- calibrateAmounts(pure, sd_ratio = ratio)
```

With replicated injections, `lack_of_fit_p` tests the selected model
against a separate mean at every batch and mass combination. The test
compares lack of fit with variation among replicates. Look for
systematic residuals, saturation, carry-over and poor recovery of
held-out standards. A high correlation alone provides little evidence of
calibration accuracy. [Cheng et
al. (2023)](https://doi.org/10.3343/alm.2023.43.1.5) discuss calibration
design, heteroscedasticity and independent quality controls.

## Account for batches

Run the same concentrations across batches, with standards at several
points in the injection order. Reserve independent check standards,
preferably prepared separately. Use the same matrix and inlet settings
as the unknowns. Keep biological treatments balanced across runs.

``` r

early <- transform(pure, batch = "early")
late <- transform(pure, batch = "late", area = 1.35 * area)
series <- rbind(early, late)
shared <- calibrateAmounts(series, batch_effect = "shift")
separate <- calibrateAmounts(series, batch_effect = "separate")
check <- data.frame(batch = c("early", "late"), analyte = "A",
                    area = c(540, 540 * 1.35))
quantify(check, shared, extraction_volume = 100)[, c("batch", "amount_ug")]
```

    ##   batch amount_ug
    ## 1 early 0.5393683
    ## 2  late 0.5393683

With batch labels, the default estimates a separate gain per reference
and batch with a common shape and residual scale. A gain of 1.35 adds
\log(1.35) to the intercept. The calibration covariance includes
uncertainty in the estimated gains. Use separate fits if the slope,
curvature or precision changes and each batch has a full dilution
series. Omit batch labels to pool only if check standards support a
stable response. Each reference needs at least two distinct masses in a
batch for inversion. A sample in a new batch is flagged.

Shared gains and independent curves address different designs. [Whitcomb
et al. (2010)](https://doi.org/10.1097/EDE.0b013e3181dceac2) discuss
batch-specific, pooled and mixed-effects calibration. Partial pooling
can be useful with many exchangeable batches, but its uncertainty
depends on estimating between-batch variation. These functions condition
on the batches with measured standards.

Check for drift **within** a batch by plotting QC responses against
injection order. A constant gain cannot correct continuous drift. A
155-day GC-MS study by [Yu et
al. (2025)](https://doi.org/10.1038/s41598-025-24794-y) illustrates the
value of repeated QC measurements. If an independently validated
correction is available, put the corrected signal in the same column in
both tables and pass its name as `area`. Uncertainty in that correction
requires additional analysis.

### Use an internal standard alongside external calibration

If every injection contains the same known **mass** of an internal
standard, a ratio can remove sensitivity changes shared by the target
and that standard. For example, suppose a measured gain affects both
signals equally. In this example all injections are 1 µL.

``` r

gain <- c(1.2, 0.8, 1, 0.9, 1.1, 1.3, 0.9, 1.2, 0.8, 1)
spiked <- transform(pure, area = area * gain, is_area = 200 * gain)
spiked$ratio <- spiked$area / spiked$is_area
ratio_cal <- calibrateAmounts(spiked, area = "ratio", injection_volume = 1)
vial <- data.frame(analyte = "A", area = 540 * 1.2, is_area = 200 * 1.2)
vial$ratio <- vial$area / vial$is_area
quantify(vial, ratio_cal, injection_volume = 1, extraction_volume = 100)[,
  c("analyte", "amount_ug", "lower_ug", "upper_ug")]
```

    ##   analyte amount_ug lower_ug  upper_ug
    ## 1       A 0.5393683 0.501862 0.5798471

Check that the internal standard is resolved and has positive area in
each injection. With constant spike concentration and varying injection
volumes, its injected mass also varies. A simple area ratio would then
remove part of the volume effect. If the internal standard responds
proportionally to mass, use `area * is_mass_ug / is_area` in both
tables. Compare the proposed correction with raw areas on independent
check standards. A noisy or unrepresentative reference can increase the
error.

## Interpret the limits

``` r

tol <- quantify(peaks[1, ], target, extraction_volume = 100, injection_volume = 2,
                interval = "tolerance", level = .95, content = .95)
tol[, c("amount_ug", "lower_ug", "upper_ug", "range_limited")]
```

    ##   amount_ug  lower_ug  upper_ug range_limited
    ## 1 0.2696841 0.2404848 0.3024288         FALSE

**Confidence limits** answer which masses are compatible with one
measured area, allowing for both calibration error and injection noise.
For corrected log area y=\log(A/R), fitted log response \hat\eta(x),
relative variance h(x) of that fitted response and residual SD estimate
s, retain all x satisfying

\|y-\hat\eta(x)\| \le t\_{1-\alpha/2,\nu}\\s\sqrt{h(x)+d(x)^2}.

At the true fixed mass, the prediction error divided by its estimated SD
has a Student distribution with \nu residual degrees of freedom under
the independent normal log-error model. Inversion therefore gives the
stated pointwise coverage for a fixed design, model and variance ratios.
Screening curves or retaining only in-range estimates can change
coverage in the subset that remains. This is the inversion principle
used by [Greenwell and Schubert Kabban
(2014)](https://doi.org/10.32614/RJ-2014-009).

**Tolerance limits** add a population requirement. For a fixed true
mass, 95% confidence and 95% content mean that at least 95% of future
responses should yield inverse sets containing that mass, with 95%
confidence over calibration experiments. The two percentages are
adjustable. GCMSprime uses the normal regression tolerance integral with
a conservative bound on h(x)/d(x)^2 over each batch’s range. This is a
pointwise statement. See [Witkovsky
(2014)](https://doi.org/10.17713/ajs.v43i4.46) and [Young’s review of
normal tolerance intervals](https://doi.org/10.32614/RJ-2016-041).

Both methods exponentiate the outer limits of the accepted log masses
and multiply by the extraction-to-injection volume ratio. If the
accepted set is disconnected the reported interval spans its gaps.
Neither method includes uncertainty in identification, surrogate
response, extraction efficiency, injection volumes, standard preparation
or additional dilution.

## Review the output before reporting

| Result | Interpretation |
|----|----|
| `ok` | A point estimate is inside the calibrated mass range. Check the diagnostics and limits. |
| `below_range` or `above_range` | No point estimate. An interval can still intersect the calibrated range. Repeat with an appropriate dilution or standards. |
| `range_limited = TRUE` | At least one interval bound reaches the calibrated range boundary. |
| `outside_ladder = TRUE` | The nearest end alkane was used outside the ladder’s retention span. Check surrogate suitability. |
| `not_detected` | The area is zero or missing. No mass was imputed. |
| `no_standard`, `no_factor` or `unknown_batch` | The required reference, response factor or batch calibration is unavailable. |
| `ambiguous_match` or `rt_mismatch` | Check the assignment and retention times. |
| `invalid_curve` | The selected curve cannot be inverted. Inspect `cal$curves`. |
| `interval = "insufficient_df"` | The calibration has no residual degrees of freedom. Add levels or independent replicates. |

Zero-concentration blanks and missing or zero standard areas remain
visible in `cal$standards`. Check them separately. The lowest standard
is a range boundary. Determining detection and quantification limits
requires blank measurements and precision or bias criteria for the
assay.

The volume conversion assumes a liquid injection from the extract. For
headspace or solid-phase microextraction, validate the relationship
between vial concentration and signal under the same sampling conditions
before reporting a mass. The volume of liquid in a vial is not the
volume injected by a fibre.

## Reproduce the full workflow

The [simulation
script](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/external-standards.R)
creates 17 CDF files in a temporary directory, deconvolves the standards
and samples, checks library matches and compares all three methods with
known masses. It uses artificial spectra and requires `ncdf4` and
`openxlsx`.

The two simulated analytes produced 1.4 and 0.7 times the response of
their nearest alkanes at the same mass. Across two samples per analyte,
the [median absolute percentage
error](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/external-standards.csv)
was 40.60% with the uncorrected alkane calibration, 0.14% with the known
relative response factors and 0.18% with pure standards. These four test
amounts illustrate the effect of unequal response factors. An
experimental assay needs its own independent check standards.
