# Calibrate GC-MS peak areas against injected amounts

Fit positive, increasing detector response curves to known external
standards. Use
[`quantify()`](https://tomwenseleers.github.io/GCMSprime/reference/quantify.md)
to invert them for unknown samples.

## Usage

``` r
calibrateAmounts(
  standards,
  type = NULL,
  concentration = NULL,
  injection_volume = NULL,
  batch = NULL,
  batch_effect = c("shift", "separate"),
  curve = c("power", "proportional", "segmented"),
  knots = NULL,
  sd_ratio = 1,
  area = "area",
  ...
)

# S3 method for class 'GCMSamounts'
plot(x, standard = NULL, type = c("curve", "residuals"), level = 0.95, ...)

# S3 method for class 'GCMSamounts'
print(x, ...)
```

## Arguments

- standards:

  A
  [`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md)
  table, a data frame of reviewed peaks or standard runs accepted by
  [`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md).
  A table needs a numeric area column, `concentration` and either
  `analyte` or both `carbon` and `retention_time` in minutes. Use
  `sample` to identify injections. Each distinct injection must have a
  unique ID. A `file` column can supply these IDs. Without either column
  each row is a separate injection. A logical `use` column allows manual
  exclusions.

- type:

  `"alkane"` or `"pure"`. Defaults to alkane for files and for tables
  with a carbon column, pure for other tables. For plotting, use
  `"curve"` for the response or `"residuals"` to check the error model.

- concentration:

  Standard concentration in micrograms per microlitre. Overrides the
  table or filenames. A scalar or one value per run. In a mixture with
  unequal concentrations, set the table column per compound. Without
  concentrations, a reviewed table uses the filenames in `file` or
  `sample`. A `file` column can also supply the pure compound name when
  you specify the concentration separately.

- injection_volume:

  Standard injection volume in microlitres. Defaults to the
  `injection_volume` column, otherwise 1. Supply a scalar or one value
  per run in order of first appearance, optionally named by `sample`.

- batch:

  Acquisition batch or other known stratum, one label per run. Defaults
  to the `batch` column or a single batch.

- batch_effect:

  `"shift"` estimates batch-specific multiplicative gains with a shared
  curve shape and log error scale for each standard. `"separate"` fits
  an independent curve and error scale for each batch.

- curve:

  `"power"` estimates an exponent, `"proportional"` fixes it at one, and
  `"segmented"` estimates continuous piecewise powers.

- knots:

  For segmented curves, increasing breakpoints in micrograms injected,
  strictly inside the fitted range. The default is its geometric
  midpoint. Use `"levels"` for a knot at each interior mass level in a
  replicated series. Specify the model before analysing unknowns.

- sd_ratio:

  Prespecified ratio of log-area standard deviations at the lowest and
  highest injected masses. The log-scale SD varies linearly with log
  mass between those endpoints. The default 1 gives constant coefficient
  of variation on the original area scale.

- area:

  Column used in both standards and samples. Defaults to `"area"`
  (intensity-scans). Use `"area_min"` for intensity-minutes or supply a
  consistent numeric signal column in reviewed tables.

- ...:

  For standard runs, further arguments to
  [`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md),
  for example `library`, `analyte` or `deco`. For printing, passed to
  the data frame print method. For plotting, additional graphical
  parameters.

- x:

  An external calibration returned by `calibrateAmounts()`.

- standard:

  One reference label from `x$curves$standard`, e.g. `"C18"`. Defaults
  to the first usable reference.

- level:

  Pointwise prediction level for one standard injection in the response
  plot. Use `type = "residuals"` to inspect weighted log residuals.

## Value

A `GCMSamounts` object. `curves` gives the reference times, mass ranges,
residual SD, residual degrees of freedom and fit status. `standards`
includes the signal, fitted median area, log and weighted residuals, and
in-range back-calculated injected masses. `models` stores coefficients,
log-log slopes and unscaled covariance matrices.

## Details

The predictor is the logarithm of the mass injected, \\x = \log(C V)\\.
Log area is normal about a continuous piecewise linear function of x
with a batch intercept. Weighted least squares uses inverse relative log
variances. Exponentiating gives the median response. Only increasing
curves are inverted. Each batch needs at least two distinct positive
injected masses. A fit with zero residual degrees of freedom provides
point estimates only.

Blanks, missing or zero areas and manually excluded rows remain in
`standards` with `used = FALSE`. No constant is added before taking
logs. Analyse blanks, interference, saturation and detection limits
separately. Account for matrix effects in the design. These intervals
assume independent injections with known masses, fixed weights and the
chosen curve shape.

Where replicate data and residual degrees of freedom permit,
`lack_of_fit_p` compares the fitted model with a separate log mean for
each batch and mass using a weighted F test. A small value warrants
investigation. Check residuals and independent standards before adopting
a curve.

## See also

[`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md),
[`quantify()`](https://tomwenseleers.github.io/GCMSprime/reference/quantify.md)

## Examples

``` r
d <- data.frame(analyte = "limonene", concentration = c(.001,.002,.004,.008),
                area = c(103,197,412,774))
fit <- calibrateAmounts(d, injection_volume = 1)
fit
#> External pure standards, power response, area 
#> 4 of 4 observations used, 1 batch(es)
#>  standard batch retention_time n levels min_ug max_ug model      sigma
#>  limonene     1             NA 4      4  0.001  0.008     1 0.03172719
#>  lack_of_fit_p df status
#>             NA  2     ok
plot(fit)

sample <- data.frame(analyte = "limonene", area = 300)
quantify(sample, fit, extraction_volume = 100, injection_volume = 2)
#>    analyte area sample batch injection_volume extraction_volume
#> 1 limonene  300      1     1                2               100
#>   calibration_type response_factor standard standard_rt outside_ladder status
#> 1             pure               1 limonene          NA          FALSE     ok
#>   injected_ug range_limited   interval level content concentration_ug_ul
#> 1 0.002995332         FALSE confidence  0.95      NA         0.001497666
#>   amount_ug lower_ug  upper_ug
#> 1 0.1497666 0.128122 0.1752315
```
