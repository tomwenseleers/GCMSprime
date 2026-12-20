# Estimate compound amounts in the original extract

Convert fitted peak areas to micrograms using
[`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md).
Pure standards use the compound identity. Alkane estimates are
semi-quantitative and use the nearest eluting linear alkane in the
sample's batch.

## Usage

``` r
quantify(
  x,
  calibration,
  extraction_volume = NULL,
  injection_volume = NULL,
  response_factors = NULL,
  batch = NULL,
  rt_tolerance = Inf,
  interval = c("confidence", "tolerance", "none"),
  level = 0.95,
  content = 0.95,
  identifications = NULL
)
```

## Arguments

- x:

  A
  [`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  fit, a list of fits, a
  [GCMSbatch](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  result or a data frame with a signal column matching the calibration.
  For alkane estimates include `retention_time` in minutes. For pure
  compounds or named response factors provide `analyte`, `match_name` or
  a character `compound` column, in that order of precedence. Only use
  reviewed identifications.

- calibration:

  An external calibration from
  [`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md).

- extraction_volume:

  Total volume of each original extract in microlitres. Required unless
  supplied in the `extraction_volume` column.

- injection_volume:

  Injected sample volume in microlitres, defaulting to the
  `injection_volume` column or 1. Both volumes can be scalars, vectors
  in sample order or vectors named by sample ID. For tables use the
  order of first appearance of `sample`, or one value per row if
  `sample` is absent.

- response_factors:

  For alkane calibration, the ratio of analyte area to reference area at
  equal injected mass. Supply a positive scalar or a positive vector
  named by analyte. Omitting it assumes 1. With named factors, a missing
  name yields `no_factor` unless a `.default` is specified.

- batch:

  Acquisition batch labels in sample order or named by sample ID.
  Defaults to the `batch` column or the sole calibrated batch. An
  uncalibrated batch cannot borrow a different batch's sensitivity.

- rt_tolerance:

  Maximum permitted absolute difference in minutes from the median
  reference retention time. The default `Inf` imposes no cutoff.

- interval:

  `"confidence"` inverts a prediction band for one new response to
  obtain confidence limits for its unknown amount. `"tolerance"` inverts
  a two-sided normal tolerance band. `"none"` returns point estimates
  only.

- level:

  Confidence level for the selected interval, default 0.95.

- content:

  Minimum response population fraction for tolerance limits, default
  0.95. At a fixed mass, with confidence `level` over calibration data,
  the inverse sets from at least `content` of future responses include
  that mass under the model.

- identifications:

  Optional reviewed character vector of analyte names named by fitted
  `compound` number for a single injection or by shared
  `coupled_compound` number for a simultaneous fit. Overrides automatic
  hits. IDs omitted from this vector are treated as unidentified.

## Value

A data frame retaining each input peak, its reference, response factor,
volumes, status, injected mass (`injected_ug`), concentration
(`concentration_ug_ul`), whole-extract mass (`amount_ug`) and
whole-extract limits (`lower_ug`, `upper_ug`). `range_limited` flags a
bound touching the calibrated mass range. `outside_ladder` flags times
beyond the end alkanes. Inspect `status` and `interval` before using the
results.

## Details

For measured area A and relative response factor R, invert the fitted
median response at A/R to get the injected mass m. The extract contains
\\m V\_{extract}/V\_{injection}\\ micrograms. Use undiluted extracts and
matched injection conditions or account separately for any additional
dilution or changes in inlet transfer. Estimates do not correct
extraction recovery. Surrogate curves assume comparable detector
response across the working range. Their intervals omit uncertainty in
that assumption.

The nearest alkane is chosen by absolute retention-time difference. Ties
go to the earlier alkane. An invalid nearest curve is flagged. A pure
compound needs a unique match within each sample after any time
restriction. No curve is extrapolated in mass. The bounds are the outer
limits of the accepted set within the reference range. They may reach a
range endpoint or exist even when the point estimate falls outside.
Bounds can both be missing for an empty set or a curve with no residual
degrees of freedom.

Confidence limits include uncertainty in the fitted curve and the
independent sample injection. Tolerance limits use a conservative normal
regression factor at the largest relative leverage in the batch. All
intervals are pointwise and conditional on identity, response factor,
volumes, known variance ratios and adequacy of the forward model.

## References

Greenwell and Schubert Kabban (2014). investr, an R package for inverse
estimation. The R Journal 6, 90-100.
[doi:10.32614/RJ-2014-009](https://doi.org/10.32614/RJ-2014-009) .

Witkovsky (2014). On the exact two-sided tolerance intervals for
univariate normal distribution and linear regression. Austrian Journal
of Statistics 43, 279-292.
[doi:10.17713/ajs.v43i4.46](https://doi.org/10.17713/ajs.v43i4.46) .

## See also

[`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md),
[`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md),
[`identifyCompounds()`](https://tomwenseleers.github.io/GCMSprime/reference/identifyCompounds.md)

## Examples

``` r
ladder <- data.frame(carbon = rep(c(14,15), each = 4),
                     retention_time = rep(c(8,9), each = 4),
                     concentration = rep(c(.001,.002,.004,.008), 2),
                     area = c(99,205,395,802,120,246,474,964))
cal <- calibrateAmounts(ladder)
peaks <- data.frame(sample = "vial", analyte = c("A","B"),
                    retention_time = c(8.1,8.8), area = c(300,360))
quantify(peaks, cal, extraction_volume = 100)
#>   sample analyte retention_time area batch injection_volume extraction_volume
#> 1   vial       A            8.1  300     1                1               100
#> 2   vial       B            8.8  360     1                1               100
#>   calibration_type response_factor standard standard_rt outside_ladder status
#> 1           alkane               1      C14           8          FALSE     ok
#> 2           alkane               1      C15           9          FALSE     ok
#>   injected_ug range_limited   interval level content concentration_ug_ul
#> 1 0.002996572         FALSE confidence  0.95      NA         0.002996572
#> 2 0.002988409         FALSE confidence  0.95      NA         0.002988409
#>   amount_ug  lower_ug  upper_ug
#> 1 0.2996572 0.2710447 0.3314189
#> 2 0.2988409 0.2732349 0.3269429
quantify(peaks, cal, extraction_volume = 100,
         response_factors = c(A = 1.2, B = .9), interval = "tolerance")
#>   sample analyte retention_time area batch injection_volume extraction_volume
#> 1   vial       A            8.1  300     1                1               100
#> 2   vial       B            8.8  360     1                1               100
#>   calibration_type response_factor standard standard_rt outside_ladder status
#> 1           alkane             1.2      C14           8          FALSE     ok
#> 2           alkane             0.9      C15           9          FALSE     ok
#>   injected_ug range_limited  interval level content concentration_ug_ul
#> 1 0.002497168         FALSE tolerance  0.95    0.95         0.002497168
#> 2 0.003321711         FALSE tolerance  0.95    0.95         0.003321711
#>   amount_ug  lower_ug  upper_ug
#> 1 0.2497168 0.1997645 0.3121599
#> 2 0.3321711 0.2721646 0.4054077
```
