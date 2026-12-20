# Review external standard peaks before calibration

Deconvolve each standard independently, read the concentration from its
original CDF filename and check peak identities. Inspect the returned
table before passing it to
[`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md).

## Usage

``` r
standardPeaks(
  standards,
  type = c("alkane", "pure"),
  concentration = NULL,
  analyte = NULL,
  library = NULL,
  min_score = 700,
  carbon = 7:40,
  ri_tolerance = Inf,
  deco = list()
)
```

## Arguments

- standards:

  A vector of ANDI-MS CDF paths, a directory containing those files
  (nonrecursive), a
  [`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  fit, a list of independent fits or a
  [GCMSbatch](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  of standards. For an experiment containing unknown samples, pass its
  `$standards` or `$pure_standards` paths.

- type:

  Use `"alkane"` for a ladder or `"pure"` for one target per run.

- concentration:

  Known concentration in micrograms per microlitre, per compound in a
  ladder. Supply one number, a vector in file order or a vector named by
  sample. Overrides filename parsing.

- analyte:

  Expected names of pure compounds, as a scalar or one per standard run.
  Overrides the names inferred from the filenames.

- library:

  An optional GCMSlibrary from
  [`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md).
  The quick check uses the first cosine match from
  [`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md).
  A small library containing expected compounds and plausible
  contaminants is usually enough.

- min_score:

  Minimum match score on the 0 to 1000 scale. The default 700 is a
  screening threshold for the squared cosine, not a probability.

- carbon:

  Possible carbon numbers for
  [`calibrateRI()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateRI.md).
  At least four molecular ions must be observed. Use a reviewed table
  for shorter ladders.

- ri_tolerance:

  Optional DB5 retention-index tolerance for the alkane library check.
  The default uses spectra alone. A finite tolerance requires a library
  with DB5 indices.

- deco:

  Named list of fitting options for
  [`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  with CDF input. Each fit writes a temporary MSP which is removed after
  use. No exports are written to the standards directory.

## Value

One row per anchor or pure run with the sample identifier, file,
concentration, retention time in minutes, fitted areas, component
numbers, spectral evidence, `status` and `use`. Ladder rows have
`carbon` and pure rows have `analyte`. Review the assignments and any
exclusions before fitting.

## Details

A single decimal number with a point or comma, such as `0.001` or
`0,001`, or a number in scientific notation specifies the concentration.
An integer requires an explicit unit such as `1 ug_ul`. Use explicit
concentrations for dilution codes, other units, or ambiguous filenames.
For example, `ethyl_acetate_0,001_rep2.cdf` gives ethyl acetate at 0.001
micrograms per microlitre. A separate volume such as `1.0 uL` and a
trailing 12- or 14-digit acquisition timestamp are ignored. Specify the
actual `injection_volume` in
[`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md).
Review names containing locants and run identifiers.

For isolated alkane standards,
[`calibrateRI()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateRI.md)
checks the molecular ion, fragment pattern and elution order in the
original file. The area sums fitted components with apices inside each
anchor's peak boundaries. A supplied library checks the summed spectrum
against the expected carbon number. Use well separated standards and
inspect any split peaks.

For pure compounds, a supplied library or existing annotations must
support the expected name. Tied first hits for distinct chemicals in the
quick search are unconfirmed. Matching ignores case and treats
underscores as spaces. Overlapping components with that hit are combined
when their 1 percent profile spans intersect. Separate peaks with the
same hit are flagged. Without spectral assignments a single peak is
accepted by filename alone. In a run with several unidentified peaks,
the largest is shown for review with `use = FALSE`. A filename or
library hit alone cannot establish identity.

## See also

[`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md),
[`quantify()`](https://tomwenseleers.github.io/GCMSprime/reference/quantify.md),
[`identifyCompounds()`](https://tomwenseleers.github.io/GCMSprime/reference/identifyCompounds.md)

## Examples

``` r
if (FALSE) { # \dontrun{
ladder <- standardPeaks("chromatograms/standards")
cal <- calibrateAmounts(ladder, injection_volume = 1)
targets <- standardPeaks("chromatograms/standards/pure", "pure",
                         library = importlib("reference.msp"))
targets[, c("sample", "analyte", "match_name", "match_score", "use")]
} # }
```
