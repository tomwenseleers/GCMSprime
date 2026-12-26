# Retention indices and spectral identification

Deconvolution estimates a compound’s elution profile and spectrum.
Identification then combines two kinds of evidence: when the compound
elutes relative to an alkane ladder, and how closely its spectrum
resembles a reference. GCMSprime first filters candidates by retention
index and column class, then ranks their spectral agreement. The
[library-search
tutorial](https://tomwenseleers.github.io/GCMSprime/articles/library-search.md)
gives the executable workflow. The [indexed ICICLE
search](#indexed-icicle-scoring) includes the uncertainty in each
predicted RI in the ranking.

## Identification algorithm

1.  Identify informative alkane peaks from their diagnostic fragment
    series and molecular-ion evidence; retain an increasing
    carbon-number sequence.
2.  Estimate a narrow-peak width curve and calculate comparable
    onset-based timing coordinates for standard and sample compounds.
3.  Fit a smooth monotone map from these coordinates to alkane indices.
4.  Restrict references to the chosen phase class and RI tolerance.
    Retain provenance for measured, predicted or explicitly assigned
    column classes.
5.  Restrict each reference to the query’s acquired mass bins and
    calculate the requested spectral distances, optional ion weights and
    count convention.
6.  Return the best `n_matches` per method, with RI differences and
    spectral diagnostics. Add tentative annotations to the unchanged
    factorization.

## Alkane identification and RI calibration

The standard is identified using the alkyl-fragment series at m/z 43,
57, 71, 85, 99 and 113, together with the molecular ion at M=14c+2 for
an n-alkane with c carbons. The molecular-ion signal is corrected for
the carbon-13 isotope contribution of the neighbouring alkyl ion.
Minimum molecular-ion evidence and fragment-series abundance screen
candidates; a maximum-weight increasing carbon-number sequence resolves
duplicate maxima and inconsistent assignments. Supply the known carbon
range when available. All candidates and their acceptance decisions are
retained for inspection.

The retention coordinate follows

t^\star=t\_{\mathrm{onset}}+\frac{w\_{\mathrm{small}}(t\_{\mathrm{onset}})}2.

Onset is the leading crossing at 1% of the background-corrected peak
height. The local calibrated narrow-peak PSF supplies the full width at
the same 1% height. Pass it through `psf=fit$psf_standard`; a
time-varying PSF gives a smoothly varying local duration. If no PSF is
supplied, a smooth lower envelope of the standard peak widths estimates
the small-peak duration. This reduces the influence of overloaded or
tailing peaks on the retention coordinate. Both standard peaks and
recovered sample profiles use this timing convention. The
relative-height fraction is configurable through
`control=list(fraction=.01)`.

A natural cubic spline interpolates the verified alkane coordinates
t^\star_c and their indices 100c, with zero second derivatives at the
two boundary anchors. If the natural spline would decrease between
anchors, monotone cubic interpolation preserves their order and still
passes exactly through them. Both the standard and sample coordinates
use the 1%-height onset plus half the local narrow-peak width measured
at the same height. Predictions outside the accepted standard range
remain unassigned by default; optional linear extrapolation uses the
boundary slopes and is flagged in the exports. Verified anchors can be
supplied directly, including a `narrow_width` column when timing fitted
profiles.

``` r

cal$anchors[, c("carbon", "apex", "start", "narrow_width",
                 "retention_time", "RI", "residual")]
cal$candidates
predict(cal, c(10, 20, 30))
```

This smooth calibration extends the alkane-index construction of [van
den Dool & Kratz (1963)](https://doi.org/10.1016/S0021-9673(01)80947-X).
[NIST describes the standard RI
conventions](https://webbook.nist.gov/chemistry/gc-ri/). Use a ladder
acquired with the sample’s column and chromatographic programme.

The Excel Run sheet records the width source and timing convention.
[`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
reuses its stored standard PSF automatically when identification is
requested.

## Column-specific retention constraints

`phase="DB1"`, `"DB5"` and `"DBWAX"` select nonpolar, semi-standard
nonpolar and polar RI classes. Only references satisfying

\|I\_{\mathrm{sample}}-I\_{\mathrm{reference}}\|\leq\texttt{ri\\tolerance}

are scored. The closest RI measurement is used when a reference has
several measurements on the selected phase class. Predicted RI records
retain their provenance in the match table. Uncalibrated queries and
spectra without eligible references remain visible in the query
diagnostics.

MSP exports sometimes contain RI values without a column class. These
remain unassigned to a phase. If the library’s documentation establishes
their column class, pass, for example, `unknown_phase="DB5"` explicitly.
`ri_tolerance=Inf` requests spectral-only searching. It is useful for
evaluating spectral scores separately from RI filtering.

NIST/OpenChrom comment summaries such as
`SemiStdNP=1000 StdNP=990 StdPolar=1300` retain their DB5, DB1 and DBWAX
column classes during import. Slash-delimited uncertainty summaries
remain available in the raw RI value. For an explicitly justified
benchmark assignment, `unknown_phase="DB5"` also admits unlabelled RI
values. These matches carry `ri_assumed=TRUE`, and the Excel and MSP
reports state the assignment. In a constrained search of an imported
library, references with missing RIs are excluded. The [indexed ICICLE
search](#indexed-icicle-scoring) considers references without RI
predictions separately.

## Spectral comparisons and angular distance

For acquired-bin ion vectors a,b, let N=\sum a_j, p=a/N and q=b/\sum
b_j. References are restricted to the query’s acquired mass bins,
including bins with zero query intensity. Let w_j\geq0 denote optional
ion weights, with w_j=1 by default.

Weighted cosine similarity is

C_w(a,b)=\frac{\sum_j w_j a_jb_j}
{\sqrt{\sum_jw_ja_j^2}\sqrt{\sum_jw_jb_j^2}}.

`cosine` returns distance 1-C_w^2. `stein_scott` applies the same
calculation after transforming intensities to I^{0.6}(m/z)^3, following
[Stein & Scott (1994)](https://doi.org/10.1016/1044-0305(94)87009-8) and
[Kim et al. (2012)](https://doi.org/10.1093/bioinformatics/bts083).

`angular` and `stein_scott_angular` instead return the corresponding
angle

\theta_w=\arccos C_w.

With fixed positive weights, this is geodesic distance between the unit
vectors obtained from \sqrt w\\a and \sqrt w\\b, with the Stein–Scott
transform added when requested. It satisfies the triangle inequality.
Zero weights omit ions, and a nonzero weighted norm is required. Since
intensities are nonnegative, 0\leq\theta_w\leq\pi/2. Angular distance
ranks references in the same order as its cosine counterpart: the
geometric metric property changes, while retrieval accuracy stays the
same. The native search shares the ranking key, avoiding extra rounding
ties from [`acos()`](https://rdrr.io/r/base/Trig.html).

``` r

w <- libraryIonWeights(lib)
matches <- librarySearch(fit, lib, calibration=cal, phase="DB5",
  ri_tolerance=30, method=c("angular", "stein_scott_angular"),
  ion_weights=w, n_matches=5)
```

### Probability distances and sample counts

`hellinger` uses the weighted square-root distance

H_w(p,q)=\sqrt{\frac{1}{2W}\sum_jw_j(\sqrt{p_j}-\sqrt{q_j})^2}, \qquad
W=\max_jw_j.

For r=(p+q)/2, define the weighted Jensen–Shannon divergence

J_w(p,q)=\frac12\sum_jw_j\left\[p_j\log\frac{p_j}{r_j}
+q_j\log\frac{q_j}{r_j}\right\].

`jensen_shannon` returns \sqrt{J_w/(W\log2)}. Zero contributions use
0\log0=0. The common bound W puts these probability distances on a 0–1
scale.

MSP libraries generally provide relative intensities, with unknown
original ion totals. The default `reference_count="auto"` uses an
explicit `Pseudocount`/`Ion_total` tag when supplied; otherwise it
assigns the reference the same total as the sample spectrum.
`reference_count="query"` always uses this balanced convention, and
`"library"` uses the stored library intensity scale.

For effective reference total M, the multinomial divergence is

D_w=2\sum_jw_j\left\[Np_j\log\frac{p_j}{u_j}
+Mq_j\log\frac{q_j}{u_j}\right\], \qquad u=\frac{Np+Mq}{N+M}.

With M=N, it simplifies to

\boxed{D_w=4N J_w(p,q).}

Thus balanced multinomial deviance has the same ranking as weighted
Jensen–Shannon, with its absolute scale determined by the sample’s
retained pseudocount. At a fixed N, it is symmetric in the spectral
shapes. Each ion contributes a nonnegative Jensen gap. Nonconstant
weights give an importance-weighted composite divergence; uniform
weights and known totals give the ordinary multinomial likelihood-ratio
statistic. Native evaluation uses nonnegative scalar gaps and a local
series near equality, avoiding cancellation amplified by large counts.

`query_total` preserves the sample total; `library_total` records the
reference’s stored/restored total. `reference_total` and
`reference_count` show the effective comparison convention, and
`library_mass_coverage` records acquisition coverage. For an
L1-normalized matrix, supply its original totals through `pseudocount=`.
A `gcmsDeco` fit supplies them automatically. Explicit count tags also
preserve totals through MSP export and re-import.

Scores run from 0 to 1000, with larger values better. Angular scores are
1000(1-2\theta/\pi); distances remain in radians. Probability and
count-based scores follow the definitions in
[librarySearch()](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md).
Compare scores within a method and weighting convention.

## Ion uniqueness weights

[libraryIonWeights()](https://tomwenseleers.github.io/GCMSprime/reference/libraryIonWeights.md)
computes smoothed inverse-document-frequency weights. If L nonempty
reference spectra are available and d_j contain ion j,

w_j\propto\left\[1+\log\frac{L+1}{d_j+1}\right\]^\alpha.

Weights are normalized to mean one. An ion is counted when it reaches at
least 1% of the acquired-bin base peak; `min_relative` controls this
threshold. `power` sets \alpha, default 1. For cosine matching,
`power=2` corresponds to multiplying spectral amplitudes by the usual
inverse-document-frequency factor. All search methods accept the same
reusable weight vector.

``` r

w <- libraryIonWeights(lib, mass=33:550, min_relative=.01, power=1)
attr(w, "frequency")

hits <- librarySearch(fit, lib, calibration=cal, phase="DB5",
  method=c("multinomial", "angular"), ion_weights=w,
  reference_count="query", n_matches=5)
```

Frequency estimation reads SQLite records in bounded batches and uses
native OpenMP counts. Compute the vector once per reference catalogue
and reuse it for every sample. Named custom vectors are also accepted;
unspecified masses retain weight one. Frequency-dependent weighting has
also been studied for [MS/MS library
annotation](https://doi.org/10.1021/jasms.3c00353), including
enhancement of frequently observed ions. The inverse-frequency option
here emphasizes ion rarity, and its benefit is checked directly on EI
spectra.

## Indexed ICICLE scoring

[The indexed
search](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.md)
uses two conditional logistic regressions. The first ranks compact
spectra, each represented by up to 32 nominal ion masses and six-bit
intensity codes. The second uses the original intensities over m/z
33–550. Screening uses the three strongest positive query ions, the five
strongest positive reference ions and the highest observed ion in each
spectrum. The [search
presets](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md)
specify how these checks depend on RI distance. Both stages work without
an assumed molecular ion.

For simulated query i, let T_i be its source spectrum, C_i the candidate
set including T_i, and x\_{ij} the spectral comparisons for candidate j.
At each stage we fit coefficients b by minimising

\sum_i \left\\\log\sum\_{j\in C_i}\exp(x\_{ij}^{\mathsf T}b)
-x\_{iT_i}^{\mathsf T}b\right\\ +\tfrac{\lambda}{2}\lVert b\rVert_2^2 .

The final comparisons include weighted and unweighted cosine
similarities, Hellinger affinity, Jensen–Shannon similarity, overlap of
detected ions and variation in the ratios of shared ion intensities. We
generated 12,288 queries by perturbing ICICLE in-silico predicted EI
spectra, allowing for relative abundance errors, missing ions, counting
noise and low-level interference. Of these, 12,179 fell inside the
training RI window. The [training
recipe](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/icicle-search)
gives the exact candidate construction and penalties.

For a predicted RI with 95% interval half-width h and a difference d
between predicted and observed RI, define s^2 = 5^2 +
(h/t\_{3,0.975})^2. The ranking score is

\tfrac12 x\_{ij}^{\mathsf T} b +\log\left\[\frac{3000}{s}
f\_{t_3}(d/s)\right\] -1.5\log(h/60).

Here f\_{t_3} is the standard Student density with three degrees of
freedom. Its tails allow for occasional large RI errors. The middle term
compares that density with a uniform reference over 3,000 RI units. The
last term gives extra weight to precise predictions and can favour
structures familiar to the RI model. A missing width uses 60 RI units.
When the predicted RI itself is missing, both RI terms are zero and the
reference competes for places in a separate shortlist. The score is
recomputed on the original ions after retrieval. The two stages do not
accumulate evidence.

The relative weights and scale floor were selected using development
queries. The resulting score orders candidates. [Calibration on
independent
standards](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html#estimate-first-hit-probabilities-from-standards)
uses a ridge logistic regression to estimate the chance that the first
candidate has the correct connectivity. Its predictors include the lead
over the runner-up. The
[benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification)
reports performance on distinct test structures.

With `rerank=TRUE` the reference score becomes an offset in a local
conditional logistic regression. For each query with the verified
connectivity on its shortlist we fit a correction z\_{ij}^{\mathsf T}a.
The predictors include the spectral comparisons, RI discrepancies at
different scales and the predicted interval width. The penalty is
3\lVert a\rVert_2^2 on standardised covariates. If several records have
the correct connectivity they share the response weight equally. Up to
five folds grouped by connectivity supply out-of-fold scores for the
probability model. The final adjustment uses all eligible standards.
Unretrieved and known absent structures contribute errors to probability
calibration whenever the search returned a first hit.

## Accuracy and speed

The benchmark draws 500 MoNA query spectra from distinct InChIKey or CAS
groups, split into 250 development and 250 validation queries. Query
records and near-duplicate same-identity reference shapes are removed at
a normalized L1 difference of 0.05 or less. The remaining library
contains 19,066 nonempty reference spectra over nominal masses 33–550.
Ion frequencies are computed on those references. RI filtering is
disabled to measure the contribution of the spectral scores alone.

Entries are percentages for **correct first match / correct within the
top five** on the 250 validation queries. IDF and IDF² use a 1% presence
threshold, with `power=1` and `power=2` respectively.

| Method | Uniform weights | IDF | IDF² |
|:---|---:|---:|---:|
| Stein–Scott / Stein–Scott angular | 57.2 / 68.4 | 57.2 / 65.6 | 56.8 / 65.6 |
| Cosine / angular | 43.6 / 62.4 | 44.8 / 62.0 | 44.8 / 61.2 |
| Hellinger | 49.2 / 68.8 | 50.8 / 70.0 | 52.4 / 70.4 |
| Jensen–Shannon / balanced multinomial | 49.2 / 68.8 | 51.2 / 71.2 | 51.6 / 70.8 |

In this comparison, Stein–Scott with uniform weights has the best
first-match rate (57.2%). Jensen–Shannon / balanced multinomial with IDF
weights has the best top-five rate (71.2%). Using the stored library
intensity totals as multinomial counts gives 11.6% first-match and 20.8%
top-five recovery. Balancing the totals to the query reduces this scale
effect. The angular metrics reproduce their corresponding cosine
rankings.

| Method               | Search time |
|:---------------------|------------:|
| Stein–Scott          |      0.46 s |
| Cosine               |      0.41 s |
| Angular              |      0.41 s |
| Stein–Scott angular  |      0.47 s |
| Hellinger            |      0.50 s |
| Jensen–Shannon       |      2.19 s |
| Balanced multinomial |      2.23 s |

Search times are medians of three runs for all 500 queries, with IDF
weights and eight OpenMP threads on an Intel Core i9-11950H. They
include preparation of the candidates from an imported in-memory
library. Import and the 0.19 s reusable IDF calculation are separate.
The [benchmark
script](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/library_search_weights.R)
accepts a MoNA MSP file directly. The [run metadata and aggregate
results](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/results)
identify the source snapshot and retain the replicate timings.

### Effect of the retention-index window

In a separate speed test on 500 queries against 20,017 spectra,
Stein–Scott scoring took **0.810 s** without an RI filter and **0.280
s** with a ±30 RI window (2.9× faster). The five best matches for every
query agreed with an explicit search of its eligible references. The
[script](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/benchmark_native.R)
perturbs copies of the 541 bundled spectra and takes its queries from
this library. These timings measure throughput. The independent MoNA
queries above measure identification accuracy.

## Retention-index conventions and interpretation

For temperature-programmed GC, the conventional adjacent-alkane index is
linear in retention time. Isothermal Kováts indices use adjusted log
retention times. These conventions and column metadata are summarized by
[NIST](https://webbook.nist.gov/chemistry/gc-ri/). GCMSprime’s smooth
calibration uses its onset-based coordinate consistently for standards
and resolved sample profiles, with alkane targets `100 * carbon`.

A spectral score expresses agreement under its stated transformation and
weighting. The reported best matches are tentative compound annotations;
reference standards, diagnostic chemistry and the chromatographic
programme provide additional identification evidence. In multisample
fits, consensus IDs link occurrences; each occurrence can use its own
standard-derived RI.
