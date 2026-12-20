# Comparison with other GC–MS software

GCMSprime fits the original ion counts across the batch. It estimates
the number of compounds, shares one spectrum per compound and fits a
separate log-concave peak in every sample where the compound occurs. The
same workflow searches experimental libraries and the [complete ICICLE
collection](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.md)
with GCMSprime’s predicted retention indices.

We found this combination only in GCMSprime among the open-source and
commercial packages reviewed. We measured deconvolution accuracy on the
[eight-program
benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#sixteen-simulated-chromatograms).
For [commercial products](#commercial-gcms-deconvolution-software) we
compared documented features.

## How programs separate and group peaks

In the 16-sample benchmark, GCMSprime recovered all eight occurrences of
each of 1,000 compounds in exactly one group. The closest result on this
measure was 895 complete groups for alsace. AMDIS came closest on the
number of individual peaks recovered, with 7,878 of 8,000 and 9,122
extra calls. [Peak
counts](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#sixteen-simulated-chromatograms)
· [Group
assignments](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#cross-sample-compound-grouping)

| Workflow | How the workflow resolves or groups peaks |
|:---|:---|
| **MS-DIAL** | Model peaks are detected within each chromatogram before alignment. Smoothing, peak-detection thresholds and the deconvolution window affect which weak or overlapping components yield spectra. [MS-DIAL GC–MS tutorial](https://github.com/systemsomicslab/mtbinfo.github.io/blob/master/MS-DIAL/tutorial.md) |
| **mzmine GC-EI (Wavelet)** | Wavelet resolves ion peaks within each injection. The GC aligner groups deconvolved peaks across injections by spectrum and retention time. [GC–EI alignment](https://mzmine.github.io/mzmine_documentation/latest/module_docs/align_gcei/align_gc_ei.html) |
| **eRah** | Filters and resolves each sample before aligning compounds. Minimum peak width and detection thresholds influence which local spectra survive deconvolution. [eRah manual](https://cran.r-project.org/web/packages/erah/vignettes/erah-manual.html) |
| **AMDIS** | Representative ion traces supply the model peak shapes. Component width, resolution, sensitivity and shape settings affect splitting in crowded intervals. [NIST user guide](https://chemdata.nist.gov/mass-spc/amdis/docs/amdis.pdf) |
| **xcms + CAMERA (per sample)** | The matched filter detects individual ion peaks with a specified width and signal-to-noise cutoff. CAMERA then groups detected ions into pseudospectra. Peak detection errors can therefore propagate into spectral grouping. [CAMERA](https://doi.org/10.1021/ac202450g) |
| **xcms + CAMERA (multisample)** | Corresponding ion peaks are grouped across samples before CAMERA assembles pseudospectra. Only observed ions contribute to a sample call. |
| **GNPS/MSHub** | NMF separates compounds using aligned peak integrals across samples. Integration discards the scan-by-scan shapes that can help distinguish co-eluting compounds. [Aksenov et al.](https://doi.org/10.1038/s41587-020-0700-3) · [GNPS workflow](https://ccms-ucsd.github.io/GNPSDocumentation/gc-ms-deconvolution/) |
| **alsace** | Unimodal multiset MCR-ALS in overlapping windows, followed by reciprocal spectral matching across neighbouring windows. |

**What the group count measures.** GNPS/MSHub estimated 1,414 spectral
factors. MS-DIAL and mzmine reported 1,199 and 1,626 aligned groups,
respectively. An aligned group can contain peaks from different
compounds or only part of one compound’s occurrences. The [group
analysis](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#cross-sample-compound-grouping)
counts both types of error separately.

## Commercial GC–MS software

The nine commercial workflows below have no published results on these
16 chromatograms. A comparison of their features cannot establish their
sensitivity, false-positive counts or peak area errors on this dataset.

[ChromaTOF
Sync](https://www.leco.com/instrument/chromatof-sync-data-alignment/)
co-processes multiple injections.
[MassHunter](https://www.agilent.com/cs/library/usermanuals/public/G3335-90243_Unknowns_Analysis_Familiarization-en.pdf#page=27)
lets users set a correlation window, and
[AnalyzerPro](https://spectralworks.com/2016/07/08/using-analyzerpro-in-the-metabolomics-workflow/)
exposes peak width, height, area and signal-to-noise thresholds. [Lu et
al.](https://doi.org/10.1016/j.trac.2007.11.004) found that component
width was the most influential setting in the versions of AnalyzerPro,
ChromaTOF and AMDIS they evaluated.

GCMSprime uses a [generalised information
criterion](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.md)
to decide whether the improvement in fit justifies another component.
The vendor guides we reviewed describe no equivalent criterion for joint
rank selection coupled with a search of ICICLE and GCMSprime’s RI
predictions.

Vendor documentation for the nine workflows reviewed

- [ACD/Labs Spectrus (MS Structure ID
  Suite)](https://www.acdlabs.com/products/spectrus-platform/ms-structure-id-suite/)
- [Agilent MassHunter Unknowns
  Analysis](https://www.agilent.com/cs/library/usermanuals/public/G3335-90243_Unknowns_Analysis_Familiarization-en.pdf#page=27)
- [LECO ChromaTOF / ChromaTOF
  Sync](https://www.leco.com/instrument/chromatof-sync-data-alignment/)
- [Markes / SepSolve ChromSpace
  1D](https://markes.com/separationanalysisdata/data-analysis/chromspace-1d)
- [MsMetrix GC-Analyzer /
  GCxGC-Analyzer](https://www.msmetrix.com/our-products/gc-analyzer/)
- [Shimadzu LabSolutions Insight Explore
  GCMS](https://www.shimadzu.com/an/products/software-informatics/software-option/labsolutions-insight-explore-gcms/features.html)
- [SpectralWorks
  AnalyzerPro](https://spectralworks.com/2016/07/08/using-analyzerpro-in-the-metabolomics-workflow/)
- [Thermo Scientific
  TraceFinder](https://documents.thermofisher.com/TFS-Assets/CMD/Technical-Notes/tn-10624-gc-ms-deconvolution-plugin-tracefinder-tn10624-en.pdf#page=4)
- [Wiley KnowItAll GC Expert / MS
  Expert](https://sciencesolutions.wiley.com/wp-content/uploads/2025/09/07_Training-GC-MS_Process_And_Analysis.pdf)

Other tools also combine retention and spectral evidence.
[GCMS-ID](https://gcms-id.ca/about) searches its own predicted spectra
and retention indices. The [ICICLE
project](https://github.com/coleygroup/icicle) provides the spectral
predictions and retrieval code. The [GCMSprime identification
benchmark](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification)
evaluates our search separately from deconvolution.

## Matrix and tensor factorisation approaches

In chemometric terminology, the shared-spectrum fit is a form of
**multiset multivariate curve resolution**. It estimates a separate
elution profile on each sample’s scan grid and a common mass spectrum
per compound. Historical names for this approach to resolving mixtures
include *self-modelling curve resolution* (SMCR) and *self-modelling
mixture analysis* (SMMA). The fit here uses log-concave profiles, allows
retention-time drift and selects compounds, sample occurrences and
spectral ions by GIC. These simulated counts use quasi-Poisson noise.
[Camp](https://pages.nist.gov/pyMCR/) · [Lawton &
Sylvestre](https://doi.org/10.1080/00401706.1971.10488823)

**CANDECOMP (canonical decomposition) and PARAFAC (parallel factor
analysis) are two names for the same tensor decomposition**, usually
abbreviated CP. Each compound contributes one time profile, one spectrum
and an injection-specific amplitude. Flexible PARAFAC2 allows
sample-specific profiles and penalises deviations from a common profile
matrix after orthogonal transformation. [Cohen &
Bro](https://doi.org/10.1007/978-3-319-93764-9_9) · [Kolda &
Bader](https://doi.org/10.1137/07070111X)

Compare rank assumptions and peak constraints

| Matrix or tensor method | How rank enters the fit | Limitation for these chromatograms |
|:---|:---|:---|
| **MCR-ALS, conventional GC–MS NMF and unimodal NMF** | The analyst supplies the component count, often after an exploratory analysis. | Nonnegativity allows multiple maxima within a profile. Unimodality rules those out but still allows irregular shoulders and tails. [Unimodal NMF](https://doi.org/10.1109/ICASSP39728.2021.9414631) · [MCR-ALS](https://doi.org/10.6028/jres.124.018) · [GC–MS NMF](https://doi.org/10.1016/j.talanta.2004.09.017) |
| **Simultaneous NMF** | A common factor links datasets at a specified rank. | Sharing spectra helps across samples. The basic factorisation leaves each compound’s elution shape unrestricted and supplies no chromatographic rule to choose between one broad peak and two neighbouring factors. [Lee et al.](https://doi.org/10.1371/journal.pone.0048238) |
| **Global parametric GC–MS analysis** | Candidate compound models are specified and fitted jointly. | The chosen peak family must describe the peaks in every sample. A good exponentially modified Gaussian model for a regular peak can leave a systematic residual at the sharp trailing edge of a shark-fin acid. [Van Stokkum et al.](https://doi.org/10.1016/j.chemolab.2008.10.004) |
| **PARAFAC and shifted PARAFAC** | Diagnostics such as core consistency compare specified ranks. | Standard trilinearity fixes each compound’s elution shape across samples up to amplitude. Allowing a retention shift moves the peak, while its width and asymmetry remain fixed. The simulated peaks broaden with concentration. [Core consistency](https://doi.org/10.1002/cem.801) · [Shifted factor models](https://three-mode.leidenuniv.nl/pdf/h/harshmanhonglundy2003i.pdf) |
| **Classical PARAFAC2 and PARADISe** | PARADISe compares candidate ranks within retention intervals. A later automated workflow also selects and evaluates models. | PARAFAC2 lets profiles move, but their cross-products after scaling must agree across samples. Differential broadening changes how much neighbouring peaks overlap and can violate that condition. Choosing an interval model also leaves the task of assigning unique compounds across the chromatogram. [Automated PARADISe](https://doi.org/10.1016/j.trac.2021.116451) · [PARADISe](https://doi.org/10.1016/j.chroma.2017.04.052) |
| **Flexible and fully constrained PARAFAC2** | Both cited formulations fit a specified number of components. | Flexible coupling relaxes the cross-product condition. AO-ADMM can impose sparsity, smoothness or nonnegativity on all modes. The analyst still specifies the rank and relevant regularisation settings in these least-squares fits. [Cohen and Bro](https://doi.org/10.1007/978-3-319-93764-9_9) · [Roald et al.](https://doi.org/10.1137/21M1450033) |
| **Shift-invariant trilinearity and PARAFAC2×N** | Both fit a chosen model order. | A shifted copy of a common peak cannot reproduce concentration-dependent broadening. PARAFAC2×N accommodates drift in multiple separation dimensions. Its coupling constraints still leave the number of compounds to be selected. [Shift-invariant trilinearity](https://doi.org/10.1002/cem.3501) · [PARAFAC2×N](https://doi.org/10.1016/j.aca.2023.340909) |

Ion-count variance in this simulation rises with the mean. Unweighted
least squares assigns the same cost to an absolute residual at every
intensity. Poisson MCR and KL-based NMF allow for signal-dependent
variance. GCMSprime also estimates overdispersion, which determines how
large a gain in fit must be to justify another profile or fragment ion.
[Cichocki et al.](https://doi.org/10.1002/9780470747278) · [Lavoie et
al.](https://doi.org/10.1016/j.chemolab.2016.02.006)

### Automatic rank selection

GCMSprime starts with grouped L₀ regression against shifted copies of
the chromatographic response. It then tests local additions, deletions
and fusions against the original-ion information criterion. [Algorithm
and
objective](https://tomwenseleers.github.io/GCMSprime/articles/algorithm.md)

Among the published tests of conventional NMF on noisy simulated data
that we reviewed, the largest rank recovered exactly was **150**, which
Squires et al. selected by minimum description length on a 1,000 × 2,000
matrix. [Squires et al., Figs.
1–2](https://doi.org/10.1162/NECO_a_00980)

[PARADISe](https://doi.org/10.1016/j.chroma.2017.04.052) fits PARAFAC2
within retention windows. The
[protocol](https://doi.org/10.17504/protocols.io.261ge5r3wg47/v1) uses a
default upper rank of eight per window, which the analyst can raise.
That local count measures simultaneous components within an interval.
GCMSprime’s shared rank counts distinct compounds across the entire
batch.

## Window benchmark with one or 16 samples

How much does a compound gain from sharing its spectrum across
injections? We cut scans 2,445–2,594 from each of the 16 full benchmark
chromatograms around the first shark-fin acid (compound 250). These 150
scans include 550 ions, **15 distinct compounds with an apex in the
window and 120 occurrences**, plus tails from neighbouring compounds.
Sample 002 is the first injection containing the acid. Eight compounds
have their apex inside its window. The simulation determined which
window to study. Rank estimation and data-only initialisation used only
the observed counts in the selected injections.

For the eight peaks in sample 002, adding the other injections reduced
GCMSprime’s median absolute area error from **1.73% to 0.636%**. The
acid in the figure illustrates why sharing a spectrum can help when a
compound overlaps different neighbours in different samples.

![Fitted and true shark-fin profiles for the same injection, analysed
alone and jointly using data-only starts and the supplied interior
ranks.](figures/window-acid-mcr.png)

Fitted and true shark-fin profiles for the same injection, analysed
alone and jointly using data-only starts and the supplied interior
ranks.

Rank diagnostics, starting values and scoring

The R ALS package takes starting concentrations. Its data-only runs here
used NNDSVD and the package’s spectra-first update and stopping
tolerance. The original MATLAB toolbox gives the analyst SVD and EFA
diagnostics for choosing the rank. Its data-only runs used the authors’
pure-variable initialisation. Both MCR solvers used nonnegativity and
per-injection unimodality. For a reproducible automatic comparison we
applied the same permutation rule to both. We permuted scan order
independently within each sample and ion 19 times and retained
consecutive singular values above their pointwise 95th-percentile null
values. We compared the covariance and correlation versions. Channel
standardisation affects only this rank diagnostic. [R ALS
manual](https://cran.r-project.org/web/packages/ALS/ALS.pdf) · [MCR-ALS
2.0 toolbox](https://mcrals.wordpress.com/download/mcr-als-2-0-toolbox/)

Both panels show the same acid in sample 002. Sharing the spectra across
injections changed the recovered area from 66.61% to 110.33% for R ALS
and from 210.77% to 102.40% for MCR-ALS 2.0. The tables summarise the
acid ratio across the positive injections in each fit. We matched shared
spectra to interior identities one-to-one at cosine ≥0.70, then called
an occurrence above 1% of that factor’s largest area across the selected
injections. In the single sample this includes each positive factor. An
extra call counted as a real tail if both its spectral and temporal
cosines reached 0.70 against a distinct outside-window compound
contributing at least one count. Area accuracy is scored on
true-positive interior occurrences. Acid area recovery is scored across
all injections in which the acid was present. Timings are single serial
measurements on the benchmark laptop (R 4.5.0, ALS 0.0.7, MATLAB R2025b,
four MATLAB computational threads). They include rank diagnostics for
automatic runs and process startup for MATLAB. [Per-occurrence results
and solver-only
timings](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

### Sample 002 on its own

| Rank and start | Solver | Rank | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Seconds |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Automatic, calibrated PSF | GCMSprime | 8 | 8/8 | 0 | 0 | 1.73 \[1.19, 2.82\] | 0.193–9.66 | 98.34% | — |
| Covariance, data-only | R ALS | 4 | 4/8 | 0 | 0 | 32.79 \[25.38, 71.93\] | 4.89–187.58 | 0.00% | 0.33 |
| Covariance, data-only | MCR-ALS 2.0 | 4 | 4/8 | 0 | 0 | 19.78 \[7.63, 60.07\] | 3.72–148.43 | 0.00% | 31.45 |
| Correlation, data-only | R ALS | 7 | 6/8 | 0 | 1 | 29.11 \[11.15, 30.99\] | 4.06–147.76 | 0.00% | 0.50 |
| Correlation, data-only | MCR-ALS 2.0 | 7 | 7/8 | 0 | 0 | 4.09 \[1.99, 13.80\] | 0.702–30.54 | 0.00% | 31.92 |
| Interior count supplied, data-only | R ALS | 8 | 7/8 | 0 | 1 | 30.22 \[15.14, 32.20\] | 1.86–136.96 | 66.61% | 0.14 |
| Interior count supplied, data-only | MCR-ALS 2.0 | 8 | 8/8 | 0 | 0 | 7.14 \[2.64, 9.20\] | 0.920–110.77 | 210.77% | 27.05 |

Area errors are percentages of the true area for the correctly detected
interior peaks in the TP column. Brackets give the 25th and 75th
percentiles. The range gives the smallest and largest errors. Real tails
come from identified compounds with an apex outside the window. The
single-sample GCMSprime run overlapped a website build, so its time is
omitted.

The pure-variable MCR-ALS fit identified all eight compounds when given
the interior count. It assigned **211% of the true acid area** to the
acid factor, with a second contribution on its leading edge. Neither
automatic rank diagnostic recovered the acid in this single injection.

### All 16 samples fitted together

| Rank and start | Solver | Rank | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Seconds |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Automatic, calibrated PSF | GCMSprime | 19 | 120/120 | 21 | 0 | 0.160 \[0.078, 0.408\] | 0.0013–2.11 | 99.74% | 331.73 |
| Covariance, data-only | R ALS | 6 | 48/120 | 0 | 45 | 24.43 \[7.06, 69.56\] | 0.529–571.78 | 0.00% | 13.09 |
| Covariance, data-only | MCR-ALS 2.0 | 6 | 48/120 | 0 | 45 | 21.71 \[14.19, 44.85\] | 0.315–399.49 | 0.00% | 36.56 |
| Correlation, data-only | R ALS | 16 | 120/120 | 11 | 57 | 2.68 \[0.812, 4.89\] | 0.035–34.78 | 101.62% | 80.98 |
| Correlation, data-only | MCR-ALS 2.0 | 16 | 120/120 | 5 | 16 | 2.03 \[1.18, 4.27\] | 0.118–16.04 | 101.95% | 89.55 |
| Interior count supplied, data-only | R ALS | 15 | 120/120 | 7 | 49 | 2.40 \[1.10, 5.41\] | 0.039–35.35 | 102.88% | 59.95 |
| Interior count supplied, data-only | MCR-ALS 2.0 | 15 | 120/120 | 4 | 13 | 1.99 \[1.09, 3.82\] | 0.023–16.10 | 102.57% | 84.91 |

Standardising ion variances before rank selection changed the estimated
count from **6 to 16**. Both MCR implementations then recovered all
**120** interior occurrences. R ALS also called **57** occurrences
without a corresponding interior compound or identifiable tail. For the
MATLAB toolbox this count was **16**. With the interior rank of 15
supplied, their median absolute area errors were **2.40% \[1.10%,
5.41%\]** for R ALS and **1.99% \[1.09%, 3.82%\]** for MCR-ALS. Some
factors can account for genuine signal from beyond either window
boundary.

For comparison, the calibrated GCMSprime fit selected **19** factors,
recovered **120/120** interior occurrences and assigned its **21**
additional calls to identifiable tails, leaving **zero unassigned
calls**. Median absolute area error was **0.160% \[0.078%, 0.408%\]
across all 120 interior occurrences**, and median acid area recovery
across the eight positive injections was **99.74%**. Scoring just the
same eight peaks in sample 002 gives **0.636%** area error in the joint
fit, compared with **1.73%** when that injection was analysed alone.
With data-only starting factors and the interior count supplied, the
corresponding joint-fit errors for those same eight peaks were **4.09%
for R ALS** and **1.738% for MCR-ALS 2.0**. The latter matches the
accuracy of the automatic single-sample GCMSprime fit on this window.
Reading the window CDFs, estimating the dictionary, fitting and
exporting the batch took **331.73 s**, with another **5.63 s** to
calibrate the independent PSF standard. [Reference fits, settings and
timing
scopes](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

### Solver controls using GCMSprime initialisation

In sample 002, **GCMSprime followed by MCR-ALS** recovered all eight
compounds with **0.44%** median absolute area error and **100.52%** acid
area recovery. The corresponding figures for MCR-ALS started from its
own pure-variable estimates at the same rank were **7.14%** and
**210.77%**. The control measures how well each solver refines an
already resolved set of spectra, given the GCMSprime background and
component count. The raw-data results above measure performance with
each method’s data-only initialisation.

Settings and detailed results with common starting factors

How much does the choice of starting spectrum and background affect the
subsequent fit? For this control, GCMSprime supplied the starting
factors. For sample 002 it used an independently measured PSF standard
and the observed counts of that injection alone. Its grouped PSF fit
(`splogconNMF`) produced **eight candidate spectra**, their elution
profiles and an estimated background. All eight spectra were passed to
the MCR methods. For the batch, GCMSprime constructed **27 cross-sample
candidates** before shared-factor refinement. We supplied **19** to each
solver, choosing successively by total area times the squared length of
the unit spectrum after projection away from the spectra already chosen.
Simulated spectra and true areas were used only for scoring.

Each solver fitted the observed counts after subtracting the GCMSprime
background. R ALS used the prepared spectra and profiles and updated
profiles first. MCR-ALS 2.0 started from the prepared spectra. The
tensor controls used the spectra and profiles to initialise their
factors. The times below start with the prepared factors. Constructing
them took **219.76 s for sample 002** and **283.99 s for the batch** in
the instrumented run, with the PSF standard already calibrated.

| Data passed to GCMSprime | Refinement solver | Rank supplied | Interior TP | Real tails | Unassigned (FP) | Median absolute area error, % \[P25, P75\] | Range, % | Acid area / truth | Refinement (s) |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sample 002 | R ALS | 8 | 8/8 | 0 | 0 | 1.91 \[0.244, 3.50\] | 0.080–8.55 | 104.69% | 0.06 |
| Sample 002 | MCR-ALS 2.0 | 8 | 8/8 | 0 | 0 | 0.440 \[0.166, 1.66\] | 0.110–8.80 | 100.52% | 23.72 |
| 16 samples | R ALS | 19 | 120/120 | 22 | 34 | 1.36 \[0.633, 2.72\] | 0.016–18.29 | 98.35% | 8.12 |
| 16 samples | MCR-ALS 2.0 | 19 | 120/120 | 20 | 15 | 1.21 \[0.711, 2.68\] | 0.020–56.27 | 96.94% | 54.08 |
| 16 samples | CP | 19 | 115/120 | 5 | 29 | 8.62 \[4.40, 17.08\] | 0.157–93.76 | 74.40% | 4.50 |
| 16 samples | Flexible PARAFAC2 | 19 | 111/120 | 5 | 56 | 17.63 \[7.98, 28.41\] | 0.565–94.35 | 76.07% | 12.59 |

### Covering a full chromatogram

For the alsace comparison we fitted all 16 injections in each of 133
overlapping windows of 150 scans, with a stride of 75 scans and the
final window ending at scan 10,000. After baseline correction of each
ion trace, we selected the local rank by parallel analysis of the
correlation matrix, using 19 permutations of scan order within each ion
and sample. We initialised the spectra by orthogonal projection (OPA)
and fitted nonnegative spectra and unimodal concentration profiles. The
local ranks ranged from 13 to 19 (median 16), and 10 windows reached the
limit of 100 ALS iterations.

Within each component we called peaks with at least 1% of its largest
peak area across samples, then aligned them with
`alsace::getPeakTable()` using complete linkage and a 0.2-minute RT
tolerance. We assigned each group to the window whose central region
contained its median apex. Across adjacent windows we joined disjoint
reciprocal best matches with full-spectrum cosine ≥0.90. Window
adjacency allowed for intersample RT drift. When both groups called an
injection and the apices differed by more than half the narrower peak’s
full width at half maximum, we retained the higher fitted total-ion
peak. For closer apices we retained the fit farther from its window
edge. Each retained call supplied its own spectrum, area and profile.
The workflow took 2,922.16 seconds for 16 samples with eight workers
(182.63 seconds per sample), including window merging. [Benchmark
recipe](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/alsace-windows.R)
· [Local ranks and
iterations](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/alsace-window-ranks.csv)

Direct tests, projected timings and the SVD limit

**osd** accepts one time-by-ion matrix. Its ICA-OSD, ICR and MCR methods
take a component count, and direct OSD takes a supplied elution profile.
[osd
manual](https://cran.r-project.org/web/packages/osd/refman/osd.html)

Both packages fitted eight supplied components to the 150-scan window
from sample 002. On the full batch, we passed all 16 matrices and the
1,000 true spectra to `alsace::doALS()` (1.30.0). Its initialisation
takes one ion column per supplied spectrum and stopped at 550 available
columns. We also passed all 160,000 scans stacked on the same 550 ions
to `osd` (0.1). Its ICA-OSD solver rejected the requested 1,000
components because ICA requires at least that many ion columns. The
windowed alsace benchmark produced 1,506 aligned groups across the
chromatogram. The 550-column limit applies to a single direct fit.
[Reproducible R
check](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/check-full-rank.R)
· [Recorded
results](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/full-rank-eligibility.csv)

A 10,000-scan chromatogram takes **133 windows** of 150 scans at a
stride of 75, placing the last window flush with the chromatogram end.
At the measured data-only, supplied-rank rates, fitting one injection at
rank eight would take **19 s with R ALS or 60 min with MCR-ALS 2.0**.
Fitting the entire 16-injection batch jointly at rank 15 would take
**2.21 h or 3.14 h**, respectively. These are serial projections from
one acid-containing window. They exclude window reconciliation and
assume the same rank, overlap and convergence time in every window. The
MATLAB projection includes a fresh process per window. Using just its
measured pure-variable initialisation and numerical solve gives **18
min** for one injection and **2.44 h** for the joint batch before I/O
and stitching.

We also timed a complete **10,000 × 550** chromatogram (sample 002)
directly. With rank **100** and the spectrum of the brightest scan in
each of 100 equal scan intervals as a start, **both R ALS and MCR-ALS
2.0 exceeded a 60-second fitting deadline** on this machine. The clock
began with the observed matrix and starting spectra already in memory.
The MATLAB measurement includes startup. [Deadline results and
reproducible
test](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks/inst/benchmarks)

There is a separate algebraic limit to rank selection by SVD. Stacking
16 chromatograms gives a **160,000 × 550** matrix with at most **550**
singular directions. Tauler’s toolbox uses the requested number of
columns of the economy SVD in its PCA reproduction step. Asking its
original `pcarep` for rank 1,000 on a 600 × 550 matrix failed when the
requested index range exceeded 550. The same dimension bound holds on
the full stack. Local elution support and cross-sample matching can
distinguish **1,000 chemical identities** even when the augmented matrix
has at most 550 independent spectral directions. This bound applies
specifically to an SVD-derived count and to this toolbox PCA step. It
places no universal ceiling of 550 on a structured, overcomplete
factorisation. [Recorded toolbox
diagnostic](https://github.com/tomwenseleers/logconNMF/blob/master/NMFbenchmarks/inst/benchmarks/toolbox-pca-rank-limit.txt)

### Reproduce the window comparisons in R

``` r

remotes::install_github("tomwenseleers/logconNMF", subdir = "NMFbenchmarks",
                        dependencies = TRUE)
library(NMFbenchmarks)
one <- benchmarkNMFWindow(2,    "ALS", rank = "parallel_cor", unimodal = TRUE)
joint <- benchmarkNMFWindow(1:16, "ALS", rank = "parallel_cor", unimodal = TRUE)
one$summary
joint$summary

installNMFtoolbox("MCR-ALS")  # once, with MATLAB installed
benchmarkNMFWindow(2, "MCR-ALS", rank = 8, unimodal = TRUE)$summary
```

To use the authors’ SVD or EFA workflow interactively, export the
observed matrices with `writeMCRProject()` and open the generated script
in MATLAB. The companion package also includes the original flexible
PARAFAC2 adapter, the nonnegative CP control, supplied PSF starts and
scripts for the full comparison. GCMSbenchmark accepts all four methods
for user-supplied ANDI-MS files.
[NMFbenchmarks](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks)
·
[GCMSbenchmark](https://github.com/tomwenseleers/GCMSprime/tree/master/GCMSbenchmark)
