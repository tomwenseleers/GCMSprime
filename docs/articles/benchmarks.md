# GC–MS benchmarks

We tested **deconvolution** on simulated chromatograms with known peak
areas and **identification** on experimental spectra with known
structures. A correctly resolved peak can still have an ambiguous
library match.

[16 samples](#sixteen-simulated-chromatograms) · [100
samples](#scalability) · [ICICLE search](#icicle-identification) ·
[Window tests](#mcr-window) · [Software
comparison](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.md)

## Peak recovery in 16 samples

We simulated 16 full chromatograms, each with 10,000 scans and 550 ion
channels. Each of 1,000 compounds occurred in eight injections.
**GCMSprime alone recovered all 8,000 peaks with zero false positives**,
including all 80 shark-fin acid peaks. It also had the lowest median
absolute peak area error, **0.088%**. The next lowest was **3.59%** for
mzmine.

Each program ran separately on the same 64 GB Windows laptop. Times
include input conversion, fitting and native export, divided by 16. Area
errors are percentages for true positives (TP), with the 25th and 75th
percentiles in brackets. FP counts extra calls, including duplicates. FN
counts missed peaks.

| Workflow | Seconds/sample | Estimated rank (true 1,000) | True compounds recovered / 1,000 | TP (sensitivity) | FP | FN | Acid TP / 80 | Median absolute area error, % \[P25, P75\] |
|----|---:|---:|---:|---:|---:|---:|---:|---:|
| GCMSprime | 26.40 | **1,000 (exact)** | 1,000 | 8,000 (100%) | 0 | 0 | 80 / 80 | 0.088 \[0.040, 0.176\] |
| MS-DIAL | 10.58 | 1,199 (aligned groups) | 1,000 (989 aligned) | 7,728 (96.6%) | 2,168 | 272 | 77 / 80 | 11.87 \[4.39, 23.22\] |
| mzmine GC-EI (Wavelet) | 5.59 | 1,626 (aligned groups) | 1,000 | 7,570 (94.6%) | 832 | 430 | 66 / 80 | 3.59 \[1.46, 9.56\] |
| eRah | 21.62 | — | 1,000 | 7,172 (89.7%) | 5,615 | 828 | 70 / 80 | 12.03 \[5.62, 25.70\] |
| AMDIS | 22.59 | — | 1,000 | 7,878 (98.5%) | 9,122 | 122 | 80 / 80 | 20.74 \[14.34, 33.82\] |
| xcms + CAMERA (per sample) | 3.51 | — | 998 | 7,261 (90.8%) | 890 | 739 | 31 / 80 | 29.70 \[23.15, 38.41\] |
| xcms + CAMERA (multisample) | 8.76 | 4,167 (1,904 with calls) | 698 | 4,682 (58.5%) | 11,401 | 3,318 | 18 / 80 | 50.87 \[40.10, 61.17\] |
| MSHub | 14.21 | 1,414 | 928 | 7,179 (89.7%) | 12,184 | 821 | 50 / 80 | 15.42 \[5.96, 35.47\] |
| alsace (unimodal windowed MCR-ALS) | 188.85 | 1,506 (aligned groups) | 973 | 7,732 (96.7%) | 4,361 | 268 | 74 / 80 | 16.81 \[12.81, 21.72\] |

A compound counts as recovered if detected in at least one injection.
GCMSprime and MSHub report the number of fitted components across the
batch. The other reported counts are aligned groups. A dash means no
common count was reported. [Scoring rules](#simulation-and-scoring) ·
[Timing breakdown](#timing-boundaries) · [Differences between
workflows](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.md)

[![Time per sample, sensitivity and precision for all eight
programs](../reference/figures/simulated-16-performance.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-performance.png)

### Cross-sample compound grouping

We linked each reported group to every true compound with a correct
reciprocal match in at least one injection (spectral cosine ≥0.70 within
±30 RI). A **one-to-one** pair means that all verified members of the
group matched one compound and that compound appeared in no other group.
The next column requires all eight true occurrences as well. A **split**
counts one compound found in two or more groups. A **mixed group**
contains verified peaks from two or more compounds. Unmatched peaks
provide no evidence about group identity.

| Workflow | Reported groups | True compounds in groups | One-to-one | One-to-one, all 8 peaks | Split compounds | Mixed groups | Groups with no correct match |
|:---|---:|---:|---:|---:|---:|---:|---:|
| GCMSprime | 1,000 | 1,000 | 1,000 | 1,000 | 0 | 0 | 0 |
| MS-DIAL | 1,199 | 989 | 453 | 335 | 151 | 288 | 390 |
| mzmine GC-EI (Wavelet) | 1,626 | 1,000 | 961 | 715 | 32 | 6 | 597 |
| GNPS/MSHub | 1,414 | 928 | 788 | 659 | 140 | 0 | 342 |
| xcms + CAMERA (multisample) | 4,167 | 698 | 564 | 393 | 59 | 56 | 3,453 |
| alsace (unimodal windowed MCR-ALS) | 1,506 | 973 | 907 | 895 | 56 | 5 | 467 |

GCMSprime recovered all eight occurrences of every compound in a single
group. Of the 1,626 mzmine groups, 715 met that requirement.

How we counted aligned groups and gap-filled peaks

The windowed alsace fit placed 907 true compounds in one-to-one groups,
split 56 compounds and mixed different compounds in 5 groups. MS-DIAL
detected 1,000 true compounds in individual injections, with 989
represented in aligned groups. In separate runs CAMERA returned 8,151
pseudospectra without cross-sample IDs. In multisample mode it formed
4,167 pseudospectra, of which 1,904 had four or more detected ions in at
least one sample and 714 matched a true compound. The plots use the
per-sample CAMERA result, which had the higher occurrence F1 (0.899
versus 0.389). [Group
summary](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/group-recovery.csv)
· [Individual groups and verified
compounds](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/group-membership.csv)

We traced each observed member of the 1,199 MS-DIAL groups back to its
deconvoluted spectrum by sample and native peak ID. Gap-filled
intensities contributed no spectral matches. Of the 7,728 correctly
identified peaks, 6,698 belonged to an aligned group. The other 1,030
accounted for all detections of 11 compounds.

Among the 809 groups with a correct match, 521 pointed to a single
compound and 288 to multiple compounds. Conversely, 151 compounds
appeared in more than one group. Only 453 groups pointed to just one
compound that appeared in no other group. [MS-DIAL group-by-group
results](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/msdial-alignment.csv)
· [Matched sample peaks and group
IDs](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/factor-matches.csv)

### Quantification and spectral recovery

| Workflow | Area adjusted R² | Median absolute area error, % \[P25, P75\] | Median spectral cosine | Mean ion-support F1 | Median profile cosine |
|----|---:|---:|---:|---:|---:|
| GCMSprime | 0.999989 | 0.088 \[0.040, 0.176\] | 0.9999995 | 0.995 | 0.999994 |
| MS-DIAL | 0.870776 | 11.87 \[4.39, 23.22\] | 0.9951595 | 0.913 | 0.996933 |
| mzmine GC-EI (Wavelet) | 0.961764 | 3.59 \[1.46, 9.56\] | 0.9985995 | 0.875 | — |
| eRah | 0.853212 | 12.03 \[5.62, 25.70\] | 0.9957392 | 0.794 | 0.001678 |
| AMDIS | 0.499773 | 20.74 \[14.34, 33.82\] | 0.9972175 | 0.894 | 0.970942 |
| xcms + CAMERA (per sample) | 0.951953 | 29.70 \[23.15, 38.41\] | 0.9807221 | 0.604 | 0.971638 |
| xcms + CAMERA (multisample) | 0.762373 | 50.87 \[40.10, 61.17\] | 0.8771302 | 0.400 | 0.969511 |
| MSHub | 0.305059 | 15.42 \[5.96, 35.47\] | 0.9857457 | 0.913 | — |
| alsace (unimodal windowed MCR-ALS) | 0.457506 | 16.81 \[12.81, 21.72\] | 0.9999171 | 0.961 | 0.999971 |

Among GCMSprime’s 8,000 matched occurrences, the median absolute peak
area error was **0.088% \[0.040%, 0.176%\]** and ordinary adjusted R² on
the log₁₀ scale was **0.999989**. The 95th percentile of the absolute
error was 0.454%. Two of the 8,000 errors exceeded 5%, with a maximum of
8.64%. The area panels use ordinary least-squares regression with
pointwise 95% prediction intervals. Square axes span 7.5 to 10.5 on both
log₁₀ scales. The fits include every positive matched pair, including
observations outside the displayed limits. The dashed diagonal marks
exact area recovery.

[![Estimated versus true total-ion areas across all eight
programs](../reference/figures/simulated-16-area-predictions.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-area-predictions.png)

Areas use each program’s exported ion intensities and its acquisition
clock to convert to integrated total-ion equivalents. Accuracy is
conditional on a correct match. The first table gives the missed and
extra calls alongside it.

Compare spectral similarity and ion support

[![Reciprocal reference spectrum matches across the 16
chromatograms](../reference/figures/simulated-16-spectral-violin.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-spectral-violin.png)

[![Ion-support recovery across the eight
programs](../reference/figures/simulated-16-spectral-support.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-spectral-support.png)

The first distribution includes all reciprocal library hits. Crosses
identify hits to references absent from the sample. All cosines use
their measured values on the logit scale. Of the 8,000 GCMSprime
matches, 5,800 scored above 0.999999 and the maximum was 0.9999999902.
Each of the 1,000 shared spectra contributes one match per injection in
which its compound occurred. Exact ion-support matches occupy a separate
position at 1, with the violin showing the remaining observations.
Ion-support F1 compares the nonzero ions at or above 0.1% of each
spectrum’s own base peak and is averaged over correct matches.

### Elution profile recovery

To compare whole elution profiles, we chose the EMG compound and the
acid with the largest total simulated area in their respective classes
before examining any fit. Solid curves show fitted profiles and dashed
curves the simulated profiles, in total-ion intensity per scan. Colours
run from low to high simulated area. Each compound occurred in eight
samples and had zero true intensity in the other eight. The mean profile
cosine includes all eight positive occurrences, with a missed peak
scoring zero.

[![Recovered and simulated profiles for the selected EMG
compound](../reference/figures/simulated-16-regular-profiles.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-regular-profiles.png)

[![Recovered and simulated profiles for the selected shark-fin
acid](../reference/figures/simulated-16-acid-profiles.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-acid-profiles.png)

Across the 7,732 correctly matched alsace peaks, the median profile
cosine was 0.999971 and the median absolute area error was 16.81%.
Cosine measures agreement in shape independently of amplitude.

For alsace the solid curves show the unimodal concentration profile for
the retained peak in each injection, scaled to total-ion counts. Its
reported peak area uses the fitted height and full width at half
maximum. CAMERA supplies a representative-ion trace scaled to the
grouped area. The mzmine and MSHub exports provide spectra and areas
without a sample-specific profile in this workflow.

### Recovery of all ten shark-fin acids

All ten acids occurred in eight injections each. GCMSprime recovered all
80 with a median absolute area error of **0.136%**.

See detection counts and area errors by acid

For each acid and workflow, the first line gives the number of correctly
identified peaks out of eight. Below it are the median absolute area
error and its \[25th, 75th\] percentiles, all in percent of the true
area. A dash means that no occurrence matched. The downloadable
per-compound table also gives the median estimated-to-true area ratio
and mean matched profile cosine where available.

[TABLE]

## Scalability on 100 samples

**GCMSprime recovered all 50,000 peaks with zero false positives and
selected exactly 5,000 compounds.** We tested GCMSprime alone at this
scale.

The 100 full chromatograms contained 10,000 scans and 550 channels each.
Every one of the 5,000 distinct simulated compounds occurred in ten
randomly chosen samples. This held the mean density at 500 peaks per
sample (452–539) while reducing the proportion of samples containing
each compound from 50% to 10%. The fitter received the CDFs and an
independent PSF standard. The spectral library, retention-index scoring
key and true profiles were reserved for simulation and validation. It
used 32 initial mass-channel groups, original-ion refinement and
automatic local rank search.

| Quantity | Result |
|:---|---:|
| Estimated / true shared rank | **5,000 / 5,000 (exact)** |
| True compounds with at least one reciprocal detection | 5,000 / 5,000 |
| One-to-one matches with all ten true occurrences and no extra calls | 5,000 / 5,000 |
| True positive / false positive / missed occurrences | 50,000 / 0 / 0 |
| Sensitivity / precision | 100% / 100% |
| Shark-fin acid occurrences recovered | 500 / 500 |
| Median absolute peak area error, matched peaks (% \[P25, P75\]) | 0.062 \[0.027, 0.118\] |
| Median absolute peak area error, matched acids (% \[P25, P75\]) | 0.072 \[0.034, 0.132\] |
| Adjusted R² for log₁₀ areas | 0.999997 |
| Original-ion quasi-GIC | 244,153,341.1 |
| Initialisation / joint analysis / export (s/sample) | 7.76 / 57.85 / 1.90 |
| Elapsed time per sample / whole batch | 67.65 s / 112.76 min |
| Sampled peak process-tree working set | 12.02 GiB |

We timed PSF calibration, CDF import, dictionary construction, rank
search and native exports with a 16-thread budget. We fitted the ten
pooled PSF windows in parallel and used eight workers for sample-level
fits. Allowing 4 GiB for ion blocks reduced the number of passes in a
full spectral update from 17 to four. The total time also includes
calibration on the independent standard and setup. After fitting, we
compared each spectrum against all 5,000 references. A reciprocal match
within ±30 retention-index units at cosine ≥0.70 earned one credit per
compound per sample.

The initial autoSelect regressions selected 162,302 candidates across
the 100 samples. None required a second background fit. In the final
search, five factors seen in only one sample could be explained by
spectra present in other samples and by the tails of overlapping peaks.
Reassigning these signals reduced the rank from 5,005 to **5,000**. The
search also refined the limits of 7,822 profiles.

Each of the 5,000 factors corresponded to a different compound in
precisely its ten injections. No compound split across factors and no
factor combined two identities. All 500 shark-fin acid peaks were
recovered. The 95th percentile of the absolute peak area error was
0.267% and the largest error was 3.12%.

[Simulation and
scoring](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/rank5000)
· [Results by
sample](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/rank5000/by-sample.csv)
· [Accepted
changes](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/batch-search.csv)

## Identification against 87 million ICICLE in-silico predicted EI spectra

We searched **1,000 experimental NIST 23 replicate EI spectra** with
measured DB-5-family retention indices against the [ICICLE
library](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.md).
Each query represents a different compound. A correct hit has the same
14-letter InChIKey connectivity, irrespective of stereochemistry. Counts
are out of 1,000, including compounds absent from the part searched.

| Library and search | In shortlist | First hit | Top 5 | Top 20 | Seconds for 1,000 |
|:---|---:|---:|---:|---:|---:|
| Part 00, 8,726,099 spectra | 975 | 678 | 882 | 957 | 1.98 |
| All 87,260,988 spectra, fast | 967 | 650 | 853 | 923 | 8.64 |
| All, fast with local ranking | 967 | **692** | **888** | **946** | 8.66 |
| All, extended | 978 | 651 | 855 | 922 | 29.56 |

The full collection contained all 1,000 structures and many more
competing isomers than part 00, which contained 994 of the 1,000.
Extending the shortlist returned 651 correct first hits in 29.56 s,
compared with 650 in 8.64 s for fast search. With local ranking, **348
of 359** first hits assigned at least 90% probability were correct
(**96.9%**).

**How independent is this test?** The query spectra were excluded from
ranking and probability fitting. The separate RI predictor had seen 725
of these structures in training. In the 130-compound RI test and
scaffold holdouts, fast search placed 54 first and 93 within five. Local
ranking gave 65 and 98, respectively. On 156 external MACE spectra with
no direct NIST key or CAS mapping, the same adjustment changed the
number of first hits from 41 to 35. Check transfer to your samples
before adopting a local model. See the [calibration
results](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html#check-calibration).

The 16-thread timings include retrieval and scoring on the cached index.
They exclude download, index construction and model training.

Timing, training and the ion filter

**Timing and filtering.** These are wall times for the R 4.5.0 search on
a 64 GB Windows laptop with 16 threads and a reusable index. They
include reading and rescoring the original intensities and returning 20
candidates per query. Download, index construction, one-off fitting on
3,688 separate NIST replicate spectra (4.86 seconds after retrieval) and
scoring against the answer key are excluded. R 4.6.2 returned the same
ranked structures. Treat differences of a few hundredths of a second as
timing variation. In a separate check with a fixed ±150 RI window, the
[simple ion
filter](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md)
retained 990 of 991 eligible correct references while eliminating 85.7%
of the comparisons. [Benchmark code and aggregate
results](https://github.com/tomwenseleers/GCMSprime/tree/master/benchmarks/icicle-search).

## Single-sample and joint fits on the same window

In a 150-scan window GCMSprime recovered all 120 interior peaks with a
median absolute area error of **0.158%**. The first injection containing
the acid illustrates why we compared the same eight peaks under both
conditions. Their median error was **0.782%** for sample 002 alone and
**1.04%** for that injection in the joint fit. The [window
comparison](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#mcr-window)
includes R ALS, the MATLAB MCR-ALS toolbox, CANDECOMP/PARAFAC and
flexible PARAFAC2. It separates independent starts from runs given the
GCMSprime starting factors.

See also [matrix and tensor
methods](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#matrix-and-tensor-factorisation-approaches)
and [commercial GC–MS
software](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#commercial-gcms-deconvolution-software).
The commercial comparison is based on vendor documentation.

## Experimental design and reproducibility

### Simulation and scoring

We simulated **16 full chromatograms** of **10,000 scans × 550 ion
channels** (m/z 30–579), about 50 minutes per injection. Each of the
**1,000 compounds** occurred in eight randomly chosen samples, giving
**8,000 peaks** in total. Of these compounds, 990 had exponentially
modified Gaussian (EMG) peaks and ten had shark-fin acid peaks. Both
broadened with increasing concentration. The simulation included
overdispersed counts, a smooth background, up to 2.93 seconds of
retention drift and about 2% variation in scan spacing.

Each recovered spectrum competes against all 1,000 references, including
compounds absent from that sample. A true positive requires a reciprocal
best match with spectral cosine ≥0.70, within ±30 simulated RI units, to
a compound present in that sample. The score allows one credit per
sample and reference. Extra calls, including duplicates, count as false
positives. Sensitivity uses all 8,000 occurrences as its denominator.
Acid recovery uses all 80.

Here the shared rank counts distinct compounds across injections. At a
detection height of 1% of each peak’s own apex, the median number of
co-eluting peaks per scan was one, the 95th percentile was three and the
maximum was five. The fitted model separates compounds by their elution
times as well as their spectra. The unrestricted nonnegative rank of the
stacked scan-by-ion matrix is at most 550, its number of ion columns.

Simulation, noise and background

Individual chromatograms contain 479–517 true peaks. The bundled
reference spectral set
([`logconNMF::simulatedSpectra`](https://tomwenseleers.github.io/logconNMF/reference/simulatedSpectra.html))
supplies spectra on m/z 41–298. The selected spectra have compound
signal in 245 of the 550 recorded channels. A smoothly varying
background fitted to the measured gcmsData2 window supplies the
background on m/z 41–298. The additional channels carry low background.
Counts have quasi-Poisson variance proportional to the mean, with
dispersion 783.18 estimated from gcmsData2. Measured on the recorded
scan grids, the median within-compound Spearman correlation between area
and half-height width was 0.86 for EMGs and 0.94 for acids. The nominal
compound centres follow a regular grid with one deliberately close pair.
Concentration-dependent broadening and the subset present in each
injection determine the actual overlap. The retention-index (RI) scale
is synthetic and time-calibrated for each injection. Reference spectra,
occurrence labels and true rank are used in scoring.

GCMSprime, MS-DIAL and mzmine settings

GCMSprime calibrated the time-varying PSF on a separately generated
20-peak standard. It used a 16-thread budget with ten workers for pooled
PSF refinement
(`psf_control = list(standard = standard, workers = 10L)`), eight for
the sample regressions, 32 pooled mass-channel groups and the final
local rank search
(`batch = list(workers = 8L, coupling = list(penalty_search = TRUE))`).
The grouped regressions selected 26,992 candidates across the 16
injections. The background check retained the first fit in every
injection. The local search refined the limits of 1,961 profiles. It
compares changes to the original-ion GIC. It receives neither the
expected number of compounds nor their spectra. The other programs used
their local GC–EI workflows. The settings and software versions
accompany the results.

MS-DIAL 5.5.261105 used the console’s default minimum peak height of
1,000. The benchmark used nominal-mass mode for the unit-mass spectra
and ran on 16 threads. MS-DIAL exported 1,199 aligned features in mzTab.
Occurrence scoring used the 9,896 sample-level spectra from its
deconvolution files. [MS-DIAL method
file](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/msdial-simulated-16.txt)
· [Default settings verified by
@htsugawa](https://github.com/tomwenseleers/GCMSprime/pull/3)

The mzmine authors supplied the full-range GC–EI settings. mzmine 4.11.0
read the original CDFs directly. Mass detection used an intensity
threshold of 1. The chromatogram builder required four consecutive
scans, a minimum intensity and peak height of 1, and a scan-to-scan
tolerance of 0.4 Da. The Wavelet resolver required a signal-to-noise
ratio of 2, a minimum height of 1 and at least five scans. It estimated
noise by the standard deviation and baseline by the mean at the two peak
edges. GC–EI deconvolution grouped at least six ions within 0.03 min at
a minimum shape similarity of 0.65. The run covered the full 50 minutes
and recovered 2,990 of the 3,200 occurrences after minute 30.
[Executable
batch](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/extdata/mzmine-gcei.mzbatch)

We added mzmine’s GC aligner after deconvolution. It used the existing
benchmark settings of 0.10 min RT tolerance, RT weight 0.5, 0.5 Da mass
tolerance and a minimum NIST-weighted composite cosine of 0.70. Every
aligned row counted towards the estimated rank, including groups
observed in a single sample. For scoring, mzmine exported the individual
spectra, retention times and areas with the aligned row IDs. The full
run used 16 threads and a 12 GiB Java heap limit. [GC
aligner](https://mzmine.github.io/mzmine_documentation/latest/module_docs/align_gcei/align_gc_ei.html)
· [Group membership and
recovery](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/mzmine-alignment.csv)

eRah, xcms, CAMERA, AMDIS, MSHub and alsace settings

eRah used a minimum peak width of 2 seconds. The xcms matched filter
used a 2.6-second FWHM and a signal-to-noise threshold of 1.5. CAMERA
grouped peaks by FWHM with `perfwhm = 0.8` and required four ions. Both
CAMERA runs used xcms 4.6.4 and CAMERA 1.64.0 with four workers. In the
joint run, xcms first grouped corresponding ions across the 16
injections using density grouping on measured retention times (bandwidth
2.6 s, mass window 0.5 Da, minimum one sample). CAMERA grouped the
resulting 37,135 ion features into pseudospectra using the most abundant
representative of each ion feature. We rebuilt each sample’s spectrum
and area from its detected ion peaks, without gap filling or correlation
regrouping. [CAMERA multisample
grouping](https://rdrr.io/bioc/CAMERA/man/groupFWHM-methods.html) AMDIS
used `PEAKWIDTH = 16`, `SENSIT = 60`, `RESOLUTION = 0` and
`PEAKSHAPE = 0`. MSHub used its standalone deconvolution workflow.

Ron Wehrens and colleagues’ **alsace** fits multiset multivariate curve
resolution by alternating least squares (MCR-ALS). We fitted a shared
nonnegative spectrum for each local component and a separate unimodal
elution profile in each injection using `ALS::als(uniC = TRUE)`. We
joined reciprocal spectral matches across neighbouring windows, allowing
retention time to drift between injections. When two windows assigned an
injection conflicting peak apices, we kept the higher fitted total-ion
peak. [Benchmark
recipe](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/alsace-windows.R)

[Details of window selection and
merging](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html#covering-a-full-chromatogram)

### Timing boundaries

We used identical CDFs for all programs. The full-batch measurements
used GCMSprime 0.2.1 with logconNMF 0.2.2, autoSelect 0.1.2 and
autoCluster 0.1.0. GCMSprime 0.2.2 requires these updated fitting
routines and uses the same analysis code. We retained the measured runs
for the other programs. We also verified the release with GCMSprime
0.2.2 and GCMSbenchmark 0.1.14. Running the 16-sample recipe from the
Windows R 4.5 binary reproduced all 8,000 assignments and peak areas.
Re-scoring the saved 100-sample fit reproduced all 50,000 matches. These
checks are outside the timings.

[Initial candidates by
sample](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/batch-initial-selection.csv)
· [Fit
summaries](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/batch-summary.csv)
· [Local search
results](https://github.com/tomwenseleers/GCMSprime/blob/master/benchmarks/results/batch-search.csv)

Each program was timed in isolation on the same 64 GB Windows laptop
with eight physical cores and 16 logical processors. Seconds per sample
means wall time divided by 16 for the whole batch. The comparison
includes any required input conversion or staging and the program’s
native analysis. GCMSprime’s time includes reading and fitting an
independent PSF standard, the coupled fit and native results export.
Simulation, common-format result extraction and accuracy scoring are
outside the timed comparison. One run per configuration gives a
descriptive timing for these files and this machine.

| Workflow | Native analysis (s/sample) | Input conversion or staging (s/sample) | Through result extraction (s/sample) |
|----|---:|---:|---:|
| GCMSprime | 26.40 | — | 27.42 |
| MS-DIAL | 7.47 | 3.11 | 11.51 |
| mzmine GC-EI (Wavelet) | 5.59 | — | 5.78 |
| eRah | 21.62 | — | 22.21 |
| AMDIS | 19.68 | 2.91 | 23.59 |
| xcms + CAMERA (per sample) | 3.51 | — | 4.22 |
| xcms + CAMERA (multisample) | 8.76 | — | 9.26 |
| MSHub | 14.15 | 0.06 | 14.61 |
| alsace (unimodal windowed MCR-ALS) | 188.85 | — | 188.85 |

The headline time adds native analysis and separately timed input
conversion or staging. A dash means the workflow read its inputs
directly. The last column also includes extracting peak tables and
spectra into the common in-memory representation, before saving that
record or comparing it with truth.

### Reproducibility across R versions

We fitted the same 16 full chromatograms twice on the same Windows
laptop, once with R 4.5.0 and once with R 4.6.2. Both fits recovered
**all 1,000 compounds**. Each fitted factor corresponded to exactly one
compound and accounted for all eight of its occurrences. Neither fit
split a compound or mixed different compounds in one factor.

Compare the two R installations

| Measure | R 4.5.0 | R 4.6.2 |
|:---|---:|---:|
| Estimated rank / true rank | 1,000 / 1,000 | 1,000 / 1,000 |
| True positives / false positives / misses | 8,000 / 0 / 0 | 8,000 / 0 / 0 |
| Shark-fin acid peaks recovered | 80 / 80 | 80 / 80 |
| Original-ion GIC | 32,500,294.153 | 32,479,513.122 |
| Absolute peak area error (%) | 0.08793 \[0.03969, 0.17597\] | 0.08885 \[0.03948, 0.17696\] |
| Median absolute acid area error (%) | 0.13612 | 0.16220 |
| Adjusted R² for log₁₀ areas | 0.99998887 | 0.99998727 |
| Standard calibration and other overhead (s/sample) | 0.36 | 0.36 |
| CDF import, pooled PSF and ion grouping (s/sample) | 8.42 | 8.45 |
| Grouped regressions, joint fit and rank search (s/sample) | 15.81 | 15.83 |
| Result construction and export (s/sample) | 1.81 | 1.87 |
| Wall time (seconds per sample) | **26.40** | **26.52** |
| Peak working set (GiB) | 6.56 | 6.67 |

All 8,000 assignments agreed. The median absolute difference in peak
area between builds was **0.021%** of the R 4.5.0 estimate. For 27 peaks
the difference exceeded 1%. The largest difference was **5.52%** for
compound 94 in sample 001. The GICs differed by 0.064%. The table
reports absolute area errors against simulation truth as the median
\[25th, 75th percentiles\] and adjusted R² from a least-squares
regression of log₁₀ estimated area on log₁₀ true area.

The software comparison uses the R 4.5.0 run. Both fits used ten
independent workers for the ten pooled PSF windows, then eight workers
with two threads each for sample initialisation. We timed calibration on
an independent standard, reading the CDFs, fitting, rank selection and
native export. We scored the saved results separately. Peak memory is
the largest sampled sum of working sets across R processes. These are
single runs of two installations, using Matrix 1.7-8 and 1.7-6,
respectively. Their timings describe the complete installations. [Paired
results and times by
stage](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gcmsprime-r-versions.csv).

### Convergence behaviour

In a separate run on the 16 chromatograms, the original-ion GIC
decreased monotonically from 45,341,945 to 32,500,294 over 11 sweeps.
The blind fit finished within **0.50%** of the GIC obtained after the
same 11 sweeps from the true elution profiles and identities. Both runs
estimated spectra, peak shapes, areas and background from the observed
counts.

[![Original-ion GIC over 11 sweeps of the blind fit on 16 full
chromatograms](../reference/figures/full-benchmark-gic-gap.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/full-benchmark-gic-gap.png)

The curve joins 41 recorded values. Each sweep can update several blocks
of the model. We divide the absolute difference in final GIC by the
magnitude of the GIC from the truth-initialised fit. This empirical gap
measures agreement between two starts.

[Block-level GIC
trace](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-trace.csv)
· [Final GIC
values](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/gic-gap.csv).

## Reproduce the deconvolution benchmark

Install the programs and set their local executable paths in the named
list `control`. The included R recipe generates the common CDFs and
their scoring key, fits the programs sequentially, then scores the saved
fits. [Engine setup and control
list](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/INSTALL.md).

``` r

bench <- system.file("benchmarks", package = "GCMSbenchmark", mustWork = TRUE)
source(file.path(bench, "simulated-16.R"))
directory <- "full-chromatograms"
prepareFullBenchmark(directory)
methods <- c("GCMSprime", "MS-DIAL", "mzmine", "MSHub", "AMDIS", "xcms+CAMERA", "eRah",
             "xcms+CAMERA-multisample", "alsace")
for (m in methods) fitFullBenchmark(directory, m, control[[m]], ncores = 16L)
for (m in methods) scoreFullBenchmark(directory, m)
native <- readRDS(file.path(directory, "runs", "GCMSprime", "native.rds"))
GCMSprime::GIC(native$result)
collectFullBenchmark(directory, methods, file.path(directory, "results"))
source(file.path(bench, "plot-simulated-16.R"))
plotBenchmark16(file.path(directory, "results"), file.path(directory, "figures"))
```

Install the optional alsace workflow

The optional alsace run uses alsace 1.30.0, ALS 0.0.7, ptw and
NMFbenchmarks for the local rank test. The archived alsace version can
be installed with
`remotes::install_github("bioc/alsace@d0e09b283da2b4869d5d6e6801399676246bc5bc")`.
[alsace
source](https://github.com/bioc/alsace/tree/d0e09b283da2b4869d5d6e6801399676246bc5bc)
·
[NMFbenchmarks](https://github.com/tomwenseleers/logconNMF/tree/master/NMFbenchmarks)

Download the underlying results and input checksums

[CDF
checksums](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/inputs.csv)
· [Reference
spectra](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/reference-library.rds)
· [Occurrence and area
matrices](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/settings.rds)
· [Summary and timing
components](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/benchmark.csv)
· [Matched
peaks](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/matches.csv)
· [Per-acid
recovery](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/acid-by-compound.csv)
· [Recovery by abundance
quartile](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/sensitivity-by-area.csv)
· [Software
versions](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/versions.csv)
· [Serial run
log](https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSbenchmark/inst/benchmarks/results/run-order.csv).
The numerical input hashes cover scan times, masses and intensities. The
whole-file hashes also include the CDF export timestamp.
