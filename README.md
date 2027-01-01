# GCMSprime · GC–MS deconvolution, quantification and identification in R

<a href="https://tomwenseleers.github.io/GCMSprime/">
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="GCMSprime/man/figures/logo-dark.svg">
  <source media="(prefers-color-scheme: light)" srcset="GCMSprime/man/figures/logo-light.svg">
  <img src="GCMSprime/man/figures/logo.png" align="right" width="140" height="163" alt="GCMSprime hex logo showing resolved chromatographic peaks and their mass spectra">
</picture>
</a>

**Only GCMSprime estimated the exact number of compounds (1,000) and called all 8,000 peaks with zero false positives**
in our [comparison of eight deconvolution programs on 16 simulated chromatograms](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#sixteen-simulated-chromatograms).

With [external standards](https://tomwenseleers.github.io/GCMSprime/articles/quantification.html), GCMSprime also reports the amount of each compound in **µg per extract**, with 95% confidence or tolerance intervals.

Median absolute peak area error was **0.1%**, compared with **3.6%** for the next best program.

On a 64 GB laptop, GCMSprime estimated the **exact rank of 5,000** and recovered **all 50,000 peaks with zero false positives** in the [100-sample simulation](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#scalability).
Using a cached index, it searched **1,000 experimental spectra in 8.6 seconds**
against [87 million ICICLE in-silico predicted EI spectra](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification).

[Install GCMSprime](https://tomwenseleers.github.io/GCMSprime/articles/get-started.html) · [Benchmarks](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html) · [Function reference](https://tomwenseleers.github.io/GCMSprime/reference/index.html) · [Donate](#donate)

**No other [open-source or commercial GC–MS software](https://tomwenseleers.github.io/GCMSprime/articles/software-comparison.html)**
in our comparison combines automatic rank selection across full chromatograms,
log-concave peak fitting for each sample, quantification with external
standards and offline searches of the entire ICICLE library with predicted
retention indices.

## 1. Separate overlapping peaks in samples

Analyse a single chromatogram or fit a whole batch together. GCMSprime
estimates one mass spectrum per compound and a separate peak shape and
area in each sample. In the [16-sample simulation](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#sixteen-simulated-chromatograms)
it recovered **exactly 1,000 compounds** and grouped every peak correctly,
without being told how many compounds to expect.

[![Fitted lines and simulated points coincide for a regular peak and a shark-fin acid peak across eight injections each.](GCMSprime/pkgdown/assets/peak-recovery.png)](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#correctness-of-inferred-elution-profiles)

*Lines show the GCMSprime fit and circles the simulated values. Each colour
represents one injection within a panel. Both compounds broaden as their
concentration increases.*

**Peak area accuracy across eight programs**

[![Estimated versus true peak areas in 16 simulated chromatograms. GCMSprime’s 8,000 points closely follow the diagonal.](GCMSprime/man/figures/simulated-16-area-predictions.png)](https://tomwenseleers.github.io/GCMSprime/reference/figures/simulated-16-area-predictions.png)

*The dashed diagonal marks exact agreement. For GCMSprime, the adjusted R²
on the log₁₀ scale was **0.999985** across all 8,000 peaks.*
[Compare all eight programs](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#quantification-and-spectral-recovery)

On a 64 GB laptop, GCMSprime took **11 seconds per sample** for 16
chromatograms and **25 seconds per sample** for [100 chromatograms](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#scalability).
The larger fit peaked at **7.6 GiB of private memory** and a **13.8 GiB working set** including mapped pages. Each of its **5,000 factors**
matched one distinct compound in all ten injections where it occurred.
Median absolute peak area error was **0.061%**.

Put the sample CDF files in `chromatograms/` and an alkane ladder in
`chromatograms/standards/` for retention index (RI) calibration.

```r
library(GCMSprime)
fit <- gcmsDeco("chromatograms", output_dir = "results")
fit <- annotateRI(fit, phase = "DB5")
```

On comparable scan grids, GCMSprime first fits triplets of samples or
one doublet for a pair. It then aligns retention times,
groups the spectra and refines the peaks and rank across the full batch.
Open `results/experiment.xlsx` for peak areas and `results/consensus.msp`
for the shared spectra. The [same function fits a single sample](https://tomwenseleers.github.io/GCMSprime/articles/gcms-deconvolution.html)
when you supply a CDF file instead of a [batch directory](https://tomwenseleers.github.io/GCMSprime/articles/multisample.html).

## 2. Quantify compounds with external standards

GCMSprime also fits calibration curves using external standards to estimate
how much of each compound is present in your sample.

[Learn how to quantify compounds with pure standards or alkane ladders](https://tomwenseleers.github.io/GCMSprime/articles/quantification.html)

<a id="2-search-a-spectral-library"></a>

## 3. Search a spectral library

Choose an [Agilent or Shimadzu library exported to MSP](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html#convert-an-agilent-or-shimadzu-library-with-openchrom),
an [open library](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html) such as MACE or MoNA, or
GCMSprime’s [541 predicted methylalkane spectra](https://tomwenseleers.github.io/GCMSprime/articles/spectral-libraries.html#search-the-bundled-methylalkane-library).
Search each shared spectrum once, here within ±30 RI units on a DB-5 column.

```r
lib <- importlib("methylalkanes")  # or "MACE", "MoNA", "library.msp"
hits <- librarySearch(coef(fit), lib, phase = "DB5", ri_tolerance = 30,
                      ri = fit$retentionIndices$retention_index)
head(hits$matches)
```

[Searching without RIs and comparing alternative hits](https://tomwenseleers.github.io/GCMSprime/articles/library-search.html)

<a id="3-search-87-million-icicle-in-silico-predicted-ei-spectra"></a>

## 4. Search 87 million ICICLE in-silico predicted EI spectra

GCMSprime compares each measured spectrum and DB-5 RI with [ICICLE spectra](https://doi.org/10.5281/zenodo.22854374)
and [RIs predicted by GCMSprime](https://tomwenseleers.github.io/GCMSprime/articles/retention-prediction.html).
Allow about **230 GB** for the complete library, including downloads and
the local index. Set it up once.

```r
install.packages("hdf5r")
db <- setupICICLE(parts = 0:9)
```

In later sessions, reopen the index with `db <- openICICLE()`. Searches run offline.

```r
icicle <- searchICICLE(fit, index = db)
write.csv(icicle$matches, "results/icicle_candidates.csv", row.names = FALSE)
```

Searching **1,000 experimental NIST spectra** against **87 million ICICLE in-silico predicted EI spectra**
took **8.6 seconds** with the index cached and 16 threads. The correct
molecular connectivity ranked first for **65%** of queries and in the top five for **85%**.

[ICICLE tutorial](https://tomwenseleers.github.io/GCMSprime/articles/icicle-search.html) · [Identification benchmarks and validation](https://tomwenseleers.github.io/GCMSprime/articles/benchmarks.html#icicle-identification)

## Installation

[Install GCMSprime and run your first batch](https://tomwenseleers.github.io/GCMSprime/articles/get-started.html).
Windows binaries for R 4.5 and 4.6 install without Rtools.
Update the packages together. GCMSprime requires logconNMF ≥ 0.2.3,
autoGLM ≥ 0.1.3 and autoCluster ≥ 0.1.1.

**GCMSprime 0.2.3** · [R 4.5 ZIP](https://tomwenseleers.github.io/GCMSprime/bin/windows/contrib/4.5/GCMSprime_0.2.3.zip) · [R 4.6 ZIP](https://tomwenseleers.github.io/GCMSprime/bin/windows/contrib/4.6/GCMSprime_0.2.3.zip) · [Source](https://tomwenseleers.github.io/GCMSprime/src/contrib/GCMSprime_0.2.3.tar.gz)

<details>
<summary>Windows installation commands</summary>

In a fresh R session, paste this block into the console. R selects the matching Windows binaries and installs the dependencies from CRAN.

```r
install.packages(
  c("autoGLM", "autoCluster", "logconNMF", "GCMSprime", "ncdf4", "openxlsx",
    "DBI", "RSQLite", "jsonlite"),
  repos = c("https://tomwenseleers.github.io/autoGLM",
            "https://tomwenseleers.github.io/autoCluster",
            "https://tomwenseleers.github.io/logconNMF",
            "https://tomwenseleers.github.io/GCMSprime",
            "https://cloud.r-project.org"),
  type = "win.binary"
)
library(GCMSprime)
```

</details>

## Donate

<a href="https://icts.kuleuven.be/apps/fondsen/4001939/en/donate"><img src="GCMSprime/pkgdown/assets/GCMSprime_QR.png" align="right" width="156" height="156" alt="Open the GCMSprime donation form at KU Leuven"></a>

Thank you for using GCMSprime. We developed the software over many years
without dedicated funding. Your donation supports further development and
helps keep GCMSprime free for academic and industrial laboratories alike.

**[Donate online via KU Leuven](https://icts.kuleuven.be/apps/fondsen/4001939/en/donate)**
or scan the QR code with your phone’s camera or a QR reader. The code opens
the donation form in Dutch. You can switch to English on the form.
Banking apps and Payconiq cannot process this code.

For a **bank transfer to KU Leuven**, use IBAN `BE45 7340 1941 7789`
(BIC `KREDBEBB`). Include the structured reference **`+++400/0030/88578+++`**
so KU Leuven can allocate your gift to GCMSprime.

[Donation details and tax certificates](https://tomwenseleers.github.io/GCMSprime/articles/donate.html)

### Industrial partners

Industrial partners can commission additional GCMSprime features under a
dedicated contract. To discuss your requirements, contact Professor Tom
Wenseleers at [tom.wenseleers@kuleuven.be](mailto:tom.wenseleers@kuleuven.be).

## Selected references

<details>
<summary>Show 41 references by topic</summary>

### Sparse deconvolution, noise models and log-concave peak shapes

- de Rooi J & Eilers P (2011). [Deconvolution of pulse trains with the L₀ penalty](https://doi.org/10.1016/j.aca.2011.05.030). *Analytica Chimica Acta* **705**, 218–226.
- Fan Y & Tang CY (2013). [Tuning parameter selection in high dimensional penalized likelihood](https://doi.org/10.1111/rssb.12001). *Journal of the Royal Statistical Society, Series B* **75**, 531–552.
- Frommlet F & Nuel G (2016). [An adaptive ridge procedure for L₀ regularization](https://doi.org/10.1371/journal.pone.0148620). *PLOS ONE* **11**, e0148620.
- Ipsen A (2015). [Derivation from first principles of the statistical distribution of the mass peak intensities of MS data](https://doi.org/10.1021/ac503554u). *Analytical Chemistry* **87**, 1726–1734.
- Saumard A & Wellner JA (2014). [Log-concavity and strong log-concavity: a review](https://doi.org/10.1214/14-SS107). *Statistics Surveys* **8**, 45–114.
- Wenseleers T (2026). [autoGLM](https://tomwenseleers.github.io/autoGLM/). R package for best subset and best subset of groups selection in generalized linear models.
- Wenseleers T (2026). [autoCluster](https://tomwenseleers.github.io/autoCluster/). R package for unified exponential-family Bregman clustering and channel aggregation.

### Multivariate curve resolution, simultaneous NMF and rank selection

- Chennupati G et al. (2020). [Distributed non-negative matrix factorization with determination of the number of latent features](https://doi.org/10.1007/s11227-020-03181-6). *The Journal of Supercomputing* **76**, 7458–7488.
- de Juan A, Jaumot J & Tauler R (2014). [Multivariate curve resolution (MCR). Solving the mixture analysis problem](https://doi.org/10.1039/C4AY00571F). *Analytical Methods* **6**, 4964–4976.
- Fu Y, Matsushima S & Yamanishi K (2019). [Model selection for non-negative tensor factorization with minimum description length](https://doi.org/10.3390/e21070632). *Entropy* **21**, 632.
- Lee CM et al. (2012). [Simultaneous non-negative matrix factorization for multiple large scale gene expression datasets in toxicology](https://doi.org/10.1371/journal.pone.0048238). *PLOS ONE* **7**, e48238.
- Lee DD & Seung HS (1999). [Learning the parts of objects by non-negative matrix factorization](https://doi.org/10.1038/44565). *Nature* **401**, 788–791.
- Squires S, Prügel-Bennett A & Niranjan M (2017). [Rank selection in nonnegative matrix factorization using minimum description length](https://doi.org/10.1162/NECO_a_00980). *Neural Computation* **29**, 2164–2176.
- van Stokkum IHM, Mullen KM & Mihaleva VV (2009). [Global analysis of multiple gas chromatography–mass spectrometry (GC/MS) data sets: a method for resolution of co-eluting components with comparison to MCR-ALS](https://doi.org/10.1016/j.chemolab.2008.10.004). *Chemometrics and Intelligent Laboratory Systems* **95**, 150–163.
- Wenseleers T & Vanderaa C (2026). [logconNMF](https://tomwenseleers.github.io/logconNMF/). R package for simultaneous nonnegative matrix factorisation with log-concave profiles.

### Retention indices and mass spectral matching

- Kim S et al. (2012). [A method of finding optimal weight factors for compound identification in gas chromatography–mass spectrometry](https://doi.org/10.1093/bioinformatics/bts083). *Bioinformatics* **28**, 1158–1163.
- Stein SE & Scott DR (1994). [Optimization and testing of mass spectral library search algorithms for compound identification](https://doi.org/10.1016/1044-0305(94)87009-8). *Journal of the American Society for Mass Spectrometry* **5**, 859–866.
- van den Dool H & Kratz PD (1963). [A generalization of the retention index system including linear temperature programmed gas–liquid partition chromatography](https://doi.org/10.1016/S0021-9673(01)80947-X). *Journal of Chromatography* **11**, 463–471.

### Software in the full-chromatogram benchmark

- Aksenov AA et al. (2021). [Auto-deconvolution and molecular networking of gas chromatography–mass spectrometry data](https://doi.org/10.1038/s41587-020-0700-3). *Nature Biotechnology* **39**, 169–173. **GNPS/MSHub**.
- Domingo-Almenara X et al. (2016). [eRah: a computational tool integrating spectral deconvolution and alignment with quantification and identification of metabolites in GC/MS-based metabolomics](https://doi.org/10.1021/acs.analchem.6b02927). *Analytical Chemistry* **88**, 9821–9829. **eRah**.
- Kuhl C et al. (2012). [CAMERA: an integrated strategy for compound spectra extraction and annotation of liquid chromatography/mass spectrometry data sets](https://doi.org/10.1021/ac202450g). *Analytical Chemistry* **84**, 283–289. **CAMERA**.
- Schmid R et al. (2023). [Integrative analysis of multimodal mass spectrometry data in MZmine 3](https://doi.org/10.1038/s41587-023-01690-2). *Nature Biotechnology* **41**, 447–449. **mzmine**.
- Smith CA et al. (2006). [XCMS: processing mass spectrometry data for metabolite profiling using nonlinear peak alignment, matching, and identification](https://doi.org/10.1021/ac051437y). *Analytical Chemistry* **78**, 779–787. **xcms**.
- Stein SE (1999). [An integrated method for spectrum extraction and compound identification from gas chromatography/mass spectrometry data](https://doi.org/10.1016/S1044-0305(99)00047-1). *Journal of the American Society for Mass Spectrometry* **10**, 770–781. **AMDIS**.
- Tsugawa H et al. (2015). [MS-DIAL: data-independent MS/MS deconvolution for comprehensive metabolome analysis](https://doi.org/10.1038/nmeth.3393). *Nature Methods* **12**, 523–526. **MS-DIAL**.
- Wehrens R, Carvalho E & Fraser PD (2015). [Metabolite profiling in LC–DAD using multivariate curve resolution: the alsace package for R](https://doi.org/10.1007/s11306-014-0683-5). *Metabolomics* **11**, 143–154. **alsace**.

### Window benchmarks and related deconvolution methods

- Baccolo G et al. (2021). [From untargeted chemical profiling to peak tables – a fully automated AI driven approach to untargeted GC-MS](https://doi.org/10.1016/j.trac.2021.116451). *TrAC Trends in Analytical Chemistry* **145**, 116451. **Automated PARADISe**.
- Camp CH Jr (2019). [pyMCR: a Python library for multivariate curve resolution analysis with alternating regression](https://doi.org/10.6028/jres.124.018). *Journal of Research of NIST* **124**, 124018.
- Cohen JE & Bro R (2018). [Nonnegative PARAFAC2: a flexible coupling approach](https://doi.org/10.1007/978-3-319-93764-9_9). *Latent Variable Analysis and Signal Separation*, 89–98.
- Jaumot J, de Juan A & Tauler R (2015). [MCR-ALS GUI 2.0: new features and applications](https://doi.org/10.1016/j.chemolab.2014.10.003). *Chemometrics and Intelligent Laboratory Systems* **140**, 1–12. [MATLAB toolbox](https://doi.org/10.5281/zenodo.6334791).
- Johnsen LG et al. (2017). [Gas chromatography–mass spectrometry data processing made easy](https://doi.org/10.1016/j.chroma.2017.04.052). *Journal of Chromatography A* **1503**, 57–64. **PARADISe**.
- Lu H et al. (2008). [Comparative evaluation of software for deconvolution of metabolomics data based on GC-TOF-MS](https://doi.org/10.1016/j.trac.2007.11.004). *TrAC Trends in Analytical Chemistry* **27**, 215–227.
- Mullen KM (2022). [ALS: multivariate curve resolution alternating least squares (MCR-ALS)](https://doi.org/10.32614/CRAN.package.ALS). R package, version 0.0.7.
- Roald M et al. (2022). [An AO-ADMM approach to constraining PARAFAC2 on all modes](https://doi.org/10.1137/21M1450033). *SIAM Journal on Mathematics of Data Science* **4**, 1191–1222.

### Spectral libraries, retention databases and import tools

- Kim S et al. (2025). [PubChem 2025 update](https://doi.org/10.1093/nar/gkae1059). *Nucleic Acids Research* **53**, D1516–D1525. [PubChem retention indices](https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats%20Retention%20Index/JSON?page=1).
- Kopka J et al. (2005). [GMD@CSB.DB: the Golm Metabolome Database](https://doi.org/10.1093/bioinformatics/bti236). *Bioinformatics* **21**, 1635–1638.
- Lederbauer M, Wang R & Coley CW (2026). [Fragment-grounded neural simulation of electron ionization mass spectra at library scale](https://doi.org/10.1021/acs.analchem.6c06136). *Analytical Chemistry* **98**, 33302–33311. [ICICLE spectra](https://doi.org/10.5281/zenodo.22854374) · [GCMSprime predicted retention indices](https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1).
- MassBank of North America. [MoNA spectral repository](https://mona.fiehnlab.ucdavis.edu/). University of California, Davis. [Library downloads](https://mona.fiehnlab.ucdavis.edu/downloads).
- National Institute of Standards and Technology. [NIST/EPA/NIH Mass Spectral Library](https://www.nist.gov/srd/nist-standard-reference-database-1a). NIST Standard Reference Database 1A. [Gas chromatographic retention indices](https://webbook.nist.gov/chemistry/gc-ri/).
- Schulz S & Möllerke A (2022). [MACE – an open access data repository of mass spectra for chemical ecology](https://doi.org/10.1007/s10886-022-01364-4). *Journal of Chemical Ecology* **48**, 589–597. [MACE Release 9](https://doi.org/10.24355/dbbs.084-202608061011-0).
- Wakoli J et al. (2024). [GCMS-ID: a webserver for identifying compounds from gas chromatography mass spectrometry experiments](https://doi.org/10.1093/nar/gkae425). *Nucleic Acids Research* **52**, W381–W389. [Predicted spectra](https://gcms-id.ca/downloads).
- Wenig P & Odermatt J (2010). [OpenChrom: a cross-platform open source software for the mass spectrometric analysis of chromatographic data](https://doi.org/10.1186/1471-2105-11-405). *BMC Bioinformatics* **11**, 405. [OpenChrom](https://www.openchrom.net/).

</details>

## Citation

To cite **GCMSprime** in publications, please use the software citation and/or the accompanying preliminary manuscript draft (also available via `citation("GCMSprime")` in R and on the [Authors and Citation](https://tomwenseleers.github.io/GCMSprime/authors.html#citation) page):

**Author(s):** Tom Wenseleers, Christophe Vanderaa (KU Leuven)

**R package:**

> Wenseleers T, Vanderaa C (2026). *GCMSprime: Scalable and Automated GC–MS Deconvolution, Quantification, and Spectral Library Search in R*. R package version 0.2.3, <https://tomwenseleers.github.io/GCMSprime/>.

```bibtex
@Manual{gcmsprime_pkg,
  title  = {GCMSprime: Scalable and Automated GC–MS Deconvolution, Quantification, and Spectral Library Search in R},
  author = {Tom Wenseleers and Christophe Vanderaa},
  year   = {2026},
  note   = {R package version 0.2.3},
  url    = {https://tomwenseleers.github.io/GCMSprime/}
}
```

**Preliminary manuscript draft (tentative title):**

> Wenseleers T, Vanderaa C (2026). *GCMSprime: High-Throughput Simultaneous Deconvolution, Automated Rank Recovery, and Retention-Index-Constrained Library Identification for Untargeted GC-MS*. Preliminary manuscript draft, KU Leuven. Available at <https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSprime-paper/GCMSprime.pdf>.

```bibtex
@Misc{gcmsprime_paper,
  title        = {GCMSprime: High-Throughput Simultaneous Deconvolution, Automated Rank Recovery, and Retention-Index-Constrained Library Identification for Untargeted GC-MS},
  author       = {Tom Wenseleers and Christophe Vanderaa},
  year         = {2026},
  howpublished = {Preliminary manuscript draft, KU Leuven},
  url          = {https://github.com/tomwenseleers/GCMSprime/blob/master/GCMSprime-paper/GCMSprime.pdf}
}
```

## Acknowledgements

Antigravity (Google Gemini 4 Neon) and OpenAI Codex (GPT-6.3 Astra) were used
to optimize and refactor code and help draft the documentation. The key ideas
and methodological decisions are the authors' own, and the authors take full
responsibility for the work presented here.