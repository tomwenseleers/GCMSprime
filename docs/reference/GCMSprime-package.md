# Scalable and Automated GC–MS Deconvolution, Quantification, and Spectral Library Search in R

Chromatogram deconvolution, compound spectra, integrated areas and
reproducible reports, built on sparse log-concave matrix factorization.
External alkane or pure compound standards convert peak areas to amounts
in whole extracts with inverse calibration intervals. Spectral library
tools preserve chemical metadata and retention-index provenance. Indexed
ICICLE searches combine predicted electron ionization spectra with
retention indices and support calibration against independent standards.

## Details

[`gcmsDeco`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
resolves overlapping GC-MS signals from a single CDF file or a directory
of related samples. It returns fitted peak profiles, full spectra and
integrated areas, with MSP and optional Excel output. Directory fits
align samples and report a common compound list. For pooled count data,
`logconNMF` calls
[`autoSelect::gselect()`](https://tomwenseleers.github.io/autoSelect/reference/gselect.html)
to select peak positions across ion groups. The simultaneous fit then
estimates shared spectra and sample-specific profiles on the original
ions.

Use
[`standardPeaks`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md)
to review external standards,
[`calibrateAmounts`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md)
to fit response curves and
[`quantify`](https://tomwenseleers.github.io/GCMSprime/reference/quantify.md)
to estimate amounts in the original extracts.

Use
[`calibrateRI`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateRI.md)
to estimate retention indices from alkane standards and
[`identifyCompounds`](https://tomwenseleers.github.io/GCMSprime/reference/identifyCompounds.md)
to rank candidates from a reference library. A ranked match records
spectral and retention-index agreement for inspection. For a large in
silico library, use
[`setupICICLE`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
once and
[`searchICICLE`](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md)
to search each shared spectrum using its DB-5 retention index. With
independent standards,
[`calibrateICICLE`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateICICLE.md)
estimates first-hit accuracy.

[`importlib`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
combines spectral libraries, including an offline library of predicted
methylalkane spectra. Use
[`importRI`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
for public PubChem observations and
[`predictRI`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md)
for structure-based predictions.
[`annotateLibraryRI`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md)
retains the origin of each index.

## See also

Useful links:

- <https://tomwenseleers.github.io/GCMSprime/>

- <https://github.com/tomwenseleers/GCMSprime>

- Report bugs at <https://github.com/tomwenseleers/GCMSprime/issues>

## Author

**Maintainer**: Tom Wenseleers <tom.wenseleers@kuleuven.be>

Authors:

- Tom Wenseleers <tom.wenseleers@kuleuven.be>

- Christophe Vanderaa <christophe.vanderaa@kuleuven.be>
