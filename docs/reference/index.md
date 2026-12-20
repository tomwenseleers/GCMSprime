# Package index

## Deconvolution, quantification and reports

- [`gcmsDeco()`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`residuals(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`coef(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`fitted(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`nobs(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`logLik(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`AIC(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`BIC(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`GIC(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`EBIC(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`MBIC(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  [`print(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/gcmsDeco.md)
  : Deconvolve a GC/MS chromatogram and export its compound spectra
- [`fitted(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`coef(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`plot(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`logLik(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`GIC(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`AIC(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`BIC(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`EBIC(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`MBIC(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`nobs(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  [`print(`*`<GCMSbatch>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSbatch.md)
  : Multisample GC/MS deconvolution, alignment and shared spectral
  recovery
- [`plot(`*`<GCMSdeco>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/plot.GCMSdeco.md)
  : Plot GC/MS signals, compound profiles and recovered spectra
- [`writeGCMSCDF()`](https://tomwenseleers.github.io/GCMSprime/reference/writeGCMSCDF.md)
  : Write a chromatogram matrix as an ANDI-MS CDF file

## External standards and amounts in whole extracts

- [`standardPeaks()`](https://tomwenseleers.github.io/GCMSprime/reference/standardPeaks.md)
  : Review external standard peaks before calibration
- [`calibrateAmounts()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md)
  [`plot(`*`<GCMSamounts>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md)
  [`print(`*`<GCMSamounts>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateAmounts.md)
  : Calibrate GC-MS peak areas against injected amounts
- [`quantify()`](https://tomwenseleers.github.io/GCMSprime/reference/quantify.md)
  : Estimate compound amounts in the original extract

## Simulate sample series

- [`simulateGCMSSamples()`](https://tomwenseleers.github.io/GCMSprime/reference/simulateGCMSSamples.md)
  : Simulate related chromatograms with shared compound spectra

## Import and inspect spectral libraries

- [`importlib()`](https://tomwenseleers.github.io/GCMSprime/reference/importlib.md)
  : Import one or more GC-EI-MS reference libraries
- [`importRI()`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
  [`openRI()`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
  [`print(`*`<GCMSri>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/importRI.md)
  : Import and combine retention indices in SQLite
- [`annotateLibraryRI()`](https://tomwenseleers.github.io/GCMSprime/reference/annotateLibraryRI.md)
  : Add external retention indices to reference spectra
- [`readMSP()`](https://tomwenseleers.github.io/GCMSprime/reference/readMSP.md)
  [`openLibrary()`](https://tomwenseleers.github.io/GCMSprime/reference/readMSP.md)
  [`print(`*`<GCMSlibrary>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/readMSP.md)
  : Import a mass spectral library
- [`readMACE()`](https://tomwenseleers.github.io/GCMSprime/reference/readMACE.md)
  : Download and import the MACE EI reference library
- [`readGCMSID()`](https://tomwenseleers.github.io/GCMSprime/reference/readGCMSID.md)
  : Import a GCMS-ID predicted spectral library
- [`libraryMetadata()`](https://tomwenseleers.github.io/GCMSprime/reference/libraryMetadata.md)
  : Inspect spectral-library metadata
- [`spectra()`](https://tomwenseleers.github.io/GCMSprime/reference/spectra.md)
  : Extract spectral-library peaks or a sparse mass matrix
- [`retentionIndices()`](https://tomwenseleers.github.io/GCMSprime/reference/retentionIndices.md)
  : Extract retention indices and their provenance

## Predict retention indices from chemical structures

- [`setupRI()`](https://tomwenseleers.github.io/GCMSprime/reference/setupRI.md)
  : Set up local structure-based retention-index prediction
- [`predictRI()`](https://tomwenseleers.github.io/GCMSprime/reference/predictRI.md)
  : Predict retention indices from SMILES or InChI
- [`asPredictedRI()`](https://tomwenseleers.github.io/GCMSprime/reference/asPredictedRI.md)
  : Save predicted indices in a separate SQLite retention-index database

## Search ICICLE in-silico predicted EI spectra and calibrate first-hit probabilities

- [`setupICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
  [`openICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
  [`exampleICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
  [`print(`*`<ICICLEindex>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/setupICICLE.md)
  : Set up or reopen an indexed ICICLE spectral library
- [`searchICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/searchICICLE.md)
  : Search predicted EI spectra with measured retention indices
- [`calibrateICICLE()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateICICLE.md)
  : Calibrate the probability that the first ICICLE hit is correct

## Calibrate retention indices and identify compounds

- [`calibrateRI()`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateRI.md)
  [`predict(`*`<RIcalibration>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateRI.md)
  [`print(`*`<RIcalibration>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/calibrateRI.md)
  : Calibrate retention indices from an n-alkane standard
- [`annotateRI()`](https://tomwenseleers.github.io/GCMSprime/reference/annotateRI.md)
  : Add alkane-calibrated retention indices without a library search
- [`librarySearch()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
  [`as.data.frame(`*`<GCMSmatches>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
  [`print(`*`<GCMSmatches>`*`)`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearch.md)
  : Identify deconvoluted spectra using retention indices and spectral
  libraries
- [`librarySearchEvidence()`](https://tomwenseleers.github.io/GCMSprime/reference/librarySearchEvidence.md)
  : Compare phase-specific and unrestricted spectral library evidence
- [`libraryIonWeights()`](https://tomwenseleers.github.io/GCMSprime/reference/libraryIonWeights.md)
  : Estimate ion-rarity weights from a spectral library
- [`identifyCompounds()`](https://tomwenseleers.github.io/GCMSprime/reference/identifyCompounds.md)
  : Annotate recovered GC/MS compounds and export library matches

## Shared tools and package overview

- [`reexports`](https://tomwenseleers.github.io/GCMSprime/reference/reexports.md)
  [`GIC`](https://tomwenseleers.github.io/GCMSprime/reference/reexports.md)
  [`gicGap`](https://tomwenseleers.github.io/GCMSprime/reference/reexports.md)
  [`EBIC`](https://tomwenseleers.github.io/GCMSprime/reference/reexports.md)
  [`MBIC`](https://tomwenseleers.github.io/GCMSprime/reference/reexports.md)
  : Objects exported from other packages
- [`GCMSprime`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSprime-package.md)
  [`GCMSprime-package`](https://tomwenseleers.github.io/GCMSprime/reference/GCMSprime-package.md)
  : Scalable and Automated GC–MS Deconvolution, Quantification, and
  Spectral Library Search in R
