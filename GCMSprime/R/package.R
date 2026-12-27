#' Scalable and Automated GC–MS Deconvolution, Quantification, and Spectral Library Search in R
#'
#' @details
#' \code{\link{gcmsDeco}} resolves overlapping GC-MS signals from a single
#' CDF file or a directory of related samples. It returns fitted peak profiles,
#' full spectra and integrated areas, with MSP and optional Excel output.
#' Directory fits align samples and report a common compound list.
#' For pooled count data, \code{logconNMF} calls \code{autoSelect::gselect()}
#' to select peak positions across ion groups. The simultaneous fit then
#' estimates shared spectra and sample-specific profiles on the original ions.
#'
#' Use \code{\link{standardPeaks}} to review external standards,
#' \code{\link{calibrateAmounts}} to fit response curves and
#' \code{\link{quantify}} to estimate amounts in the original extracts.
#'
#' Use \code{\link{calibrateRI}} to estimate retention indices from alkane
#' standards and \code{\link{identifyCompounds}} to rank candidates from
#' a reference library. A ranked match records spectral and retention-index
#' agreement for inspection. For a large in silico library, use
#' \code{\link{setupICICLE}} once and \code{\link{searchICICLE}} to search
#' each shared spectrum using its DB-5 retention index. With independent
#' standards, \code{\link{calibrateICICLE}} estimates first-hit accuracy.
#'
#' \code{\link{importlib}} combines spectral libraries, including an offline
#' library of predicted methylalkane spectra. Use \code{\link{importRI}} for
#' public PubChem observations and \code{\link{predictRI}} for structure-based
#' predictions. \code{\link{annotateLibraryRI}} retains the origin of each index.
#'
#' @keywords internal
#' @import logconNMF
#' @importFrom Matrix sparseMatrix Diagonal colSums rowSums head tail
#' @import stats graphics grDevices methods
#' @importFrom utils data flush.console
"_PACKAGE"

#' @importFrom logconNMF GIC
#' @export
logconNMF::GIC
#' @importFrom logconNMF gicGap
#' @export
logconNMF::gicGap
#' @importFrom logconNMF EBIC
#' @export
logconNMF::EBIC
#' @importFrom logconNMF MBIC
#' @export
logconNMF::MBIC

#' @useDynLib GCMSprime, .registration=TRUE
#' @importFrom Rcpp evalCpp
NULL
