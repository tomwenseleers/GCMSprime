#' Search predicted EI spectra with measured retention indices
#'
#' Rank distinct molecular connectivities in a reusable [setupICICLE()] index.
#' For a coupled sample batch the search runs once per shared spectrum.
#' @md
#' @param x A named intensity vector, a matrix with spectra in rows and nominal
#'   m/z in the column names, a \code{GCMSdeco} fit or a coupled \code{GCMSbatch}.
#'   Unnamed spectra must contain exactly the 518 bins 33 through 550.
#' @param ri Measured DB-5-family retention indices in query order. One per
#'   distinct component for a joint fit. Omit for a fit annotated by [annotateRI()].
#'   An \code{NA} leaves that component unsearched.
#' @param index The object returned by [setupICICLE()] or [openICICLE()].
#'   By default, reopen every installed part in the default index directory.
#' @param calibration Alternatively, an [RIcalibration][calibrateRI()] object,
#'   or a list of these in sample order for a coupled batch.
#' @param preset Search strategy. \code{"fast"} is the default.
#'   \code{"extended"} considers more alternatives when a longer list matters.
#' @param n_matches Maximum distinct connectivities to report per query, 1 to 20.
#' @param ncores Number of native search threads. Defaults to physical cores
#'   where available. Builds without OpenMP run serially.
#' @param extrapolate Allow RI extrapolation outside the alkane anchors.
#' @param confidence Optional model fitted with [calibrateICICLE()] on independent
#'   standards from the same population using this index and preset.
#' @param audit If TRUE, retain the shortlisted records and the comparison
#'   matrix for diagnostics or training a local ranking adjustment.
#' @return A \code{GCMSmatches} object. \code{matches} includes the query and
#'   compound numbers, rank, \code{inchikey14}, SMILES, score, spectral
#'   similarities, measured and predicted RIs and \code{delta_RI} (predicted
#'   minus measured). \code{part} is zero-based, \code{source_record} is the
#'   one-based HDF5 row, and \code{library_id} is \code{part * 1e7 + source_record}.
#'   \code{queries} retains all inputs and their search status. \code{timings}
#'   separates screening, reading and ranking. \code{counts} reports the number
#'   of pairs at successive stages. With \code{audit=TRUE}, \code{candidates}
#'   contains the distinct retrieved library records for each query and
#'   \code{evidence} holds their model covariates in the same order.
#' @details
#' The index covers nominal m/z 33 to 550. Test A asks whether any of the
#' three strongest positive query ions occurs among the five strongest
#' reference ions. Lower m/z breaks intensity ties. Test B compares the
#' highest observed positive m/z values to within four nominal units (two
#' for \code{"simple"}). Neither test needs the molecular ion.
#'
#' The table gives nested absolute RI limits. Moving outwards, keep every
#' reference inside the inner band, require A or B in the middle band and
#' require A and B in the outer band. A dash means the band is absent.
#' \tabular{lrrrrr}{
#' Preset \tab All \tab Either \tab Both \tab RI shortlist \tab Missing RI\cr
#' fast \tab -- \tab 60 \tab 300 \tab 96 \tab 8\cr
#' balanced \tab 15 \tab 100 \tab 600 \tab 96 \tab 8\cr
#' sensitive \tab 15 \tab 150 \tab 600 \tab 192 \tab 12\cr
#' extended \tab 15 \tab 150 \tab 600 \tab 512 \tab 12\cr
#' simple \tab -- \tab 150 \tab -- \tab 96 \tab 0
#' }
#' Each query gets a separate list of candidates without predicted RI,
#' requiring A or B. For fast and extended searches, candidates beyond
#' position 20 in the primary list must also lie within four preliminary
#' score units of the leader. The extended preset adds up to 24 Stein-Scott,
#' 30 Hellinger and 12 cosine candidates before removing duplicate records.
#'
#' A conditional logistic model first ranks compact approximations containing
#' up to 32 ions. A second conditional logistic model uses the original
#' intensities. Both models were trained on simulated queries generated from
#' ICICLE in-silico predicted EI spectra. The reported score is the sum of
#' \code{spectral_score} and \code{ri_score}. The RI term favours agreement
#' with precise predictions and is zero for a missing prediction in the
#' default model. With a local ranking adjustment the RI contribution can
#' also include a learned coefficient for missing predictions.
#' Higher scores rank first. The score has no probability scale.
#' Use independent standards for calibration. A connectivity match does not
#' resolve stereochemistry. A candidate may be missed during screening or
#' shortlisting, and the correct structure may be absent from the library.
#' @seealso [setupICICLE()], [calibrateICICLE()], [librarySearch()], [importlib()]
#' @examples
#' # An illustrative spectrum in the small, offline example library
#' q <- c("49"=34,"62"=100,"63"=24,"64"=32,"98"=38,"100"=24)
#' hits <- searchICICLE(q,ri=637,index=exampleICICLE(),ncores=1)
#' hits$matches[,c("rank","inchikey14","smiles","cosine","delta_RI")]
#' \dontrun{
#' db <- openICICLE()  # after setupICICLE()
#' s <- c("43"=100, "57"=83, "71"=50, "85"=27, "142"=9)
#' hits <- searchICICLE(s, ri=1000, index=db)
#' hits$matches[,c("rank","inchikey14","cosine","delta_RI")]
#' # Reuse a joint fit after fitting an alkane ladder
#' hits <- searchICICLE(batch, calibration=cal, index=db)
#' }
#' @export
searchICICLE <- function(x,ri=NULL,index=openICICLE(),calibration=NULL,
                         preset=c("fast","balanced","sensitive","extended","simple"),
                         n_matches=5L,ncores=NULL,extrapolate=FALSE,
                         confidence=NULL,audit=FALSE) {
  t0 <- proc.time()[["elapsed"]]
  opt <- icicle_settings(match.arg(preset))
  if (!is.numeric(n_matches) || length(n_matches)!=1L || !n_matches %in% 1:20)
    stop("n_matches must be an integer from 1 to 20.")
  if (!is.logical(audit) || length(audit)!=1L || is.na(audit))
    stop("audit must be TRUE or FALSE.")
  if (!inherits(index,"ICICLEindex")) stop("Supply an index from setupICICLE() or openICICLE().")
  db <- openICICLE(index$index_dir,index$parts)
  ncores <- GCMS_threads(ncores)
  model <- icicle_weights()
  input <- icicle_queries(x,ri,calibration,extrapolate)
  settings <- c(list(phase="DB5",ri_tolerance=opt$outer,method="ICICLE",parts=db$parts,
                     records=db$rows,model=model$version,ncores=ncores,n_matches=n_matches,
                     distinct=TRUE,reference_count="ICICLE predictions",mass=33:550),opt)
  if (!is.null(confidence)) {
    icicle_check_confidence(confidence,settings)
    model$adjustment <- confidence$adjustment
  }
  settings$adapted <- !is.null(model$adjustment)
  settings$calibrated <- !is.null(confidence)
  k <- if (is.null(confidence)) n_matches else max(2L,n_matches)
  ans <- icicle_run(input,db,opt,ncores,k,audit,model)
  ans$settings <- settings
  ans$calibration <- input$calibration
  if (!is.null(confidence)) {
    ans$matches <- icicle_apply_confidence(ans,confidence)
    ans$matches <- ans$matches[ans$matches$rank<=n_matches,,drop=FALSE]
    rownames(ans$matches) <- NULL
  }
  ans$seconds <- proc.time()[["elapsed"]]-t0
  ans$timings <- c(ans$timings,total=ans$seconds)
  class(ans) <- "GCMSmatches"
  ans
}
