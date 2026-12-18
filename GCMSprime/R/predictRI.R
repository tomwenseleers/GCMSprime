#' Predict retention indices from SMILES or InChI
#'
#' Estimate DB5, DB1 and DBWAX phase-class indices on the local CPU using
#' networks fitted to public PubChem observations. Run \code{\link{setupRI}}
#' once before prediction, or supply an existing interpreter and model file.
#'
#' @param smiles,inchi Character vectors of SMILES strings or InChIs. Supply
#'   at least one vector. Use \code{NA} or empty strings for missing entries.
#'   If a row has both identifiers they must yield the same full InChIKey.
#' @param DB5 Optional numeric vector of DB5 indices, one per
#'   input. Use \code{NA} where a value is unavailable. Supplied indices
#'   are returned in \code{input_DB5} and are never copied into \code{DB5_pred}.
#' @param DB5_origin Origin of supplied DB5 values. Use \code{"experimental"}
#'   (default), \code{"predicted"} or \code{"unknown"}. Supply one label for
#'   all inputs or one per row. Only experimental inputs receive a calibrated
#'   interval for the phase transfer.
#' @param phase One or more column classes, \code{DB5}, \code{DB1} or
#'   \code{DBWAX}. Hyphens and differences in case are accepted.
#' @param method For DB1 and DBWAX, \code{"auto"} uses a transfer model when
#'   a DB5 value is supplied and a direct prediction otherwise.
#'   \code{"direct"} always uses the structure alone. \code{"transfer"}
#'   replaces missing DB5 inputs with predicted DB5 values before conversion.
#'   DB5 predictions are always computed directly from the structure.
#' @param id Optional vector of labels in input order. Repeated labels are allowed.
#' @param python,model_file Optional paths to a configured Python interpreter
#'   and the verified model file. Defaults use the \code{\link{setupRI}} cache.
#' @param cache_dir User cache containing the model and Python environment.
#' @return A data frame with class \code{GCMSriPrediction}. Each input has
#'   one row, including invalid structures. For each requested phase the
#'   suffixes \code{_pred}, \code{_origin}, \code{_method} and \code{_half95}
#'   give the estimate, predicted origin, calculation method and approximate
#'   95 percent interval half-width in RI units. The half-width is missing
#'   for conversions from a DB5 value of predicted or unknown origin.
#'   See \code{\link{annotateLibraryRI}}
#'   and \code{\link{asPredictedRI}} for using the estimates in a library.
#' @details Prediction makes no network requests. Identifiers are passed
#'   through temporary local files, removed when the call finishes.
#'   The models describe broad stationary-phase classes. An individual
#'   instrument, column or temperature program may yield different indices.
#'
#'   The model combines seven descriptor and fingerprint networks with two
#'   graph networks. The phase transfers use polarity descriptors, structure
#'   fingerprints and differences between network estimates. Direct intervals
#'   use held-out absolute residuals scaled by ensemble dispersion. Intervals
#'   for transfers from measured DB5 use a phase-specific residual quantile.
#'   These are marginal uncertainty estimates. Coverage can change for new
#'   chemical classes.
#'
#'   The predictor accepts single, connected carbon-containing molecules
#'   with 2 to 100 heavy atoms from B, C, N, O, F, Si, P, S, Cl, As, Se, Br
#'   and I. Check \code{status} for failures or formal charges. Isotope
#'   labels, radicals and disconnected fragments are excluded.
#' @references
#' PubChem Kovats Retention Index annotations.
#' \url{https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats\%20Retention\%20Index/JSON?page=1}
#' @examples
#' \dontrun{
#' setupRI()
#' pred <- predictRI(smiles = c("CCCCCCCC", NA),
#'                   inchi = c(NA, "InChI=1S/C3H6O/c1-3(2)4/h1-2H3"),
#'                   DB5 = c(800, NA))
#' pred[, c("DB5_pred", "DB1_pred", "DB1_method", "DBWAX_pred")]
#' }
#' @export
predictRI <- function(smiles = NULL, inchi = NULL, DB5 = NULL,
                      phase = c("DB5", "DB1", "DBWAX"),
                      method = c("auto", "direct", "transfer"), id = NULL,
                      DB5_origin = "experimental",
                      python = getOption("GCMSprime.python"),
                      model_file = getOption("GCMSprime.ri_model"),
                      cache_dir = tools::R_user_dir("GCMSprime", "cache")) {
  method <- match.arg(method)
  if (!is.character(phase) || !length(phase) || anyNA(phase))
    stop("Supply at least one phase from DB5, DB1 and DBWAX.")
  phase <- unique(toupper(gsub("-", "", phase, fixed = TRUE)))
  if (!all(phase %in% c("DB1", "DB5", "DBWAX")))
    stop("Choose phase from DB5, DB1 and DBWAX.")
  n <- max(length(smiles), length(inchi))
  if (!n) stop("Supply SMILES or InChI strings.")
  strings <- function(z) {
    if (is.null(z)) return(rep("", n))
    if (is.logical(z) && all(is.na(z))) z <- as.character(z)
    if (!is.character(z) || !is.null(dim(z)) || length(z) != n)
      stop("Supply equally long character vectors of structures.")
    z[is.na(z)] <- ""
    enc2utf8(trimws(z))
  }
  smiles <- strings(smiles)
  inchi <- strings(inchi)
  if (is.null(DB5)) DB5 <- rep(NA_real_, n)
  if (is.logical(DB5) && all(is.na(DB5))) DB5 <- as.numeric(DB5)
  if (!is.numeric(DB5) || !is.null(dim(DB5)) || length(DB5) != n || any(is.nan(DB5)) ||
      any(!is.na(DB5) & (!is.finite(DB5) | DB5 <= 0)))
    stop("Provide one positive, finite DB5 value or NA per structure.")
  if (!is.character(DB5_origin) || !is.null(dim(DB5_origin)) ||
      !length(DB5_origin) %in% c(1L, n))
    stop("Provide one DB5_origin label or one per structure.")
  DB5_origin <- rep_len(tolower(DB5_origin), n)
  DB5_origin[is.na(DB5)] <- NA_character_
  if (!all(DB5_origin[!is.na(DB5)] %in% c("experimental", "predicted", "unknown")))
    stop("DB5_origin must be experimental, predicted or unknown for each supplied value.")
  if (is.null(id)) id <- seq_len(n)
  if (!is.atomic(id) || !is.null(dim(id)) || length(id) != n)
    stop("Supply an id for each input.")
  paths <- ri_model_paths(cache_dir)
  if (is.null(python)) python <- paths$python
  if (is.null(model_file)) model_file <- paths$model_file
  model_file <- ri_single_path(model_file, "model_file")
  if (!file.exists(model_file) || dir.exists(model_file))
    stop("No local RI model found. Run setupRI() or specify model_file.")
  if (identical(python, paths$python) && !file.exists(python))
    stop("No cached Python environment found. Run setupRI() or specify python.")

  src <- tempfile("ri-input-", fileext = ".csv")
  dst <- tempfile("ri-output-", fileext = ".csv")
  on.exit(unlink(c(src, dst)))
  inputs <- data.frame(row = seq_len(n), smiles = smiles, inchi = inchi, DB5 = DB5,
                       DB5_origin = DB5_origin,
                       stringsAsFactors = FALSE, row.names = NULL)
  utils::write.csv(inputs, src, row.names = FALSE, na = "", fileEncoding = "UTF-8")
  ri_call_python(python, c("--model", model_file, "--input", src, "--output", dst,
                           "--method", method, "--phase", phase))
  fields <- c(row = "integer", status = "character", inchikey = "character",
              formula = "character", heavy = "integer", charges = "integer")
  for (p in phase) fields[paste0(p, c("_pred", "_method", "_half95"))] <-
    c("numeric", "character", "numeric")
  res <- utils::read.csv(dst, colClasses = fields, na.strings = "",
                         stringsAsFactors = FALSE, fileEncoding = "UTF-8")
  if (!identical(names(res), names(fields)) || !identical(res$row, seq_len(n)))
    stop("Unexpected RI predictor output. Check the installed files.")
  out <- data.frame(row = res$row, id = as.character(id), status = res$status,
                    inchikey = res$inchikey, formula = res$formula,
                    heavy = res$heavy, charges = res$charges, input_DB5 = DB5,
                    input_DB5_origin = DB5_origin,
                    stringsAsFactors = FALSE, row.names = NULL)
  for (p in phase) {
    keep <- paste0(p, c("_pred", "_method", "_half95"))
    out[keep] <- res[keep]
    out[[paste0(p, "_origin")]] <- ifelse(is.finite(res[[keep[1L]]]), "predicted", NA_character_)
  }
  out$RI_model <- ifelse(is.na(out$inchikey), NA_character_, ri_model_label)
  structure(out, class = c("GCMSriPrediction", "data.frame"))
}
