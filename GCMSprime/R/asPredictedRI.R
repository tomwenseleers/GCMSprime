ri_prediction_values <- function(x) {
  if (!inherits(x, "GCMSriPrediction") || !is.data.frame(x) ||
      !all(c("inchikey", "RI_model") %in% names(x)))
    stop("Supply the result of predictRI().")
  phases <- c("DB1", "DB5", "DBWAX")
  labels <- c(direct = "direct",
              measured_DB5 = "transfer from experimental DB5",
              predicted_DB5 = "transfer from predicted DB5",
              unknown_DB5 = "transfer from DB5 of unknown origin")
  values <- lapply(phases, function(p) {
    fields <- paste0(p, c("_pred", "_method", "_origin"))
    if (!fields[1L] %in% names(x)) return(NULL)
    if (!all(fields %in% names(x))) stop("Missing prediction provenance for ", p, ".")
    val <- x[[fields[1L]]]
    valid <- which(is.finite(val) & val > 0)
    if (!length(valid)) return(NULL)
    key <- ri_key(x$inchikey[valid])
    method <- x[[fields[2L]]][valid]
    if (anyNA(key) || !all(method %in% names(labels)) ||
        !all(x[[fields[3L]]][valid] %in% "predicted") ||
        !all(x$RI_model[valid] %in% ri_model_label))
      stop("Invalid prediction key or provenance for ", p, ".")
    # Identical requests are not independent observations. Avoid averaging
    # predictions from different experimental inputs for the same full key.
    first <- match(key, key)
    if (any(method != method[first] | abs(val[valid] - val[valid[first]]) > 0.01))
      stop("Resolve conflicting predictions for a repeated InChIKey on ", p, ".")
    rows <- data.frame(
      source = paste(ri_model_label, unname(labels[method])),
      source_record = key, source_id = key, observation = p, provider = ri_model_label,
      inchikey = key, reported_key = key, key_status = "derived", value = val[valid],
      column_class = p, phase_class = p, convention = "model estimate",
      column = paste(p, "class"), origin = "predicted", stringsAsFactors = FALSE)
    rows[!duplicated(key), , drop = FALSE]
  })
  ans <- do.call(rbind, values)
  if (is.null(ans) || !nrow(ans)) stop("No positive RI predictions to annotate.")
  ans
}

ri_write_predictions <- function(con, values) {
  DBI::dbWithTransaction(con, {
    ri_create(con)
    DBI::dbAppendTable(con, "ri_values", values)
    src <- DBI::dbGetQuery(con, "SELECT source, phase_class, count(*) AS n
      FROM ri_values GROUP BY source, phase_class")
    src$kind <- "prediction"
    # The source fingerprint records the actual estimates in this database.
    tmp <- tempfile("ri-predictions-")
    on.exit(unlink(tmp), add = TRUE)
    saveRDS(values, tmp, compress = FALSE, version = 2L)
    src$fingerprint <- unname(tools::md5sum(tmp))
    DBI::dbAppendTable(con, "ri_sources", src)
  })
  invisible(NULL)
}

#' Save predicted indices in a separate SQLite retention-index database
#'
#' Store the estimates returned by \code{\link{predictRI}} for later use
#' with \code{\link{openRI}} and \code{\link{annotateLibraryRI}}.
#'
#' @param predictions A data frame returned by \code{\link{predictRI}}.
#' @param db_file New local SQLite file. The default is temporary.
#' @return A \code{GCMSri} database handle. Only predicted values are written.
#'   A supplied DB5 input is excluded. Source labels retain the model
#'   version, distinguish direct prediction from transfer and record
#'   the origin of the starting index for transfers.
#' @details Repeated estimates for the same full InChIKey and phase are
#'   collapsed if the method agrees and the values differ by at most
#'   0.01 RI units. Resolve larger differences before exporting.
#'   For a one-off annotation pass the predictions directly to
#'   \code{\link{annotateLibraryRI}}. SQLite storage requires DBI, RSQLite
#'   and jsonlite.
#' @examples
#' \dontrun{
#' pred <- predictRI(smiles = c("CCCCCCCC", "CCCCCCCCC"))
#' model_ri <- asPredictedRI(pred, "predictions.sqlite")
#' retentionIndices(model_ri)
#' }
#' @export
asPredictedRI <- function(predictions, db_file = tempfile(fileext = ".sqlite")) {
  values <- ri_prediction_values(predictions)
  db_file <- ri_single_path(db_file, "db_file")
  if (file.exists(db_file)) stop("Supply a new db_file path.")
  if (!dir.exists(dirname(db_file))) dir.create(dirname(db_file), recursive = TRUE)
  tmp <- tempfile("ri-", tmpdir = dirname(db_file), fileext = ".sqlite")
  on.exit(unlink(tmp))
  con <- ri_connection(tmp, write = TRUE)
  tryCatch(ri_write_predictions(con, values), finally = DBI::dbDisconnect(con))
  if (file.exists(db_file) || !file.rename(tmp, db_file))
    stop("Cannot publish the new RI database.")
  openRI(db_file)
}
