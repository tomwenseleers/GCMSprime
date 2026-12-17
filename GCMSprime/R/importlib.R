#' Import one or more GC-EI-MS reference libraries
#'
#' Combine local spectral files and the optional MACE EI download in input order.
#' Each spectrum receives a global ID while retaining its source and original record.
#'
#' @param files Character vector of paths. Use \code{"MACE"} to retrieve the
#'   checksum-verified conventional EI release. Names can label individual inputs.
#' @param format One format or one per input. \code{"auto"} detects MSP (including
#'   NIST, OpenChrom, MoNA and Golm exports), MACE, GCMS-ID CSV and ICICLE HDF5.
#'   Explicit choices are \code{msp}, \code{nist}, \code{openchrom}, \code{mona},
#'   \code{golm}, \code{mace}, \code{gcmsid} and \code{icicle}.
#' @param source Optional unique display labels, one per file.
#' @param origin One value or one per input. Use \code{auto}, \code{experimental},
#'   \code{predicted} or \code{unknown}. Auto uses recognized source conventions
#'   and explicit spectrum origin tags. Unlabelled generic MSP remains unknown.
#' @param backend Storage type, \code{auto}, \code{memory} or \code{sqlite}.
#'   Auto selects SQLite for inputs totalling over 100 MB or when db_file is given.
#' @param db_file Path for a new SQLite library. Defaults to the first local
#'   input path with .sqlite appended. Reopen with \code{\link{openLibrary}}.
#' @param batch_size Number of spectra processed at a time.
#' @param max_spectra Positive limit per input, or one limit per file.
#' @param icicle_rows Optional positive, increasing, one-based row numbers
#'   within each ICICLE part. Subsetting precedes max_spectra.
#' @param cache_dir MACE download directory, see \code{\link{readMACE}}.
#' @param encoding Character encoding for MSP text.
#' @param strict Check declared MSP peak counts.
#' @return A \code{GCMSlibrary} for \code{\link{librarySearch}} or \code{\link{gcmsDeco}}.
#' @details Use \code{\link{libraryMetadata}} to inspect source, source_file,
#'   source_record (one-based within each file), source_id, format and origin.
#'   Repeated compounds are retained. The origin of a spectrum is separate from
#'   the origin of its retention index. GCMS-ID and ICICLE are predictions.
#'   For ICICLE, install the hdf5r package and supply local HDF5 parts.
#'   The 750 bins correspond to nominal masses 1 to 750. The 14-character
#'   connectivity key is stored in inchikey14, never as a full InChIKey.
#'   No RI is supplied. Use ri_tolerance = Inf for an unrestricted search.
#'   Individual MACE licence labels vary, including CC BY-NC-SA.
#' @references
#' \url{https://www.nist.gov/srd/nist-standard-reference-database-1a}
#'
#' \url{https://www.openchrom.net/}, \url{https://mona.fiehnlab.ucdavis.edu/downloads},
#' \url{http://gmd.mpimp-golm.mpg.de/download/}
#'
#' Schulz and Moellerke (2026), MACE Release 9. \doi{10.24355/dbbs.084-202608061011-0}.
#'
#' GCMS-ID (2024). \doi{10.1093/nar/gkae425}. \url{https://gcms-id.ca/downloads}
#'
#' Lederbauer, Wang and Coley (2026), ICICLE. \doi{10.1021/acs.analchem.6c06136}.
#' Predicted PubChem spectra: \doi{10.5281/zenodo.22854374}.
#' @examples
#' f <- tempfile(fileext = ".msp")
#' writeLines(c("Name: example", "Num Peaks: 2", "43 100; 57 20;"), f)
#' lib <- importlib(c(Standards = f), origin = "experimental")
#' libraryMetadata(lib)
#' \dontrun{
#' mix <- importlib(c("MACE", "Golm.msp", "NP-Atlas.csv"),
#'                  db_file = "combined.sqlite")
#' subset <- importlib("icicle_random_split_predictions_part00.hdf5",
#'                     icicle_rows = 1:1000, backend = "memory")
#' }
#' @export
importlib <- function(files, format="auto", source=names(files), origin="auto",
                      backend=c("auto","memory","sqlite"), db_file=NULL,
                      batch_size=1000L, max_spectra=Inf, icicle_rows=NULL,
                      cache_dir=tools::R_user_dir("GCMSprime","cache"),
                      encoding="UTF-8", strict=TRUE) {
  backend <- match.arg(backend)
  if (!is.character(files) || !length(files) || anyNA(files) || any(!nzchar(files)))
    stop("Supply at least one library file.")
  count <- length(files)
  expand <- function(value) {
    if (!length(value) %in% c(1L,count) || anyNA(value))
      stop("Supply one value or one per input file.")
    rep_len(value, count)
  }
  format <- tolower(gsub("-", "", expand(format), fixed=TRUE))
  origin <- tolower(expand(origin))
  if (!all(format %in% c("auto","msp","mace","gcmsid","icicle","nist","openchrom","golm","mona")))
    stop("Unsupported library format.")
  if (!all(origin %in% c("auto","experimental","predicted","unknown")))
    stop("Invalid spectrum origin.")
  if (!is.numeric(batch_size) || length(batch_size)!=1L || !is.finite(batch_size) ||
      batch_size<1 || batch_size>.Machine$integer.max || batch_size!=floor(batch_size))
    stop("Use a positive integer batch_size.")
  limit <- expand(max_spectra)
  if (!is.numeric(limit) || any(limit<1 | limit!=floor(limit))) stop("Use a positive max_spectra.")
  if (!is.null(source) && (!is.character(source) || length(source)!=count || anyNA(source)))
    stop("Supply one source label per file.")
  if (!is.null(icicle_rows) && (!is.numeric(icicle_rows) || !length(icicle_rows) ||
      any(!is.finite(icicle_rows) | icicle_rows<1 | icicle_rows!=floor(icicle_rows)) ||
      is.unsorted(icicle_rows, strictly=TRUE))) stop("Use increasing positive integer icicle_rows.")
  remote <- toupper(files)=="MACE"
  if (any(remote)) {
    if (any(!format[remote] %in% c("auto","mace"))) stop("MACE requires format='mace'.")
    files[remote] <- mace_file(cache_dir)
    format[remote] <- "mace"
  }
  if (any(!file.exists(files) | dir.exists(files))) stop("Library file does not exist: ",
    paste(files[!file.exists(files) | dir.exists(files)],collapse=", "))
  inputs <- lapply(seq_along(files), function(i) {
    file <- files[[i]]
    type <- if (format[i]=="auto") detect_library(file) else format[i]
    if (type=="mace" && (grepl("orbitrap",basename(file),ignore.case=TRUE) ||
        any(grepl("Mode=[^ ]*orbitrap",readLines(file,n=20L,warn=FALSE,encoding="latin1"),ignore.case=TRUE))))
      stop("Use the conventional MACE EI file.")
    fixed <- switch(type, gcmsid="predicted", icicle="predicted", mace="experimental", NULL)
    if (!is.null(fixed) && !origin[i] %in% c("auto",fixed))
      stop("Conflicting origin for ", type, " spectra.")
    label <- if (length(source) && nzchar(source[i])) source[i] else
      switch(type, mace="MACE Release 9 EI", gcmsid=paste0("GCMS-ID: ",basename(file)),
             icicle=paste0("ICICLE: ",basename(file)), basename(file))
    list(file=file, source=label, type=type, limit=limit[i], rows=icicle_rows,
         origin=if (is.null(fixed)) origin[i] else fixed)
  })
  if (anyDuplicated(vapply(inputs, `[[`, "", "source")))
    stop("Provide unique source labels for files with duplicate names.")
  if (!is.null(icicle_rows) && !any(vapply(inputs,function(x) x$type=="icicle",TRUE)))
    stop("icicle_rows requires ICICLE input.")
  if (backend=="auto")
    backend <- if (!is.null(db_file) || sum(file.size(files))>1e8) "sqlite" else "memory"
  if (backend=="sqlite" && is.null(db_file))
    db_file <- paste0(files[if (all(remote)) 1L else which(!remote)[1L]],".sqlite")
  library_store(inputs,backend,db_file,batch_size,encoding,strict)
}

gcmsid_header <- function(line) {
  names(utils::read.csv(text=sub("^\ufeff","",line),check.names=FALSE))
}

detect_library <- function(file) {
  con <- file(file,"rb")
  on.exit(close(con))
  bytes <- readBin(con,"raw",n=16384L)
  if (identical(bytes[seq_len(8L)], as.raw(c(137,72,68,70,13,10,26,10))))
    return("icicle")
  if (any(bytes==as.raw(0))) stop("Expected an MSP text export, GCMS-ID CSV or ICICLE HDF5.")
  lines <- strsplit(iconv(rawToChar(bytes),from="UTF-8",to="UTF-8",sub=""),"\n",fixed=TRUE)[[1]]
  lines <- trimws(sub("^\ufeff","",lines))
  lines <- lines[nzchar(lines)]
  if (!length(lines)) stop("No spectra imported.")
  if (!grepl("^name\\s*:",lines[1],ignore.case=TRUE) && grepl(",",lines[1],fixed=TRUE) && all(gcmsid_columns %in% gcmsid_header(lines[1])))
    return("gcmsid")
  if (!any(grepl("^(name|num[ _]?peaks)\\s*:",lines,ignore.case=TRUE)))
    stop("Unrecognized spectral file. Supply a supported MSP, GCMS-ID CSV or ICICLE HDF5.")
  name <- tolower(basename(file))
  if (grepl("mace.*\\.mspec$",name) ||
      any(grepl("Spectrum_id[=:].*Contributor[=:].*Compound_class[=:]",lines))) return("mace")
  if (any(grepl("NIST MS#|^NIST#:",lines,ignore.case=TRUE))) return("nist")
  if (any(grepl("MoNA Rating=",lines,fixed=TRUE))) return("mona")
  if (any(grepl("Golm Metabolome Database|^GMD_ID:",lines,ignore.case=TRUE))) return("golm")
  for (type in c("golm","nist","openchrom","mona"))
    if (grepl(paste0("(^|[^a-z])",type,"([^a-z]|$)"),name)) return(type)
  "msp"
}
