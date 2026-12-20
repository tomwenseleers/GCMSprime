#' Import one or more GC-EI-MS reference libraries
#'
#' Combine local spectral files, the bundled methylalkane library and
#' optional downloads in input order.
#' Each spectrum receives a global ID while retaining its source and original record.
#'
#' @param files Paths, \code{"methylalkanes"} for the bundled MSP, or the
#'   download names \code{MACE}, \code{MoNA}, \code{Golm},
#'   \code{GCMS-ID} and \code{ICICLE}. Vector names label individual inputs.
#' @param icicle_parts Choose distinct ICICLE part numbers from 0 to 9,
#'   e.g. \code{c(0,3)}. Each part is about 9 to 11 GB. Select parts here or
#'   set \code{options(GCMSprime.icicle_parts = 0)} once for the session
#'   before calling \code{importlib("ICICLE")}.
#' @param icicle_ri Download and attach precomputed DB1, DB5 and DBWAX indices
#'   for each selected ICICLE part (default TRUE). This adds about 265 to
#'   285 MB per part. Set FALSE to read spectra alone.
#' @param gcmsid_sets Collections to download. Default \code{"all"} selects
#'   NIST20, HMDB, NP-MRD_Plants, NP-Atlas and NSLE. Use a subset for previews.
#' @param golm_column Golm alkane-index library, VAR5 (default), MDN35 or both.
#' @param download_only If TRUE, return resolved file paths without importing.
#'   Row limits affect import only. Downloads always contain whole files.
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
#'   input path with .sqlite appended for local files. With bundled files or downloads the
#'   default is a temporary SQLite file. Reopen persistent indices with \code{\link{openLibrary}}.
#' @param batch_size Number of spectra processed at a time.
#' @param max_spectra Positive limit per input, or one limit per file.
#' @param icicle_rows Optional positive, increasing, one-based row numbers
#'   within each ICICLE part. Subsetting precedes max_spectra.
#' @param cache_dir Directory for reusable downloads. Use a new directory to
#'   refresh a snapshot. MoNA catalogue lookup requires jsonlite.
#' @param encoding Character encoding for MSP text.
#' @param strict Check declared MSP peak counts.
#' @return A \code{GCMSlibrary} for \code{\link{librarySearch}} or \code{\link{gcmsDeco}}.
#'   With \code{download_only = TRUE}, the result is a vector of spectral file
#'   paths. When ICICLE indices are included, its \code{icicle_ri} attribute
#'   gives the corresponding RI paths, with \code{NA} for other inputs.
#' @details Use \code{\link{libraryMetadata}} to inspect source, source_file,
#'   source_record (one-based within each file), source_id, format and origin.
#'   Repeated compounds are retained. The origin of a spectrum is separate from
#'   the origin of its retention index. GCMS-ID and ICICLE are predictions.
#'
#'   \code{importlib("methylalkanes")} reads 541 predicted EI spectra offline.
#'   Use \code{download_only = TRUE} to obtain the installed MSP path.
#'   The 304 monomethylalkanes (8 to 38 total carbons) and 237 dimethylalkanes
#'   (8 to 25 total carbons) have DB1 and DB5 class indices. These are medians
#'   of checked experimental PubChem observations or in silico predictions
#'   from a separate model fitted to PubChem indices for methylalkanes.
#'   DBWAX indices are included only for 47 compounds with accepted observations.
#'   Use \code{\link{retentionIndices}} to inspect each value's origin and source.
#'   The library is intended for ranking candidates. Isomers can be hard to
#'   distinguish and the names leave stereochemistry unspecified.
#'   See \code{\link{predictRI}} for prediction on other structures.
#'
#'   In MSP files, use \code{RI Origin} and \code{RI Source} to describe
#'   the index independently of the spectrum. For example, a predicted
#'   spectrum may have an experimental index. Fields such as
#'   \code{RI DB5 Origin} and \code{RI DB5 Source} take precedence for that
#'   phase. Without an explicit RI origin, a predicted spectrum retains
#'   the default predicted index status. Other unlabelled indices remain
#'   of unknown origin.
#'   For ICICLE import, install a current version of hdf5r. Select remote
#'   parts or supply local HDF5. If the LZF filter is unavailable GCMSprime
#'   decodes the connectivity keys directly from the stored HDF5 chunks.
#'   MACE and ICICLE files are checked against repository MD5 values. Other
#'   files are checked against local checksums recorded on first use.
#'   Published ICICLE files declare 750 bins starting at m/z 0. GCMSprime
#'   imports positive masses 1 to 749. Custom files without the
#'   \code{spectrum_binning} attribute retain masses 1 to 750. The 14-character
#'   connectivity key is stored in inchikey14, never as a full InChIKey.
#'   GCMSprime pairs each original part with its
#'   \href{https://github.com/tomwenseleers/GCMSprime/releases/tag/icicle-ri-v1}{precomputed indices}
#'   by source row, checking the connectivity key. Local copies of complete
#'   published parts are recognised by checksum. Keep both files together
#'   for offline use. For custom subsets use \code{icicle_ri = FALSE}.
#'   The GCMSprime PubChem v1 model predicted each index from SMILES.
#'   No local predictor installation is required. Inspect \code{ri_status}
#'   in \code{\link{libraryMetadata}} and \code{half95} in
#'   \code{\link{retentionIndices}}. A spectrum without an estimate for a
#'   phase remains available for searches with \code{ri_tolerance = Inf}.
#'   Individual MACE licence labels vary, including CC BY-NC-SA.
#' @references
#' PubChem Kovats Retention Index annotations.
#' \url{https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats\%20Retention\%20Index/JSON?page=1}
#'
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
#' Retrieval workflow: \url{https://github.com/coleygroup/icicle}.
#' @examples
#' f <- tempfile(fileext = ".msp")
#' writeLines(c("Name: example", "Num Peaks: 2", "43 100; 57 20;"), f)
#' lib <- importlib(c(Standards = f), origin = "experimental")
#' libraryMetadata(lib)
#' branched <- importlib("methylalkanes", max_spectra = 3)
#' retentionIndices(branched, phase = "DB5")
#' \dontrun{
#' importlib("MoNA", max_spectra = 100)
#' paths <- importlib("ICICLE", icicle_parts = c(0,3), download_only = TRUE)
#' attr(paths, "icicle_ri")
#' preview <- importlib(paths[1], icicle_rows = 1:1000, backend = "memory")
#' head(retentionIndices(preview, phase = "DB5"))
#' mix <- importlib(c("MACE", "Golm", "GCMS-ID"), gcmsid_sets = "NP-Atlas",
#'                  db_file = "combined.sqlite")
#' subset <- importlib("icicle_random_split_predictions_part00.hdf5",
#'                     icicle_rows = 1:1000, backend = "memory")
#' }
#' @export
importlib <- function(files, format="auto", source=names(files), origin="auto",
                      backend=c("auto","memory","sqlite"), db_file=NULL,
                      batch_size=1000L, max_spectra=Inf, icicle_rows=NULL,
                      cache_dir=tools::R_user_dir("GCMSprime","cache"),
                      encoding="UTF-8", strict=TRUE, icicle_parts=NULL,
                      gcmsid_sets="all", golm_column="VAR5", download_only=FALSE,
                      icicle_ri=TRUE) {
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
  if (!is.logical(download_only) || length(download_only)!=1L || is.na(download_only))
    stop("Use TRUE or FALSE for download_only.")
  if (!is.logical(icicle_ri) || length(icicle_ri)!=1L || is.na(icicle_ri))
    stop("Use TRUE or FALSE for icicle_ri.")
  if (!is.character(cache_dir) || length(cache_dir)!=1L || is.na(cache_dir) ||
      !nzchar(trimws(cache_dir))) stop("Supply a single cache directory.")
  key <- tolower(sub("^gcms-id$","gcmsid",files,ignore.case=TRUE))
  remote <- key %in% c("mace","mona","golm","gcmsid","icicle")
  bundled <- key %in% c("methylalkanes","methylalkane")
  # A path returned by download_only also points inside the installation.
  # It must never become the default location of a new SQLite database.
  same_name <- tolower(basename(files)) == "methylalkanes.msp" & file.exists(files)
  if (any(same_name)) {
    installed <- system.file("extdata", "methylalkanes.msp", package="GCMSprime")
    if (nzchar(installed)) bundled[same_name] <-
      normalizePath(files[same_name]) == normalizePath(installed)
  }
  if (any(bundled)) {
    if (any(!format[bundled] %in% c("auto","msp")))
      stop("The methylalkane library uses MSP format.")
    if (any(!origin[bundled] %in% c("auto","predicted")))
      stop("Methylalkane EI spectra are predicted.")
    if (is.null(source)) source <- rep("", count)
    source[bundled & !nzchar(source)] <- "GCMSprime methylalkanes v1"
    files[bundled] <- system.file("extdata", "methylalkanes.msp",
                                  package="GCMSprime", mustWork=TRUE)
    format[bundled] <- "msp"
    origin[bundled] <- "predicted"
  }
  if (is.null(icicle_parts) && any(key=="icicle"))
    icicle_parts <- getOption("GCMSprime.icicle_parts")
  if (!is.null(icicle_parts) && !any(key=="icicle"))
    stop("icicle_parts requires the ICICLE download name.")
  part <- rep("",count)
  if (any(remote)) {
    if (any(format[remote]!="auto" & format[remote]!=key[remote]))
      stop("Conflicting format for a download name.")
    fixed <- ifelse(key=="mace","experimental","predicted")
    if (any(key %in% c("mace","gcmsid","icicle") & origin!="auto" & origin!=fixed))
      stop("Conflicting origin for a download name.")
    if (any(!remote & (!file.exists(files) | dir.exists(files))))
      stop("Local library file does not exist: ",paste(files[!remote & !file.exists(files)],collapse=", "))
    if (!download_only && backend!="memory" && !is.null(db_file) && file.exists(db_file))
      stop("Supply a new db_file path.")
    format[remote] <- key[remote]
    parts <- lapply(seq_along(files),function(i) if (remote[i])
      library_parts(key[i],icicle_parts,gcmsid_sets,golm_column) else "")
    if (!download_only && any(key=="icicle") && !requireNamespace("hdf5r",quietly=TRUE))
      stop("Install hdf5r to import ICICLE, or use download_only=TRUE.")
    parent <- rep(seq_along(files),lengths(parts))
    part <- unlist(parts,use.names=FALSE)
    if (length(source)) {
      source <- source[parent]
      multi <- lengths(parts)[parent]>1L & nzchar(source)
      source[multi] <- paste(source[multi],part[multi],sep=": ")
    }
    files <- vapply(seq_along(parent), function(j) {
      i <- parent[j]
      if (remote[i]) library_cached_file(key[i],part[j],cache_dir) else files[[i]]
    }, "")
    limit <- limit[parent]
    origin <- origin[parent]
    format <- format[parent]
  }
  if (any(!file.exists(files) | dir.exists(files))) stop("Library file does not exist: ",
    paste(files[!file.exists(files) | dir.exists(files)],collapse=", "))
  ri_files <- rep(NA_character_,length(files))
  if (icicle_ri) {
    # Remote HDF5 files have already passed the published checksum. A local
    # file must represent the same original part before we can use its rows.
    for (i in which(format %in% c("icicle","auto"))) {
      if (!nzchar(part[i])) part[i] <- icicle_local_part(files[i])
      if (!nzchar(part[i])) next
      dir <- dirname(files[i])
      if (!file.exists(file.path(dir,library_resource("icicle_ri",part[i])$name)))
        dir <- cache_dir
      ri_files[i] <- library_cached_file("icicle_ri",part[i],dir)
    }
  }
  if (download_only) {
    if (any(!is.na(ri_files))) attr(files,"icicle_ri") <- ri_files
    return(files)
  }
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
         ri_file=ri_files[i],part=part[i],
         origin=if (is.null(fixed)) origin[i] else fixed)
  })
  if (anyDuplicated(vapply(inputs, `[[`, "", "source")))
    stop("Provide unique source labels for files with duplicate names.")
  if (!is.null(icicle_rows) && !any(vapply(inputs,function(x) x$type=="icicle",TRUE)))
    stop("icicle_rows requires ICICLE input.")
  if (backend=="auto")
    backend <- if (!is.null(db_file) || sum(file.size(files))>1e8) "sqlite" else "memory"
  if (backend=="sqlite" && is.null(db_file))
    db_file <- if (any(remote | bundled)) tempfile(fileext=".sqlite") else paste0(files[1],".sqlite")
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
  if (any(grepl("Golm Metabolome Database|^GMD_ID:|^Synon: MST N:",lines,ignore.case=TRUE))) return("golm")
  for (type in c("golm","nist","openchrom","mona"))
    if (grepl(paste0("(^|[^a-z])",type,"([^a-z]|$)"),name)) return(type)
  "msp"
}
