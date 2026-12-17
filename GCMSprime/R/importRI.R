ri_connection <- function(path,write=FALSE) {
  library_require()
  if (!is.character(path) || length(path)!=1L || is.na(path) || !nzchar(path) ||
      dir.exists(path) || (!write && !file.exists(path)))
    stop("Supply an RI database filename.")
  if (write && !dir.exists(dirname(path))) dir.create(dirname(path),recursive=TRUE)
  con <- DBI::dbConnect(RSQLite::SQLite(),path,
    flags=if (write) RSQLite::SQLITE_RWC else RSQLite::SQLITE_RO)
  ok <- FALSE
  on.exit(if (!ok) DBI::dbDisconnect(con))
  tabs <- DBI::dbListTables(con)
  if (length(tabs) || !write) {
    if (!all(c("ri_format","ri_values","ri_sources","ri_cids") %in% tabs) ||
        !identical(DBI::dbGetQuery(con,"SELECT version FROM ri_format")$version,1L))
      stop("Expected a GCMSprime RI database, separate from the spectral library.")
  }
  ok <- TRUE
  con
}

ri_create <- function(con) {
  DBI::dbExecute(con,"CREATE TABLE ri_format(version INTEGER NOT NULL)")
  DBI::dbExecute(con,"INSERT INTO ri_format VALUES (1)")
  DBI::dbExecute(con,"CREATE TABLE ri_sources(
    source TEXT NOT NULL, kind TEXT NOT NULL, phase_class TEXT NOT NULL,
    fingerprint TEXT NOT NULL, n INTEGER NOT NULL, PRIMARY KEY(source,phase_class))")
  DBI::dbExecute(con,"CREATE TABLE ri_cids(
    source TEXT NOT NULL, source_record TEXT NOT NULL, cid INTEGER NOT NULL,
    PRIMARY KEY(source,source_record,cid))")
  DBI::dbExecute(con,"CREATE INDEX ri_cid ON ri_cids(cid)")
  DBI::dbExecute(con,"CREATE TABLE ri_values(
    id INTEGER PRIMARY KEY, source TEXT NOT NULL, source_record TEXT NOT NULL,
    source_id TEXT, observation TEXT NOT NULL, provider TEXT, name TEXT,
    inchikey TEXT, reported_key TEXT, key_status TEXT, value REAL NOT NULL,
    column_class TEXT, phase_class TEXT NOT NULL, convention TEXT, [column] TEXT,
    column_type TEXT, program TEXT, origin TEXT,
    UNIQUE(source,source_record,observation))")
  DBI::dbExecute(con,"CREATE INDEX ri_full ON ri_values(inchikey,phase_class)")
  DBI::dbExecute(con,"CREATE INDEX ri_phase_value ON ri_values(phase_class,value)")
}

ri_check_phase <- function(phase) {
  if (is.null(phase)) return(ri_classes)
  if (!is.character(phase) || !length(phase) || !all(phase %in% ri_classes))
    stop("Choose phase from DB1, DB5, DBWAX or unknown.")
  unique(phase)
}

#' Import and combine retention indices in SQLite
#'
#' Download the complete PubChem Kovats Retention Index heading or read
#' NIST-style RI records locally. Multiple sources and phases can share one
#' database. Molecular structure blocks are skipped.
#'
#' @param source \code{"pubchem"} (default), \code{"sdf"} or both. Supplying
#'   \code{sdf} alone selects local import without network access.
#' @param sdf Path to a local SD file with one KOVATS INDEX per record.
#' @param db_file RI database path, separate from any spectral SQLite library.
#' @param phase Optional selection of DB1, DB5, DBWAX and unknown. NULL imports
#'   all phases, including records without a phase assignment.
#' @param label Source label for a local file, defaulting to its basename.
#'   Use distinct labels for independently acquired collections.
#' @param cache_dir Directory for cached public pages and the default database.
#' @param refresh Fetch a fresh public snapshot or replace a changed local
#'   source. Replacement requires all phases when the source has changed.
#' @param batch_size Number of local SD records to read per batch.
#' @return A \code{GCMSri} handle with \code{path}, \code{n} and a
#'   \code{sources} table. Use \code{\link{retentionIndices}} for observations
#'   or \code{\link{annotateLibraryRI}} to join them to reference spectra.
#' @details
#' Reimporting unchanged phases is idempotent. Imports are transactional.
#' The ri_values table retains repeated observations, raw phase labels,
#' available method information and source identifiers. PubChem annotation
#' IDs are stored in source_record. CID links in ri_cids join on source and
#' source_record. PubChem's depositor InChIKey is extracted from SourceID.
#' No CID or structure lookup is required. The public heading does not
#' consistently distinguish RI conventions. Overlapping sources need not
#' represent independent measurements.
#'
#' Local SD files are never sent to PubChem. Standard and supplied InChIKeys
#' are compared when present. A connectivity conflict is retained for audit
#' and excluded from annotation. Missing keys remain unassigned. Local data
#' stay in the database you specify, so keep private indices outside shared
#' directories.
#' @references
#' \url{https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/Kovats\%20Retention\%20Index/JSON?page=1}
#'
#' \url{https://chemdata.nist.gov/dokuwiki/doku.php?id=chemdata:ridatabase}
#' @examples
#' f <- tempfile(fileext = ".sdf")
#' writeLines(c("Example", "M  END", ">  <KOVATS INDEX>", "1050", "",
#'              ">  <COLUMN CLASS>", "Semi-standard non-polar", "", "$$$$"), f)
#' db <- tempfile(fileext = ".sqlite")
#' if (all(vapply(c("DBI", "RSQLite", "jsonlite"), requireNamespace,
#'                logical(1), quietly = TRUE))) {
#'   ri <- importRI(sdf = f, db_file = db)
#'   retentionIndices(ri, phase = "DB5")
#' }
#' \dontrun{
#' ri <- importRI()
#' ri <- importRI(source = "pubchem", db_file = "indices.sqlite")
#' ri <- importRI(sdf = "observations.sdf", db_file = ri$path, phase = "DB1")
#' }
#' @export
importRI <- function(source=if (is.null(sdf)) "pubchem" else "sdf",
                     sdf=NULL, db_file=file.path(cache_dir,"retention-indices.sqlite"),
                     phase=NULL, label=if (!is.null(sdf)) basename(sdf) else NULL,
                     cache_dir=tools::R_user_dir("GCMSprime","cache"),
                     refresh=FALSE, batch_size=20000L) {
  source <- unique(tolower(source))
  if (!length(source) || !all(source %in% c("pubchem","sdf")))
    stop("Use source='pubchem' or source='sdf'.")
  if (!is.logical(refresh) || length(refresh)!=1L || is.na(refresh))
    stop("Use logical refresh.")
  if (!is.numeric(batch_size) || length(batch_size)!=1L || !is.finite(batch_size) ||
      batch_size<1 || batch_size>1e6 || batch_size!=floor(batch_size))
    stop("Use an integer batch_size between 1 and 1000000.")
  phases <- ri_check_phase(phase)
  if (!is.null(sdf)) source <- union(source,"sdf")
  if ("sdf" %in% source) {
    if (!is.character(sdf) || length(sdf)!=1L || !file.exists(sdf) || dir.exists(sdf))
      stop("Supply one local SDF file.")
    if (!is.character(label) || length(label)!=1L || is.na(label) ||
        !nzchar(trimws(label)) || tolower(label)=="pubchem") stop("Invalid local RI label.")
  }
  library_require()
  if ("pubchem" %in% source) pages <- ri_pages(cache_dir,refresh)
  con <- ri_connection(db_file,TRUE)
  on.exit(DBI::dbDisconnect(con))
  DBI::dbWithTransaction(con,{
    if (!DBI::dbExistsTable(con,"ri_format")) ri_create(con)
    for (kind in source) {
      public <- kind=="pubchem"
      dataset <- if (public) "PubChem" else label
      files <- if (public) pages else sdf
      fingerprint <- paste(unname(tools::md5sum(files)),collapse=",")
      ri_store(con,dataset,kind,files,phases,refresh,fingerprint,batch_size)
    }
  })
  ri_handle(con,db_file)
}

ri_store <- function(con,dataset,kind,files,phases,refresh,fingerprint,batch_size) {
  prev <- DBI::dbGetQuery(con,"SELECT phase_class,fingerprint FROM ri_sources WHERE source=?",
                          params=list(dataset))
  if (any(prev$fingerprint!=fingerprint)) {
    if (!refresh || !setequal(phases,ri_classes))
      stop("Source changed. Use a distinct label or refresh=TRUE with all phases.")
    for (tab in c("ri_values","ri_sources","ri_cids"))
      DBI::dbExecute(con,paste0("DELETE FROM ",tab," WHERE source=?"),params=list(dataset))
  } else phases <- setdiff(phases,prev$phase_class)
  if (!length(phases)) return(invisible(NULL))
  counts <- stats::setNames(integer(length(phases)),phases)
  emit <- function(z,links) {
    if (!nrow(z)) return(invisible(NULL))
    z <- z[z$phase_class %in% phases,,drop=FALSE]
    if (!nrow(z)) return(invisible(NULL))
    counts <<- counts+tabulate(match(z$phase_class,phases),nbins=length(phases))
    z$source <- dataset
    DBI::dbAppendTable(con,"ri_values",z)
    if (!is.null(links) && nrow(links)) {
      links <- links[links$source_record %in% z$source_record,,drop=FALSE]
      if (nrow(links)) {
        links$source <- dataset
        DBI::dbWriteTable(con,"incoming_cids",links,temporary=TRUE,overwrite=TRUE)
        DBI::dbExecute(con,"INSERT OR IGNORE INTO ri_cids SELECT source,source_record,cid FROM temp.incoming_cids")
      }
    }
    invisible(NULL)
  }
  if (kind=="pubchem") {
    for (i in seq_along(files)) {
      page <- ri_page(files[i],i,length(files))
      rows <- ri_pubchem_records(page$Annotation)
      if (!is.null(rows$values)) emit(rows$values,rows$links)
    }
  } else ri_sdf_records(files,emit,batch_size)
  DBI::dbAppendTable(con,"ri_sources",data.frame(source=dataset,kind=kind,
    phase_class=phases,fingerprint=fingerprint,n=unname(counts)))
  invisible(NULL)
}

ri_handle <- function(con,path) {
  z <- DBI::dbGetQuery(con,"SELECT source,kind,phase_class,n FROM ri_sources ORDER BY source,phase_class")
  structure(list(path=normalizePath(path,winslash="/",mustWork=TRUE),
                 n=sum(z$n),sources=z),class="GCMSri")
}

#' @rdname importRI
#' @export
openRI <- function(db_file) {
  con <- ri_connection(db_file)
  on.exit(DBI::dbDisconnect(con))
  ri_handle(con,db_file)
}

#' @rdname importRI
#' @method print GCMSri
#' @param x A retention-index database handle.
#' @param ... Other printing arguments.
#' @export
print.GCMSri <- function(x,...) {
  cat(format(x$n,big.mark=",")," retention-index observations in ",x$path,"\n",sep="")
  print(x$sources,row.names=FALSE)
  invisible(x)
}

ri_get <- function(x,which,phase) {
  con <- ri_connection(x$path)
  on.exit(DBI::dbDisconnect(con))
  where <- paste0("phase_class IN (",paste(DBI::dbQuoteString(con,ri_check_phase(phase)),collapse=","),")")
  if (!is.null(which)) {
    if (!is.numeric(which) || any(!is.finite(which) | which<1 | which!=floor(which)))
      stop("Invalid RI observation IDs.")
    where <- paste0(where," AND id IN (",if(length(which)) paste(as.integer(which),collapse=",") else "NULL",")")
  }
  DBI::dbGetQuery(con,paste0("SELECT * FROM ri_values WHERE ",where," ORDER BY id"))
}
