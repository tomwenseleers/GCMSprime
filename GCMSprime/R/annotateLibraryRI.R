ri_prepare <- function(con,phase,source,convention,program,column_type,method,match) {
  # Only the temporary schema is writable on the read-only RI connection.
  predicate <- function(col,v) {
    if (!is.character(v) || !length(v) || anyNA(v)) stop("Invalid RI filter: ",col)
    paste0(col," IN (",paste(DBI::dbQuoteString(con,v),collapse=","),")")
  }
  keep <- c("inchikey IS NOT NULL","key_status <> 'conflict'","value > 0",
            "lower(convention) NOT LIKE '%lee%'",
            "lower(convention) NOT LIKE '%scale definition%'",
            predicate("phase_class",ri_check_phase(phase)))
  if (!is.null(source)) keep <- c(keep,predicate("source",source))
  if (!is.null(convention)) keep <- c(keep,predicate("convention",convention))
  if (!is.null(column_type)) keep <- c(keep,predicate("column_type",column_type))
  if (!is.null(program)) keep <- c(keep,predicate("program",program))
  select <- paste0("SELECT source,source_record,observation,inchikey,value,phase_class,
    coalesce([column],column_class,'unknown') AS [column],convention,origin
    FROM ri_values WHERE ",paste(keep,collapse=" AND "))
  if (method=="median") {
    select <- paste0("WITH eligible AS (",select,"),
      ranked AS (SELECT *,
        row_number() OVER (PARTITION BY inchikey,phase_class,source ORDER BY value) AS pos,
        count(*) OVER (PARTITION BY inchikey,phase_class,source) AS n,
        min([column]) OVER (PARTITION BY inchikey,phase_class,source) AS col1,
        max([column]) OVER (PARTITION BY inchikey,phase_class,source) AS col2,
        min(convention) OVER (PARTITION BY inchikey,phase_class,source) AS conv1,
        max(convention) OVER (PARTITION BY inchikey,phase_class,source) AS conv2
        FROM eligible)
      SELECT inchikey,phase_class,source,avg(value) AS value,
        CASE WHEN col1=col2 THEN col1 ELSE 'multiple' END AS [column],
        CASE WHEN conv1=conv2 THEN conv1 ELSE 'multiple' END AS convention,
        origin, n AS ri_n, 'median' AS raw
      FROM ranked WHERE pos IN ((n+1)/2,(n+2)/2)
      GROUP BY inchikey,phase_class,source")
  } else {
    select <- paste0("SELECT inchikey,phase_class,source,value,[column],convention,
      origin,1 AS ri_n,source_record||':'||observation AS raw FROM (",select,")")
  }
  DBI::dbExecute(con,paste("CREATE TEMP TABLE eligible_ri AS",select))
  DBI::dbExecute(con,"CREATE INDEX temp.eligible_key ON eligible_ri(inchikey)")
  if (match=="connectivity") {
    DBI::dbExecute(con,"CREATE TEMP TABLE unique_block AS
      SELECT substr(inchikey,1,14) AS block,min(inchikey) AS inchikey FROM eligible_ri
      GROUP BY block HAVING count(DISTINCT inchikey)=1")
    DBI::dbExecute(con,"CREATE UNIQUE INDEX temp.by_block ON unique_block(block)")
  }
}

ri_hits <- function(con,z,match) {
  key <- ri_key(z$inchikey)
  block <- substr(key,1,14)
  if (match=="connectivity" && "inchikey14" %in% names(z)) {
    partial <- is.na(block) & grepl("^[A-Z]{14}$",z$inchikey14)
    block[partial] <- z$inchikey14[partial]
  }
  ids <- data.frame(id=z$id,fullkey=key,block=block)
  ids <- ids[!is.na(ids$block),,drop=FALSE]
  if (!nrow(ids)) return(NULL)
  DBI::dbWriteTable(con,"targets",ids,temporary=TRUE,overwrite=TRUE)
  join <- if (match=="connectivity")
    "LEFT JOIN unique_block b ON t.block=b.block
     JOIN eligible_ri r ON r.inchikey=coalesce(b.inchikey,t.fullkey)"
  else "JOIN eligible_ri r ON r.inchikey=t.fullkey"
  DBI::dbGetQuery(con,paste("SELECT t.id,r.value,r.phase_class,r.[column],r.convention,
      r.origin,r.source,r.raw,r.ri_n,r.inchikey AS ri_key,
      CASE WHEN t.fullkey=r.inchikey THEN 'inchikey' ELSE 'connectivity' END AS ri_match
      FROM temp.targets t",join,"ORDER BY t.id,r.phase_class,r.source,r.value,r.raw"))
}

ri_extend <- function(old,add,missing_only) {
  if (is.null(add) || !nrow(add)) return(old)
  if (is.null(old) || !nrow(old)) return(add)
  if (missing_only) {
    group <- function(d) paste(d$id,d$phase_class)
    add <- add[!group(add) %in% group(old),,drop=FALSE]
  }
  if (!nrow(add)) return(old)
  if (!"ri_n" %in% names(old)) old$ri_n <- NA_integer_
  if (!"ri_key" %in% names(old)) old$ri_key <- NA_character_
  if (!"ri_match" %in% names(old)) old$ri_match <- NA_character_
  if ("half95" %in% names(old) && !"half95" %in% names(add)) add$half95 <- NA_real_
  both <- rbind(old,add)
  both[!duplicated(both) | seq_len(nrow(both))<=nrow(old),,drop=FALSE]
}

ri_annotate_sqlite <- function(x,ri,match,missing_only,db_file,in_place,batch_size) {
  if (in_place && !is.null(db_file)) stop("Use either in_place or db_file.")
  if (in_place) {
    path <- x$path
  } else {
    if (is.null(db_file)) db_file <- tempfile(fileext=".sqlite")
    if (!is.character(db_file) || length(db_file)!=1L || is.na(db_file) ||
        !nzchar(db_file) || file.exists(db_file)) stop("Supply a new db_file path.")
    if (!dir.exists(dirname(db_file))) dir.create(dirname(db_file),recursive=TRUE)
    path <- tempfile(tmpdir=dirname(db_file),fileext=".sqlite")
    on.exit(if (file.exists(path)) unlink(path))
  }
  con <- DBI::dbConnect(RSQLite::SQLite(),path)
  on.exit(if (DBI::dbIsValid(con)) DBI::dbDisconnect(con),add=TRUE,after=FALSE)
  if (!in_place) {
    from <- library_connect(x)
    tryCatch(RSQLite::sqliteCopyDatabase(from,con),finally=DBI::dbDisconnect(from))
  }
  table <- library_ri_table(con)
  if (is.null(table)) table <- "retentionIndices"
  tab <- as.character(DBI::dbQuoteIdentifier(con,table))
  cols <- intersect(c("id","inchikey","inchikey14"),DBI::dbListFields(con,"spectra"))
  if (!"inchikey" %in% cols) stop("Library lacks the InChIKey field.")
  DBI::dbWithTransaction(con,{
    if (!DBI::dbExistsTable(con,table))
      DBI::dbExecute(con,paste0("CREATE TABLE ",tab," (id INTEGER, value REAL,
        phase_class TEXT,[column] TEXT,convention TEXT,origin TEXT,source TEXT,raw TEXT)"))
    types <- c(ri_n="INTEGER",ri_key="TEXT",ri_match="TEXT")
    for (field in setdiff(names(types),DBI::dbListFields(con,table)))
      DBI::dbExecute(con,paste("ALTER TABLE",tab,"ADD COLUMN",field,types[[field]]))
    DBI::dbExecute(con,paste0("CREATE INDEX IF NOT EXISTS retention_id ON ",tab,"(id)"))
    DBI::dbExecute(con,paste0("CREATE INDEX IF NOT EXISTS retention_phase_value ON ",
                              tab,"(phase_class,value,id)"))
    last <- 0L
    repeat {
      z <- DBI::dbGetQuery(con,paste0("SELECT ",paste(cols,collapse=","),
        " FROM spectra WHERE id>? ORDER BY id LIMIT ?"),params=list(last,as.integer(batch_size)))
      if (!nrow(z)) break
      last <- max(z$id)
      add <- ri_hits(ri,z,match)
      if (is.null(add) || !nrow(add)) next
      DBI::dbWriteTable(con,"new_obs",add,temporary=TRUE,overwrite=TRUE)
      by <- if (missing_only) c("id","phase_class") else names(add)
      same <- paste0("old.[",by,"] IS a.[",by,"]",collapse=" AND ")
      fields <- paste0("[",names(add),"]",collapse=",")
      DBI::dbExecute(con,paste0("INSERT INTO ",tab," (",fields,") SELECT DISTINCT ",
        fields," FROM temp.new_obs a WHERE NOT EXISTS (SELECT 1 FROM ",tab,
        " old WHERE ",same,")"))
    }
  })
  DBI::dbDisconnect(con)
  if (!in_place && (file.exists(db_file) || !file.rename(path,db_file)))
    stop("Cannot publish annotated database.")
  openLibrary(if (in_place) path else db_file)
}

#' Add external retention indices to reference spectra
#'
#' Match observations from \code{\link{importRI}} to a spectral library while
#' preserving the original spectra, their provenance and any existing indices.
#'
#' @param x A GCMSlibrary created by \code{\link{importlib}} or \code{\link{openLibrary}}.
#' @param ri A GCMSri object, the path to its SQLite file, or the result
#'   of \code{\link{predictRI}}. Use \code{\link{asPredictedRI}} to save
#'   predictions for reuse.
#' @param phase Column classes to add. Unknown phases are excluded by default.
#' @param source Optional source labels from \code{ri$sources}.
#' @param match Match complete InChIKeys by default. With \code{"connectivity"}
#'   also accept the first 14 characters only if exactly one eligible full
#'   key exists for the block. Such matches cannot resolve stereochemistry.
#' @param method Use the median per key, phase and source or retain all values.
#' @param missing_only Only add phases absent from a spectrum before this call.
#'   Defaults to TRUE for a prediction data frame and FALSE for an RI database.
#' @param convention,program,column_type Optional exact filters on the stored
#'   method fields, particularly useful for local SDF observations.
#' @param db_file For a disk-backed spectral library, a new output file.
#'   Defaults to a temporary copy. Not used for memory libraries.
#' @param in_place Explicitly update a disk-backed spectral library in one
#'   SQLite transaction, avoiding a potentially large copy.
#' @param batch_size Number of spectra per disk batch.
#' @return A GCMSlibrary. Inspect added rows with \code{\link{retentionIndices}}.
#' @details Rows with conflicting connectivity keys, nonpositive indices,
#'   explicitly labelled Lee indices and scale definitions are never joined.
#'   PubChem values can mix RI conventions, so inspect their spread before
#'   relying on a narrow tolerance. The ri_match, ri_key and ri_n fields
#'   record the matching rule, RI key and number of original observations.
#'   For individual observations raw records the source_record and observation
#'   identifiers separated by a colon. Repeated calls with unchanged inputs
#'   do not duplicate added rows. A spectral library augmented with private
#'   measurements is also private.
#' @examples
#' \dontrun{
#' ri <- importRI()
#' lib <- annotateLibraryRI(importlib("MACE"), ri, phase = "DB5")
#' retentionIndices(lib)
#' }
#' @export
annotateLibraryRI <- function(x,ri,phase=c("DB1","DB5","DBWAX"),source=NULL,
                              match=c("inchikey","connectivity"),method=c("median","all"),
                              missing_only=FALSE,convention=NULL,program=NULL,column_type=NULL,
                              db_file=NULL,in_place=FALSE,batch_size=50000L) {
  if (!inherits(x,"GCMSlibrary")) stop("Supply a GCMSlibrary.")
  predicted <- inherits(ri,"GCMSriPrediction")
  if (predicted && missing(missing_only)) missing_only <- TRUE
  if (inherits(ri,"GCMSri")) ri <- ri$path
  match <- match.arg(match)
  method <- match.arg(method)
  for (flag in list(missing_only,in_place))
    if (!is.logical(flag) || length(flag)!=1L || is.na(flag)) stop("Expected a logical flag.")
  if (!is.numeric(batch_size) || length(batch_size)!=1L || !is.finite(batch_size) ||
      batch_size<1 || batch_size>1e6 || batch_size!=floor(batch_size)) stop("Invalid batch_size.")
  if (x$backend=="memory" && (!is.null(db_file) || in_place))
    stop("db_file and in_place apply to disk-backed spectral libraries.")
  con <- if (predicted) ri_connection(":memory:",write=TRUE) else ri_connection(ri)
  on.exit(DBI::dbDisconnect(con))
  if (predicted) ri_write_predictions(con, ri_prediction_values(ri))
  ri_prepare(con,phase,source,convention,program,column_type,method,match)
  if (x$backend=="sqlite")
    return(ri_annotate_sqlite(x,con,match,missing_only,db_file,in_place,batch_size))
  add <- ri_hits(con,x$metadata,match)
  x$indices <- ri_extend(x$indices,add,missing_only)
  x
}
