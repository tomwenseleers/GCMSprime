library_require <- function() {
  for(p in c("DBI","RSQLite","jsonlite")) if(!requireNamespace(p,quietly=TRUE))
    stop("Install ",p," for spectral-library storage.",call.=FALSE)
}
library_connect <- function(x) {
  library_require()
  con<-DBI::dbConnect(RSQLite::SQLite(),x$path,flags=RSQLite::SQLITE_RO)
  version<-DBI::dbGetQuery(con,"SELECT version FROM format")$version
  if(!identical(version,1L)) {DBI::dbDisconnect(con);stop("Unsupported spectral-library format.")}
  con
}
library_ri_table <- function(con) {
  tables <- c("retentionIndices", "retention_indices")
  found <- intersect(tables, DBI::dbListTables(con))
  if (length(found)) found[[1L]] else NULL
}
library_decode <- function(x) readBin(x,double(),n=length(x)%/%8L,size=8L,endian="little")
library_encode <- function(x) writeBin(as.double(x),raw(),size=8L,endian="little")
library_text <- function(x,encoding) {
  value<-iconv(x,from=encoding,to="UTF-8")
  missing<-is.na(value)&!is.na(x)
  if(any(missing)) value[missing]<-iconv(x[missing],from="windows-1252",to="UTF-8",sub="byte")
  value
}
library_record <- function(x,id,source,encoding,origin) {
  tags<-library_text(x$tags,encoding);values<-library_text(x$values,encoding)
  raw_fields<-data.frame(tag=tags,value=values)
  comments<-values[toupper(tags)%in%c("COMMENTS","COMMENT")]
  pairs<-unlist(lapply(comments,function(value)
    regmatches(value,gregexpr('"[^"=]+=[^"]*"',value,perl=TRUE))[[1]]),use.names=FALSE)
  if(length(pairs)) {
    pairs<-substring(pairs,2L,nchar(pairs)-1L)
    at<-regexpr("=",pairs,fixed=TRUE)
    tags<-c(tags,substring(pairs,1L,at-1L));values<-c(values,substring(pairs,at+1L))
  }
  # OpenChrom preserves NIST's column-specific RI summary in comments.
  ri_pairs<-unlist(lapply(comments,function(value) regmatches(value,
    gregexpr('(?i)\\b(?:SemiStdNP|StdNP|StdPolar)\\s*=\\s*[0-9][^[:space:];"]*',value,perl=TRUE))[[1]]),use.names=FALSE)
  if(length(ri_pairs)) {
    at<-regexpr("=",ri_pairs,fixed=TRUE)
    tags<-c(tags,trimws(substring(ri_pairs,1L,at-1L)))
    values<-c(values,trimws(substring(ri_pairs,at+1L)))
  }
  keys<-toupper(gsub("[^[:alnum:]]","",tags))
  field<-function(names) {i<-which(keys%in%names);if(length(i)) values[i[1]] else NA_character_}
  metadata<-data.frame(id=as.integer(id),name=field("NAME"),formula=field("FORMULA"),
    cas=field(c("CASNO","CAS","CASNUMBER")),inchi=field(c("INCHI","STDINCHI")),
    inchikey=field(c("INCHIKEY","STDINCHIKEY")),smiles=field(c("SMILES","CANONICALSMILES")),
    license=field("LICENSE"),source=source,source_id=field(c("DB","ID","REFID","DBNUMBER","NIST","NISTNO","ACCESSION","SOURCEID")),
    origin=origin,source_line=x$line,npeaks=length(x$mass),stringsAsFactors=FALSE)
  count<-suppressWarnings(as.numeric(field(c("PSEUDOCOUNT","IONTOTAL","TOTALIONCOUNT"))))
  metadata$pseudocount<-if(length(count)==1L&&is.finite(count)&&count>0) count else NA_real_
  ri<-which(keys%in%c("RI","RETENTIONINDEX","KOVATSRI","KOVATSINDEX","RIUNKNOWN","SEMISTDNP","STDNP","STDPOLAR")|
    grepl("^(RETENTIONINDEX|KOVATS|RI(DB|STANDARD|SEMI))",keys))
  # An RI source can itself contain digits. Metadata must never generate index values.
  ri<-ri[!grepl("(ORIGIN|SOURCE)$",keys[ri])]
  ri_field<-function(phase, suffix) {
    prefix<-c("RI","RETENTIONINDEX")
    specific<-keys %in% paste0(prefix,phase,suffix)
    idx<-if(any(specific)) specific else keys %in% paste0(prefix,suffix)
    unique(trimws(values[idx]))
  }
  # A single NIST retention-index line may describe more than one phase.
  # Keep the original line in raw_fields, splitting only the parsed values.
  if (length(ri)) {
    pattern <- "(?i)\\b(?:SemiStdNP|StdNP|StdPolar|User)\\s*=\\s*[0-9][^[:space:];,\"]*"
    pieces <- regmatches(values[ri],gregexpr(pattern,values[ri],perl=TRUE))
    multi <- lengths(pieces)>1L
    if (any(multi)) {
      idx <- rep(ri[multi],lengths(pieces)[multi])
      prior <- length(values)
      values <- c(values,unlist(pieces[multi],use.names=FALSE))
      tags <- c(tags,tags[idx])
      keys <- c(keys,keys[idx])
      ri <- c(ri[!multi],prior+seq_along(idx))
    }
  }
  ri<-ri[!duplicated(paste(keys[ri],trimws(values[ri]),sep="\r"))]
  indices<-lapply(ri,function(i) {
    number<-suppressWarnings(as.numeric(sub("^.*?([0-9]+(?:\\.[0-9]+)?).*$","\\1",values[i],perl=TRUE)))
    if(!is.finite(number)||number<=0) return(NULL)
    column<-field(c("COLUMN","COLUMNNAME","COLUMNPHASE","STATIONARYPHASE","GCCOLUMN"))
    label<-paste(tags[i],values[i]);compact<-toupper(gsub("[^[:alnum:]]","",label))
    phase<-if(grepl("DBWAX|STANDARDPOLAR|STDPOLAR|PEG|CARBOWAX",compact)) "DBWAX" else
      if(grepl("DB5|SEMISTANDARDNONPOLAR|SEMISTDNP|5MS",compact)) "DB5" else
      if(grepl("DB1|STANDARDNONPOLAR|STDNP",compact)) "DB1" else "unknown"
    if(phase=="unknown"&&!is.na(column)) {
      compact<-toupper(gsub("[^[:alnum:]]","",column))
      phase<-if(grepl("DBWAX|STANDARDPOLAR|STDPOLAR|PEG|CARBOWAX",compact)) "DBWAX" else
        if(grepl("DB5|SEMISTANDARDNONPOLAR|SEMISTDNP|5MS",compact)) "DB5" else
        if(grepl("DB1|STANDARDNONPOLAR|STDNP",compact)) "DB1" else "unknown"
    }
    status<-tolower(ri_field(phase,"ORIGIN"))
    status[status %in% c("measured","observed")]<-"experimental"
    status[status %in% c("computed","in silico","in-silico","simulated","theoretical")]<-"predicted"
    status<-unique(status)
    ri_origin<-if(length(status)) {
      if(length(status)==1L && status %in% c("predicted","experimental")) status else "unknown"
    } else if (grepl("PREDICT",label,ignore.case=TRUE) || origin=="predicted") "predicted" else "unknown"
    provenance<-ri_field(phase,"SOURCE")
    ri_source<-if(length(provenance)==1L && nzchar(provenance)) provenance else source
    data.frame(id=as.integer(id),value=number,phase_class=phase,
      column=if(is.na(column)) tags[i] else paste(tags[i],column,sep="; "),
      convention=if(grepl("KOVATS",compact)) "Kovats" else "unknown",
      origin=ri_origin,source=ri_source,raw=values[i],stringsAsFactors=FALSE)
  })
  list(metadata=metadata,fields=raw_fields,
    indices=do.call(rbind,indices),mass=x$mass,intensity=x$intensity)
}

#' Import a mass spectral library
#'
#' Stream NIST-compatible MSP files into sparse in-memory or disk-backed storage.
#' OpenChrom Agilent and Shimadzu exports and MoNA/Golm MSP fields are accepted.
#'
#' @param file Local MSP file. Compressed files should first be extracted.
#' @param backend Storage: auto uses SQLite for files larger than 100 MB.
#' @param db_file SQLite output path; required for the sqlite backend. Auto storage
#'   uses a new file beside the MSP when this is omitted.
#' @param batch_size Number of records buffered per transaction.
#' @param source Library provenance, defaulting to the input filename.
#' @param encoding Text encoding; UTF-8 input with Windows-1252 fallback is supported.
#' @param origin By default read explicit spectrum origin tags and leave
#'   unlabelled spectra unknown. Supply a single origin to override the tags.
#' @param strict Check the declared number of peaks against the parsed pairs.
#' @param max_spectra Optional import limit, useful for previews.
#' @return A GCMSlibrary object. Memory objects contain sparse spectra;
#'   disk objects retain a path and open read-only connections when queried.
#' @details MSP tags are case-insensitive. Repeated tags, synonyms and unknown
#'   fields remain available through libraryMetadata(raw=TRUE). Raw masses and
#'   intensities are retained as double precision arrays. Sparse matrix extraction
#'   sums duplicate masses; nominal binning and normalization are explicit options.
#'   Explicit Pseudocount/Ion_total tags retain a supplied full-spectrum total;
#'   librarySearch uses it for count-sensitive comparisons without changing raw peaks.
#'   In-memory libraries store a dgCMatrix plus compact metadata. Exceptional
#'   unsorted, duplicate or zero-intensity peak records retain exact raw arrays.
#'
#'   SQLite stores one pair of little-endian float64 blobs per spectrum, indexed
#'   metadata and a long retention-index table. Import is transactional and uses
#'   bounded batches. Library files can be moved and reopened with openLibrary().
#'   Existing databases are never overwritten. No live connection is serialized.
#'
#'   Retention indices retain their raw field, phase class and provenance.
#'   NIST/OpenChrom comment summaries SemiStdNP, StdNP and StdPolar map to
#'   DB5, DB1 and DBWAX; slash-delimited uncertainty fields remain in the raw value.
#'   DB1, DB5 and DBWAX denote nonpolar, semi-standard nonpolar and polar classes;
#'   a separate column/stationary-phase field also supplies the RI phase class.
#'   An unspecified column remains unknown. Zero RI placeholders are omitted from
#'   the index table. Supplied SMILES are preserved without chemical canonicalization.
#' @examples
#' f <- tempfile(fileext=".msp")
#' writeLines(c("Name: example", "Formula: C2H6O", "RI_DB5: 560",
#'              "Num Peaks: 3", "31 100; 45 60; 46 20;"), f)
#' lib <- readMSP(f)
#' lib
#' libraryMetadata(lib)
#' retentionIndices(lib)
#' spectra(lib)
#' @export
readMSP <- function(file,backend=c("auto","memory","sqlite"),db_file=NULL,
                     batch_size=1000L,source=basename(file),encoding="UTF-8",
                     origin=c("auto","unknown","experimental","predicted"),strict=TRUE,
                     max_spectra=Inf) {
  backend<-match.arg(backend);origin<-match.arg(origin)
  importlib(file, format="msp", backend=backend, db_file=db_file,
            batch_size=batch_size, source=source, encoding=encoding,
            origin=origin, strict=strict, max_spectra=max_spectra)
}

# All input readers emit the same bounded batches. Publish only after every
# reader succeeds, so a bad later file cannot leave a partial index.
library_store <- function(inputs, backend, db_file, batch_size, encoding, strict) {
  source <- paste(vapply(inputs, `[[`, "", "source"), collapse=" | ")
  n <- nb <- 0L
  batches <- list()
  if(backend=="sqlite") {
    library_require()
    if(is.null(db_file)||length(db_file)!=1L||file.exists(db_file)) stop("Supply a new db_file path.")
    dir.create(dirname(db_file),recursive=TRUE,showWarnings=FALSE)
    temporary<-tempfile(tmpdir=dirname(db_file),fileext=".sqlite")
    con<-DBI::dbConnect(RSQLite::SQLite(),temporary)
    on.exit({DBI::dbDisconnect(con);if(file.exists(temporary)) unlink(temporary)},add=TRUE)
    DBI::dbWriteTable(con,"format",data.frame(version=1L,source=source))
    DBI::dbExecute(con,"PRAGMA journal_mode=DELETE")
    DBI::dbExecute(con,"PRAGMA synchronous=OFF")
  }
  with_ri <- any(vapply(inputs,function(x) !is.na(x$ri_file),TRUE))
  # Use batch-local positions until the final append. This keeps ICICLE
  # source rows distinct from global library IDs even in mixed imports.
  append_columns <- function(meta,ri,mass,intensity,fields) {
    meta$id <- n + seq_len(nrow(meta))
    if (with_ri && !"ri_status" %in% names(meta)) meta$ri_status <- NA_character_
    if (!is.null(ri)) {
      ri$id <- n + ri$id
      if (with_ri && !"half95" %in% names(ri)) ri$half95 <- NA_real_
    }
    if (backend=="memory") {
      nb <<- nb+1L
      raw <- if (is.data.frame(fields)) {
        lapply(seq_len(nrow(meta)),function(i) vapply(fields,`[[`,"",i))
      } else lapply(fields,function(f) stats::setNames(f$value,f$tag))
      batches[[nb]] <<- list(meta=meta,ri=ri,mass=mass,intensity=intensity,fields=raw)
    } else {
      if (is.data.frame(fields)) {
        # ICICLE has four fixed tags. Serialize their columns together,
        # avoiding millions of calls to the generic MSP JSON serializer.
        pairs <- lapply(names(fields),function(tag) {
          value <- fields[[tag]]
          paste0('{"tag":"',tag,'","value":',
                 ifelse(is.na(value),"null",encodeString(value,quote='"')),'}')
        })
        meta$fields <- paste0("[",do.call(paste,c(pairs,list(sep=","))),"]")
      } else meta$fields <- vapply(fields,jsonlite::toJSON,"",auto_unbox=TRUE)
      meta$mass<-lapply(mass,library_encode)
      meta$intensity<-lapply(intensity,library_encode)
      DBI::dbWithTransaction(con,{
        if(DBI::dbExistsTable(con,"spectra")) DBI::dbAppendTable(con,"spectra",meta) else DBI::dbWriteTable(con,"spectra",meta)
        if(!is.null(ri)) {if(DBI::dbExistsTable(con,"retentionIndices")) DBI::dbAppendTable(con,"retentionIndices",ri) else DBI::dbWriteTable(con,"retentionIndices",ri)}
      })
    }
    n <<- n + nrow(meta)
  }
  append_batch <- function(parsed) {
    ri <- lapply(seq_along(parsed),function(i) {
      r <- parsed[[i]]$indices
      if (!is.null(r)) r$id <- i
      r
    })
    append_columns(do.call(rbind,lapply(parsed,`[[`,"metadata")),do.call(rbind,ri),
                   lapply(parsed,`[[`,"mass"),lapply(parsed,`[[`,"intensity"),
                   lapply(parsed,`[[`,"fields"))
  }
  for (input in inputs) {
    before <- n
    if (input$type=="icicle") icicle_stream(input,append_columns,batch_size)
    else library_stream(input, append_batch, batch_size, encoding, strict)
    if (before == n) stop("No spectra imported from ", input$source, call.=FALSE)
  }
  if(!n) stop("No spectra imported.")
  if(backend=="sqlite") {
    library_require()
    DBI::dbExecute(con,"CREATE UNIQUE INDEX spectrum_id ON spectra(id)")
    for(field in c("name","cas","inchikey","source_id")) DBI::dbExecute(con,paste0("CREATE INDEX spectrum_",field," ON spectra(",field,")"))
    if(DBI::dbExistsTable(con,"retentionIndices")) {
      DBI::dbExecute(con,"CREATE INDEX retention_id ON retentionIndices(id)")
      DBI::dbExecute(con,"CREATE INDEX retention_phase_value ON retentionIndices(phase_class,value,id)")
    }
    # Close before renaming on Windows; the on.exit handler is then replaced.
    DBI::dbDisconnect(con);on.exit({if(file.exists(temporary)) unlink(temporary)},add=FALSE)
    if(!file.rename(temporary,db_file)) stop("Cannot finalize library database.")
    return(openLibrary(db_file))
  }
  combine <- function(field) unlist(lapply(batches,`[[`,field),recursive=FALSE)
  metadata<-do.call(rbind,lapply(batches,`[[`,"meta"));rownames(metadata)<-NULL
  fields<-combine("fields")
  mass<-combine("mass");intensity<-combine("intensity")
  all_mass<-unlist(mass,use.names=FALSE)
  grid<-sort(unique(all_mass))
  matrix<-Matrix::drop0(Matrix::sparseMatrix(i=match(all_mass,grid),
    j=rep.int(seq_len(n),lengths(mass)),x=unlist(intensity,use.names=FALSE),dims=c(length(grid),n),
    dimnames=list(as.character(grid),as.character(seq_len(n)))))
  exceptions<-lapply(seq_len(n),function(i) {
    if(is.unsorted(mass[[i]],strictly=TRUE)||any(intensity[[i]]==0))
      cbind(mass=mass[[i]],intensity=intensity[[i]]) else NULL
  })
  structure(list(backend="memory",n=n,matrix=matrix,mass=grid,metadata=metadata,
    fields=fields,exceptions=exceptions,indices=do.call(rbind,lapply(batches,`[[`,"ri")),
    source=source),class="GCMSlibrary")
}

#' @rdname readMSP
#' @param path Existing spectral-library SQLite file.
#' @export
openLibrary <- function(path) {
  if(!file.exists(path)) stop("Library database does not exist.")
  x<-structure(list(backend="sqlite",path=normalizePath(path,winslash="/")),class="GCMSlibrary")
  con<-library_connect(x);on.exit(DBI::dbDisconnect(con))
  x$n<-DBI::dbGetQuery(con,"SELECT COUNT(*) AS n FROM spectra")$n
  x$source<-DBI::dbGetQuery(con,"SELECT source FROM format")$source;x
}
library_ids <- function(x,which) {
  if(is.null(which)) return(seq_len(x$n))
  if(!is.numeric(which)||anyNA(which)||any(which<1|which>x$n|which!=floor(which))) stop("Invalid spectrum indices.")
  as.integer(which)
}
library_fetch <- function(x,which,peaks=FALSE) {
  ids<-library_ids(x,which)
  if(x$backend=="memory") return(lapply(ids,function(i) {
    raw<-NULL
    if(peaks) {
      raw<-x$exceptions[[i]]
      if(is.null(raw)) {
        column<-x$matrix[,i,drop=FALSE]
        raw<-cbind(mass=x$mass[column@i+1L],intensity=column@x)
      }
    }
    list(metadata=x$metadata[i,,drop=FALSE],
      fields=data.frame(tag=names(x$fields[[i]]),value=unname(x$fields[[i]])),
      mass=if(peaks) unname(raw[,1]) else NULL,intensity=if(peaks) unname(raw[,2]) else NULL)
  }))
  if(!length(ids)) return(list())
  con<-library_connect(x);on.exit(DBI::dbDisconnect(con))
  columns<-if(peaks) "*" else paste(DBI::dbQuoteIdentifier(con,
    setdiff(DBI::dbListFields(con,"spectra"),c("mass","intensity"))),collapse=",")
  z<-DBI::dbGetQuery(con,paste0("SELECT ",columns," FROM spectra WHERE id IN (",paste(unique(ids),collapse=","),")"))
  z<-z[match(ids,z$id),,drop=FALSE]
  lapply(seq_along(ids),function(i) list(metadata=z[i,setdiff(names(z),c("mass","intensity","fields")),drop=FALSE],
    fields=jsonlite::fromJSON(z$fields[i]),mass=if(peaks) library_decode(z$mass[[i]]) else NULL,
    intensity=if(peaks) library_decode(z$intensity[[i]]) else NULL))
}

#' Inspect spectral-library metadata
#' @param x A GCMSlibrary object.
#' @param which Spectrum indices; NULL selects every record.
#' @param raw Return a list of original tag/value tables, preserving repeated tags.
#' @return A metadata data frame, or a list of raw field tables.
#'   For ICICLE with precomputed indices, \code{ri_status} records prediction
#'   status, including formal charge warnings and reasons for missing values.
#' @export
libraryMetadata <- function(x,which=NULL,raw=FALSE) {
  if(raw) return(lapply(library_fetch(x,which),`[[`,"fields"))
  # A status or identity lookup need not parse millions of raw field tables.
  ids <- library_ids(x,which)
  if (!length(ids)) return(NULL)
  if (x$backend=="memory") return(x$metadata[ids,,drop=FALSE])
  con <- library_connect(x)
  on.exit(DBI::dbDisconnect(con))
  columns <- setdiff(DBI::dbListFields(con,"spectra"),c("mass","intensity","fields"))
  sql <- paste0("SELECT ",paste(DBI::dbQuoteIdentifier(con,columns),collapse=","),
                " FROM spectra")
  if (is.null(which)) return(DBI::dbGetQuery(con,paste(sql,"ORDER BY id")))
  z <- DBI::dbGetQuery(con,paste0(sql," WHERE id IN (",paste(unique(ids),collapse=","),")"))
  z[match(ids,z$id),,drop=FALSE]
}

#' Extract spectral-library peaks or a sparse mass matrix
#' @param x A GCMSlibrary object.
#' @param which Spectrum indices; select batches for large databases.
#' @param format Sparse matrix (mass rows, spectrum columns) or raw peak lists.
#' @param nominal Bin masses to the nearest integer; FALSE preserves exact masses.
#' @param normalize Optional unit-sum (l1) or unit-Euclidean-norm (l2) spectra.
#' @return A dgCMatrix or a list of two-column mass/intensity matrices.
#' @export
spectra <- function(x,which=NULL,format=c("matrix","list"),nominal=FALSE,
                    normalize=c("none","l1","l2")) {
  format<-match.arg(format);normalize<-match.arg(normalize);ids<-library_ids(x,which)
  z<-library_fetch(x,ids,TRUE)
  raw<-lapply(z,function(x)cbind(mass=x$mass,intensity=x$intensity))
  if(format=="list") return(raw)
  masses<-lapply(raw,function(x) if(nominal) floor(x[,1]+.5) else x[,1]);grid<-sort(unique(unlist(masses)))
  ans<-Matrix::sparseMatrix(i=match(unlist(masses),grid),j=rep(seq_along(z),lengths(masses)),
    x=unlist(lapply(raw,function(x)x[,2])),dims=c(length(grid),length(z)),
    dimnames=list(as.character(grid),as.character(ids)))
  ans<-Matrix::drop0(ans)
  if(normalize!="none") {
    d<-if(normalize=="l1") Matrix::colSums(ans) else sqrt(Matrix::colSums(ans^2))
    ans<-ans%*%Matrix::Diagonal(x=ifelse(d>0,1/d,0));colnames(ans)<-as.character(ids)
  }
  ans
}

#' Extract retention indices and their provenance
#' @param x A GCMSlibrary or GCMSri object. See \code{\link{importRI}}.
#' @param which Spectrum indices, or observation IDs for a GCMSri database.
#' @param phase Optional DB1, DB5, DBWAX or unknown phase filter.
#' @return A long data frame with one row per recorded index.
#'   For retention indices predicted by GCMSprime for ICICLE, \code{half95} is the half-width of the model's
#'   95 percent prediction interval in RI units. Missing estimates have no row.
#' @export
retentionIndices <- function(x,which=NULL,phase=NULL) {
  if(inherits(x,"GCMSri")) return(ri_get(x,which,phase))
  ids<-library_ids(x,which)
  if(x$backend=="memory") {
    z<-x$indices
    if(!is.null(z) && !is.null(which)) z<-z[z$id%in%ids,,drop=FALSE]
  } else {
    con<-library_connect(x);on.exit(DBI::dbDisconnect(con))
    table <- library_ri_table(con)
    z <- NULL
    if (!is.null(table) && length(ids)) {
      # Use the phase index rather than materialising all three ICICLE phases.
      where <- character()
      if (!is.null(which)) where <- paste0("id IN (",paste(unique(ids),collapse=","),")")
      if (length(phase)) where <- c(where,paste0("phase_class IN (",
        paste(DBI::dbQuoteString(con,as.character(phase)),collapse=","),")"))
      sql <- paste("SELECT * FROM",DBI::dbQuoteIdentifier(con,table))
      if (length(where)) sql <- paste(sql,"WHERE",paste(where,collapse=" AND "))
      z <- DBI::dbGetQuery(con,sql)
      if (length(phase)) phase <- NULL
    }
  }
  if(is.null(z)) return(data.frame(id=integer(),value=numeric(),phase_class=character(),
    column=character(),convention=character(),origin=character(),source=character(),raw=character()))
  if(!is.null(phase)) z<-z[z$phase_class%in%phase,,drop=FALSE]
  if(is.null(which)) z[order(z$id),,drop=FALSE] else z[order(match(z$id,ids)),,drop=FALSE]
}

#' @rdname readMSP
#' @param x A GCMSlibrary object.
#' @param ... Additional printing arguments.
#' @method print GCMSlibrary
#' @export
print.GCMSlibrary <- function(x,...) {
  cat(format(x$n,big.mark=",")," spectra; ",x$backend," library\n",sep="")
  if(x$backend=="sqlite") cat(x$path,"\n")
  invisible(x)
}
