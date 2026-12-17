#' Import a GCMS-ID predicted spectral library
#'
#' @param file Extracted GCMS-ID CSV file from its public downloads page.
#' @param backend,db_file,batch_size Storage options as in [readMSP()].
#' @param max_spectra Maximum number of CSV records to import.
#' @return A GCMSlibrary object with predicted spectra and predicted RI provenance.
#' @details The GCMS-ID columns compound_name, inchikey, compound_formula,
#'   retention_index_value, exact_mass and peak_list are read in batches. The
#'   StdNP, SemiStdNP and StdPolar name suffixes identify DB1, DB5 and DBWAX
#'   phase classes. Records with different RI predictions are retained separately.
#'   Unknown suffixes retain an unknown phase. All source columns are preserved.
#' @seealso <https://gcms-id.ca/downloads>
#' @export
readGCMSID <- function(file,backend=c("auto","memory","sqlite"),db_file=NULL,
                         batch_size=1000L,max_spectra=Inf) {
  importlib(file, format="gcmsid", backend=match.arg(backend), db_file=db_file,
            batch_size=batch_size, max_spectra=max_spectra)
}

gcmsid_columns <- c("compound_name","inchikey","compound_formula",
                    "retention_index_value","exact_mass","peak_list")

gcmsid_stream <- function(file, emit, batch_size, max_spectra) {
  input <- file(file, "rt", encoding="UTF-8")
  on.exit(close(input))
  header <- gcmsid_header(readLines(input, n=1L))
  if (!all(gcmsid_columns %in% header)) stop("The GCMS-ID CSV schema is not recognized.")
  n <- 0L
  repeat {
    z<-tryCatch(utils::read.csv(input,header=FALSE,col.names=header,nrows=min(batch_size,max_spectra-n),
      check.names=FALSE,stringsAsFactors=FALSE,colClasses="character",na.strings=character()),
      error=function(e) if(grepl("no lines available",conditionMessage(e),fixed=TRUE)) data.frame() else stop(e))
    if(!nrow(z)) break
    batch <- lapply(seq_len(nrow(z)), function(i) {
      phase<-if(grepl("_SemiStdNP$",z$compound_name[i])) "DB5" else
        if(grepl("_StdNP$",z$compound_name[i])) "DB1" else
        if(grepl("_StdPolar$",z$compound_name[i])) "DBWAX" else "unknown"
      peaks<-strsplit(z$peak_list[i],";",fixed=TRUE)[[1]];peaks<-trimws(peaks);peaks<-peaks[nzchar(peaks)]
      pairs <- strsplit(peaks, "[[:space:]:]+")
      if (!length(pairs) || any(lengths(pairs) != 2L))
        stop("Invalid GCMS-ID peak list at record ", n+i)
      values <- as.numeric(unlist(pairs, use.names=FALSE))
      if (any(!is.finite(values) | values < 0)) stop("Invalid GCMS-ID peak at record ", n+i)
      list(tags=c("Name","InChIKey","Formula",paste0("RI_",phase),"Exact Mass",
                  "Source ID",paste0("GCMS-ID_",header)),
           values=c(z$compound_name[i],z$inchikey[i],z$compound_formula[i],
                    z$retention_index_value[i],z$exact_mass[i],as.character(n+i),
                    as.character(z[i,])),
           mass=values[c(TRUE,FALSE)], intensity=values[c(FALSE,TRUE)], line=n+i+1L)
    })
    emit(batch)
    n <- n + nrow(z)
    if (n >= max_spectra) break
  }
}
