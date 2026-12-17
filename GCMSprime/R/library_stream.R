library_stream <- function(input, append_batch, batch_size, encoding, strict) {
  file <- input$file
  type <- input$type
  offset <- 0L
  if (type=="icicle") return(icicle_stream(input, append_batch, batch_size))
  emit <- function(batch) {
    parsed <- lapply(seq_along(batch), function(i) {
      row <- offset+i
      x <- batch[[i]]
      origin <- input$origin
      if (origin=="auto") {
        tags <- toupper(gsub("[^[:alnum:]]","",x$tags))
        labels <- tolower(trimws(x$values[tags %in% c("ORIGIN","SPECTRUMORIGIN","SPECTRUMTYPE","SPECTYPE")]))
        instrument <- x$values[tags=="INSTRUMENT"]
        predicted <- any(labels %in% c("predicted","computed","in silico","in-silico","insilico","simulated","theoretical"))
        measured <- any(labels %in% c("measured","experimental","observed"))
        origin <- if (predicted && measured) "unknown" else if (predicted) "predicted" else
          if (measured || type %in% c("golm","nist") ||
              (type=="mona" && any(nzchar(instrument) & !grepl("unknown|predicted|in.silico",instrument,ignore.case=TRUE)))) "experimental" else "unknown"
      }
      rec <- library_record(x,row,input$source,if (type=="gcmsid") "UTF-8" else encoding,origin)
      if (type=="golm") rec <- golm_record(rec,basename(file))
      rec$metadata$source_file <- basename(file)
      rec$metadata$source_record <- as.integer(row)
      rec$metadata$format <- type
      rec$metadata$inchikey14 <- NA_character_
      rec
    })
    if (type=="mace") {
      fields <- lapply(parsed,function(x) stats::setNames(x$fields$value,x$fields$tag))
      meta <- mace_metadata(list(metadata=do.call(rbind,lapply(parsed, `[[`, "metadata")),
                                 fields=fields))$metadata
      for (i in seq_along(parsed)) parsed[[i]]$metadata <- meta[i,,drop=FALSE]
    }
    append_batch(parsed)
    offset <<- offset+length(batch)
  }
  if (type=="gcmsid") return(gcmsid_stream(file,emit,batch_size,input$limit))
  handle <- msp_open_cpp(normalizePath(file,winslash="/",mustWork=TRUE))
  on.exit(msp_close_cpp(handle))
  while (offset < input$limit) {
    batch <- msp_read_cpp(handle,as.integer(min(batch_size,input$limit-offset)),isTRUE(strict))
    if (!length(batch)) break
    emit(batch)
  }
}
