# Read the published h5py layout with hdf5r's reversed dimension order.
icicle_stream <- function(input, append_batch, batch_size) {
  if (!requireNamespace("hdf5r",quietly=TRUE))
    stop("Install hdf5r to import ICICLE HDF5 predictions.",call.=FALSE)
  h <- hdf5r::H5File$new(input$file,mode="r")
  on.exit(h$close_all())
  keys <- c("inchikey14","smiles","mw","num_fragments","intensities")
  if (!all(keys %in% names(h))) stop("Unrecognized ICICLE HDF5 schema.")
  ds <- lapply(keys,function(k) h[[k]])
  names(ds) <- keys
  dims <- ds$intensities$dims
  if (length(dims)!=2L || dims[1]!=750L || dims[2]<1 ||
      !all(vapply(ds[1:4],function(x) length(x$dims)==1L && x$dims==dims[2],TRUE)))
    stop("Expected ICICLE spectra with 750 bins and matching metadata lengths.")
  if (length(input$rows) && max(input$rows)>dims[2]) stop("icicle_rows outside this part.")
  ids <- if (is.null(input$rows)) seq_len(dims[2]) else as.integer(input$rows)
  n <- min(length(ids),input$limit)
  for (start in seq.int(1L,n,by=batch_size)) {
    rows <- ids[start:min(n,start+batch_size-1)]
    y <- ds$intensities[,rows,drop=FALSE]
    if (any(!is.finite(y) | y<0)) stop("Invalid ICICLE intensities.")
    key <- as.character(ds$inchikey14[rows])
    smi <- as.character(ds$smiles[rows])
    mw <- as.numeric(ds$mw[rows])
    fragments <- as.numeric(ds$num_fragments[rows])
    if (any(!grepl("^[A-Z]{14}$",key))) stop("Invalid ICICLE connectivity key.")
    meta <- data.frame(id=rows,name=smi,formula=NA_character_,cas=NA_character_,
      inchi=NA_character_,inchikey=NA_character_,smiles=smi,license=NA_character_,
      source=input$source,source_id=as.character(rows),origin="predicted",
      source_line=NA_real_,npeaks=as.integer(colSums(y>0)),pseudocount=NA_real_,
      source_file=basename(input$file),source_record=rows,format="icicle",inchikey14=key)
    append_batch(lapply(seq_along(rows),function(i) {
      mass <- which(y[,i]>0)
      list(metadata=meta[i,,drop=FALSE],indices=NULL,mass=as.numeric(mass),
           intensity=y[mass,i],fields=data.frame(tag=keys[1:4],
             value=c(key[i],smi[i],mw[i],fragments[i])))
    }))
  }
}
