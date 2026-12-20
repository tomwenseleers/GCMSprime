# Do not apply original row positions to subsets or reordered local files.
icicle_local_part <- function(file) {
  label <- basename(file)
  k <- match(file.size(file),icicle_bytes)
  named <- grepl("^icicle_random_split_predictions_part0[0-9]\\.hdf5$",label)
  if (!named && is.na(k)) return("")
  if (is.na(k) || (named && label!=library_resource("icicle",sprintf("part%02d",k-1L))$name) ||
      !identical(unname(tools::md5sum(file)),icicle_md5[k])) {
    if (!named) return("")
    stop("Local file does not match the published ICICLE part. ",
         "For a custom file use icicle_ri = FALSE.",call.=FALSE)
  }
  sprintf("part%02d",k-1L)
}

# Each column in R is one spectrum in the original HDF5 file. Read only
# selected columns. Zero is reserved for a missing value in the integer file.
icicle_ri_reader <- function(f,part,n,db5=FALSE) {
  k <- as.integer(sub("part","",part))
  a <- hdf5r::h5attributes(f)
  phases <- c("DB1","DB5","DBWAX")
  columns <- "DB1_pred,DB1_half95,DB5_pred,DB5_half95,DBWAX_pred,DBWAX_half95"
  if (!isTRUE(a$format_version==1 && a$part==k && a$scale==100000 && a$missing==0 &&
              a$model=="GCMSprime-PubChem-v1" && a$source_md5==icicle_md5[k+1L] &&
              a$columns==columns) || !all(c("ri","inchikey14","status") %in% names(f)))
    stop("Incompatible ICICLE RI file for ",part,".")
  ri <- f[["ri"]]
  keys <- f[["inchikey14"]]
  status <- f[["status"]]
  if (!identical(as.numeric(ri$dims),c(6,n)) ||
      !identical(as.numeric(keys$dims),as.numeric(n)) ||
      !identical(as.numeric(status$dims),as.numeric(n)))
    stop("ICICLE spectrum and RI row counts disagree for ",part,".")
  function(rows,key) {
    if (!identical(as.character(keys[rows]),key))
      stop("ICICLE RI connectivity key mismatch in ",part,".")
    x <- if (db5) ri[3:4,rows,drop=FALSE] else ri[,rows,drop=FALSE]
    if (anyNA(x) || any(x < 0)) stop("Invalid ICICLE RI or interval width.")
    if (db5) return(x)
    x[x==0L] <- NA_integer_
    x <- x/100000
    j <- which(!is.na(x[c(1,3,5),,drop=FALSE]),arr.ind=TRUE)
    phase <- phases[j[,1L]]
    value <- x[cbind(2L*j[,1L]-1L,j[,2L])]
    # Keep a typed, empty table when every prediction in this batch is absent.
    tab <- data.frame(id=j[,2L],value=value,phase_class=phase,
      column=paste(phase,"class",recycle0=TRUE),convention=rep("model estimate",nrow(j)),
      origin=rep("predicted",nrow(j)),source=rep(paste(ri_model_label,"direct"),nrow(j)),
      raw=as.character(value),half95=x[cbind(2L*j[,1L],j[,2L])])
    list(status=as.character(status[rows]),indices=tab)
  }
}

# h5py compresses inchikey14 with LZF. Some HDF5 installations lack that
# filter, including the Windows hdf5r binaries. Read the stored chunk in that
# case only. The HDF5 mask records whether compression was skipped per chunk.
icicle_key_reader <- function(ds) {
  p <- ds$get_create_plist()
  on.exit(p$close())
  if (p$get_nfilters()!=1L || p$all_filters_avail() ||
      !identical(p$get_filter(0L)$name,"lzf"))
    return(function(rows) as.character(ds[rows]))
  width <- ds$chunk_dims
  if (length(ds$dims)!=1L || length(width)!=1L || width<1 || width>1e6 ||
      ds$get_type()$get_size()!=14)
    stop("Expected an ICICLE chunk of fixed-width 14-byte keys.")
  # hdf5r exposes these low-level calls on builds with HDF5 >= 1.10.3.
  symbol <- function(name,n) {
    f <- tryCatch(getNativeSymbolInfo(name,PACKAGE="hdf5r"),error=function(e) NULL)
    if (!isTRUE(f$numParameters==n))
      stop("Update hdf5r and HDF5 for LZF-compressed ICICLE keys.",call.=FALSE)
    f
  }
  size <- symbol("R_H5Dget_chunk_storage_size",3L)
  read_chunk <- symbol("R_H5Dread_chunk",6L)
  block <- NULL
  start <- -1
  function(rows) {
    offset <- ((rows-1) %/% width)*width
    result <- character(length(rows))
    for (at in unique(offset)) {
      if (start!=at) {
        info <- .Call(size$address,ds$id,at,0)
        bytes <- as.numeric(info$chunk_bytes)
        if (info$return_val!=0L || !is.finite(bytes) || bytes<=0 || bytes>14*width)
          stop("Invalid ICICLE key chunk size.")
        src <- .Call(read_chunk$address,ds$id,0,at,0L,raw(bytes),FALSE)
        if (src$return_val!=0L || !src$filters %in% 0:1)
          stop("Cannot read ICICLE key chunk.")
        block <<- if (src$filters==1) src$buf else icicle_lzf_cpp(src$buf,14*width)
        start <<- at
      }
      use <- which(offset==at)
      result[use] <- icicle_keys_cpp(block,as.integer(rows[use]-at))
    }
    result
  }
}

# Official files declare min_mz=0. Custom arrays without a binning attribute
# used one-based masses in the original importer.
icicle_first_mass <- function(h) {
  if (!"spectrum_binning" %in% hdf5r::h5attr_names(h)) return(1L)
  x <- as.character(hdf5r::h5attr(h,"spectrum_binning"))
  value <- function(k) {
    found <- regmatches(x,regexec(paste0("\\b",k,"\\s*=\\s*([-0-9.]+)"),x,perl=TRUE))
    if (length(found)!=1L || length(found[[1L]])!=2L) return(NA_real_)
    as.numeric(found[[1L]][2L])
  }
  start <- value("min_mz")
  if (!start %in% 0:1 || !isTRUE(value("bin_width")==1))
    stop("Expected ICICLE bins of width 1 starting at m/z 0 or 1.")
  as.integer(start)
}

# Read the published h5py layout with hdf5r's reversed dimension order.
icicle_stream <- function(input, append_columns, batch_size) {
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
  first_mass <- icicle_first_mass(h)
  read_keys <- icicle_key_reader(ds$inchikey14)
  read_ri <- NULL
  if (!is.na(input$ri_file)) {
    rf <- hdf5r::H5File$new(input$ri_file,mode="r")
    on.exit(rf$close_all(),add=TRUE)
    read_ri <- icicle_ri_reader(rf,input$part,dims[2])
  }
  ids <- if (is.null(input$rows)) seq_len(dims[2]) else as.integer(input$rows)
  n <- min(length(ids),input$limit)
  for (start in seq.int(1L,n,by=batch_size)) {
    rows <- ids[start:min(n,start+batch_size-1)]
    y <- ds$intensities[,rows,drop=FALSE]
    if (any(!is.finite(y) | y<0)) stop("Invalid ICICLE intensities.")
    # m/z 0 is not a physical ion. After dropping it the R row number
    # is the nominal m/z, including the last bin (749).
    if (first_mass==0L) y <- y[-1L,,drop=FALSE]
    key <- read_keys(rows)
    smi <- as.character(ds$smiles[rows])
    mw <- as.numeric(ds$mw[rows])
    fragments <- as.numeric(ds$num_fragments[rows])
    if (any(!grepl("^[A-Z]{14}$",key))) stop("Invalid ICICLE connectivity key.")
    meta <- data.frame(id=rows,name=smi,formula=NA_character_,cas=NA_character_,
      inchi=NA_character_,inchikey=NA_character_,smiles=smi,license=NA_character_,
      source=input$source,source_id=as.character(rows),origin="predicted",
      source_line=NA_real_,npeaks=as.integer(colSums(y>0)),pseudocount=NA_real_,
      source_file=basename(input$file),source_record=rows,format="icicle",inchikey14=key)
    indices <- NULL
    if (!is.null(read_ri)) {
      pred <- read_ri(rows,key)
      meta$ri_status <- pred$status
      indices <- pred$indices
    }
    mass <- lapply(seq_along(rows),function(i) which(y[,i]>0))
    intensity <- lapply(seq_along(rows),function(i) y[mass[[i]],i])
    fields <- data.frame(inchikey14=key,smiles=smi,mw=as.character(mw),
                         num_fragments=as.character(fragments))
    append_columns(meta,indices,mass,intensity,fields)
  }
}
