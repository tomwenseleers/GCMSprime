ri_classes <- c("DB1","DB5","DBWAX","unknown")

ri_phase <- function(label) {
  key <- toupper(gsub("[^A-Za-z0-9]","",label))
  ans <- rep("unknown",length(key))
  ans[key %in% c("STANDARDNONPOLAR","STDNP","DB1")] <- "DB1"
  ans[key %in% c("SEMISTANDARDNONPOLAR","SEMISTDNP","DB5")] <- "DB5"
  ans[key %in% c("STANDARDPOLAR","STDPOLAR","DBWAX")] <- "DBWAX"
  ans
}

ri_key <- function(x) {
  x <- toupper(trimws(sub("^InChIKey=","",x,ignore.case=TRUE)))
  x[!grepl("^[A-Z]{14}-[A-Z]{10}-[A-Z]$",x)] <- NA_character_
  x
}

ri_text <- function(x) {
  if (length(x)) as.character(x[[1L]]) else NA_character_
}

# A single annotation can refer to zero or several CIDs. Never multiply
# observations by the number of links. Preserve repeated equal observations.
ri_pubchem_records <- function(annotations) {
  a <- annotations
  getfield <- function(tag) vapply(a,function(z) ri_text(z[[tag]]),"")
  ids <- getfield("ANID")
  if (anyNA(ids) || anyDuplicated(ids)) stop("Missing or repeated PubChem annotation ID.")
  src <- getfield("SourceID")
  keys <- ri_key(sub("^RI for ","",src))
  cid <- lapply(a,function(z) as.integer(unlist(z$LinkedRecords$CID,use.names=FALSE)))
  links <- data.frame(source_record=rep(ids,lengths(cid)),
                      cid=as.integer(unlist(cid,use.names=FALSE)))
  blocks <- lapply(a,function(z) z$Data)
  owner <- rep(seq_along(a),lengths(blocks))
  data <- unlist(blocks,recursive=FALSE,use.names=FALSE)
  vals <- lapply(data,function(d) as.numeric(unlist(d$Value$Number,use.names=FALSE)))
  if (any(lengths(vals)==0L)) stop("Unexpected non-numeric PubChem RI entry.")
  if (!length(data)) return(list(values=NULL,links=links))
  classes <- vapply(data,function(d) ri_text(d$Name),"")
  pos <- rep(owner,lengths(vals))
  group <- rep(sequence(lengths(blocks)),lengths(vals))
  values <- unlist(vals,use.names=FALSE)
  if (any(!is.finite(values))) stop("Invalid PubChem retention index.")
  z <- data.frame(source_record=ids[pos],source_id=src[pos],
    observation=paste(group,sequence(lengths(vals)),sep="."),
    provider=getfield("SourceName")[pos],name=getfield("Name")[pos],
    inchikey=keys[pos],reported_key=keys[pos],
    key_status=ifelse(is.na(keys[pos]),"missing","reported"),
    value=values,column_class=rep(classes,lengths(vals)),
    phase_class=rep(ri_phase(classes),lengths(vals)),convention="unspecified",
    column=NA_character_,column_type=NA_character_,program=NA_character_,
    origin="experimental",stringsAsFactors=FALSE)
  list(values=z,links=links)
}

ri_sdf_records <- function(file, emit, batch_size) {
  tags <- c("KOVATS INDEX","ID","NAME","INCHIKEY","STDINCHIKEY","COLUMN CLASS",
            "ACTIVE PHASE","COLUMN TYPE","PROGRAM TYPE","DATA TYPE")
  handle <- ri_sdf_open_cpp(normalizePath(file,winslash="/",mustWork=TRUE),tags)
  on.exit(ri_sdf_close_cpp(handle))
  offset <- 0L
  repeat {
    mat <- ri_sdf_read_cpp(handle,as.integer(batch_size))
    if (!nrow(mat)) break
    colnames(mat) <- tags
    field <- function(k) library_text(mat[,k],"UTF-8")
    value <- suppressWarnings(as.numeric(field("KOVATS INDEX")))
    if (any(!is.finite(value))) stop("Missing or invalid KOVATS INDEX at SDF record ",
      offset+which(!is.finite(value))[1L],".")
    orig <- ri_key(field("INCHIKEY"))
    std <- ri_key(field("STDINCHIKEY"))
    key <- ifelse(is.na(std),orig,std)
    status <- ifelse(is.na(key),"missing",ifelse(is.na(std),"reported","standard"))
    both <- !is.na(std) & !is.na(orig)
    status[both & std!=orig] <- "different_full_keys"
    status[both & substr(std,1,14)!=substr(orig,1,14)] <- "conflict"
    cl <- field("COLUMN CLASS")
    conv <- field("DATA TYPE")
    conv[is.na(conv)] <- "unspecified"
    z <- data.frame(source_record=as.character(offset+seq_len(nrow(mat))),
      source_id=field("ID"),observation="1",provider="SDF",name=field("NAME"),
      inchikey=key,reported_key=orig,key_status=status,value=value,
      column_class=cl,phase_class=ri_phase(cl),convention=conv,
      column=field("ACTIVE PHASE"),column_type=field("COLUMN TYPE"),
      program=field("PROGRAM TYPE"),origin="experimental",stringsAsFactors=FALSE)
    emit(z,NULL)
    offset <- offset+nrow(mat)
  }
  if (!offset) stop("No RI records in SDF.")
}
