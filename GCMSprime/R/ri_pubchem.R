# PUG-View already supplies the depositor's InChIKey in SourceID.
# Never send structures, keys or other data from a local library to PubChem.
ri_page <- function(file, page, total=NULL) {
  x <- jsonlite::fromJSON(file,simplifyVector=FALSE)$Annotations
  if (!isTRUE(x$Page==page) || !length(x$Annotation) ||
      !isTRUE(x$TotalPages>=page) || (!is.null(total) && !isTRUE(x$TotalPages==total)))
    stop("Incomplete or inconsistent PubChem RI page ",page,". Start a fresh cache.")
  x
}

ri_pages <- function(cache_dir, refresh=FALSE, fetch=utils::download.file) {
  path <- file.path(cache_dir,"pubchem-ri")
  if (!dir.exists(path)) dir.create(path,recursive=TRUE,showWarnings=FALSE)
  if (!dir.exists(path)) stop("Cannot create PubChem RI cache.")
  current <- file.path(path,"current")
  if (!refresh && file.exists(current)) {
    info <- readLines(current,warn=FALSE)
    if (length(info)!=1L || !grepl("^snapshot-[a-zA-Z0-9]+$",info))
      stop("Invalid PubChem cache manifest.")
    snapshot <- file.path(path,info)
    hashes <- readLines(file.path(snapshot,"checksums"),warn=FALSE)
    files <- file.path(snapshot,sprintf("%05d.json",seq_along(hashes)))
    if (!length(files) || !identical(unname(tools::md5sum(files)),hashes))
      stop("Incomplete or damaged PubChem cache. Use refresh=TRUE.")
    return(normalizePath(files,winslash="/",mustWork=TRUE))
  }
  snapshot <- tempfile("snapshot-",tmpdir=path)
  if (!dir.create(snapshot)) stop("Cannot stage PubChem download.")
  complete <- FALSE
  old <- options(timeout=max(getOption("timeout"),120))
  on.exit({
    options(old)
    if (!complete) unlink(snapshot,recursive=TRUE)
  })
  base <- paste0("https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/",
                 "heading/Kovats%20Retention%20Index/JSON?page=")
  page <- 1L
  total <- NULL
  files <- character()
  repeat {
    dest <- file.path(snapshot,sprintf("%05d.json",page))
    for (attempt in 1:5) {
      Sys.sleep(if (attempt==1L) 0.3 else 2^(attempt-1L))
      res <- tryCatch({
        status <- fetch(paste0(base,page),dest,mode="wb",quiet=TRUE)
        if (!isTRUE(status==0L)) stop("download failed")
        ri_page(dest,page,total)
      },error=identity)
      if (!inherits(res,"error")) break
      if (attempt==5L) stop("PubChem page ",page,": ",conditionMessage(res))
    }
    total <- res$TotalPages
    if (page==1L || page%%10L==0L || page==total)
      message("PubChem RI page ",page," of ",total)
    files <- c(files,dest)
    if (page==total) break
    page <- page+1L
  }
  writeLines(unname(tools::md5sum(files)),file.path(snapshot,"checksums"))
  manifest <- tempfile(tmpdir=path)
  writeLines(basename(snapshot),manifest)
  if (!file.rename(manifest,current)) stop("Cannot publish PubChem cache manifest.")
  complete <- TRUE
  normalizePath(files,winslash="/",mustWork=TRUE)
}
