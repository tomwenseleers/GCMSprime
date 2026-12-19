# Zenodo 22854374. Part numbers are zero-based, in contrast to R row numbers.
icicle_md5 <- c(
  "4bdd890167ebbc103986e274972d8a0a", "b9561c0c03a6c13357ce3e8ede6dc4cd",
  "45fc5bf7b6f422a8fcebaeffcafbf825", "c70e357b7b118e92aae619034cd8283e",
  "11be134681a9e6206bb8fe7449357cb4", "1bc8221c25eed09309aab4798b8980b9",
  "81f915de39ea6543a9848abb40711998", "75d98f660ff73f3522991af6df11aa4e",
  "e8d864e22637d56a2db49d32f32708dd", "d1753ec8755d267f53c49e1c4eab866d")
icicle_bytes <- c(10481357186,10651904882,10764281423,9139179473,8991376668,
                  9283784145,9054651098,10409116480,10623614596,10918497924)
gcmsid_sets <- c("NIST20","HMDB","NP-MRD_Plants","NP-Atlas","NSLE")

library_parts <- function(type, icicle_parts, gcmsid_sets_requested, golm_column) {
  if (type=="icicle") {
    p <- icicle_parts
    if (is.character(p) && length(p) && all(grepl("^(part)?0?[0-9]$",p)))
      p <- as.integer(sub("^part","",p))
    if (!is.numeric(p) || !length(p) || anyNA(p) || !all(p %in% 0:9) || anyDuplicated(p))
      stop("Select unique icicle_parts from 0:9, e.g. icicle_parts = c(0, 3).")
    return(sprintf("part%02d",as.integer(p)))
  }
  if (type=="gcmsid") {
    k <- tolower(gcmsid_sets_requested)
    if (identical(k,"all")) return(gcmsid_sets)
    k[k %in% c("np-mrd","plants")] <- "np-mrd_plants"
    i <- match(k,tolower(gcmsid_sets))
    if (!length(i) || anyNA(i) || anyDuplicated(i))
      stop("Select unique gcmsid_sets from ",paste(gcmsid_sets,collapse=", ")," or 'all'.")
    return(gcmsid_sets[i])
  }
  if (type=="golm") {
    cols <- toupper(golm_column)
    if (!length(cols) || !all(cols %in% c("VAR5","MDN35")) || anyDuplicated(cols))
      stop("Choose VAR5, MDN35 or both for golm_column.")
    return(cols)
  }
  type
}

library_resource <- function(type, part) {
  switch(type,
    mona=list(name="MoNA-export-GC-MS_Spectra.msp",
              url="https://mona.fiehnlab.ucdavis.edu/rest/downloads/predefined"),
    golm=list(name=paste0("GMD_20111121_",part,"_ALK_MSP.txt"),
              url="https://gmd.mpimp-golm.mpg.de/download/"),
    gcmsid=list(name=paste0(part,".csv"),url=paste0("https://gcms-id.ca/",part,".zip")),
    icicle={
      k <- as.integer(sub("part","",part))+1L
      name <- paste0("icicle_random_split_predictions_",part,".hdf5")
      list(name=name,md5=icicle_md5[k],size=icicle_bytes[k],
           url=paste0("https://zenodo.org/api/records/22854374/files/",name,"/content"))
    },
    icicle_ri={
      tab <- utils::read.csv(system.file("extdata","ICICLE-RI-v1.csv",
                                         package="GCMSprime",mustWork=TRUE))
      i <- match(as.integer(sub("part","",part)),tab$part)
      if (is.na(i) || tab$source_md5[i]!=icicle_md5[i])
        stop("The ICICLE RI manifest does not match the spectral release.")
      list(name=tab$file[i],md5=tab$md5[i],size=tab$bytes[i],
           url=paste0("https://github.com/tomwenseleers/GCMSprime/releases/download/",
                      "icicle-ri-v1/",tab$file[i]))
    })
}

library_download <- function(url, path, large=FALSE) {
  old <- options(timeout=max(getOption("timeout"), if (large) 86400 else 1800))
  on.exit(options(old))
  status <- utils::download.file(url,path,method="libcurl",mode="wb",quiet=!interactive())
  if (status!=0L) stop("Download failed for ",url)
}

# Resolve the current export instead of hard-coding MoNA's rotating UUID.
mona_export <- function(path) {
  if (!requireNamespace("jsonlite",quietly=TRUE)) stop("Install jsonlite to download MoNA.")
  catalogue <- jsonlite::fromJSON(path,simplifyVector=FALSE)
  entries <- Filter(function(x) identical(x$label,"GC-MS Spectra"),catalogue)
  if (length(entries)!=1L) stop("Cannot locate the MoNA GC-MS collection.")
  export <- entries[[1L]]$mspExport
  if (length(export$id)!=1L || !grepl("^[0-9a-fA-F-]+$",export$id) ||
      !identical(export$format,"msp")) stop("Invalid MoNA MSP export.")
  list(url=paste0("https://mona.fiehnlab.ucdavis.edu/rest/downloads/retrieve/",export$id),
       size=export$size)
}

golm_export <- function(path, resource) {
  html <- paste(readLines(path,warn=FALSE,encoding="latin1"),collapse=" ")
  # GMD links may be relative, or point to a download handler with a filename label.
  links <- regmatches(html,gregexpr("(?i)<a\\s[^>]*href\\s*=\\s*['\"][^'\"]+['\"][^>]*>.*?</a>",html,perl=TRUE))[[1]]
  id <- sub("\\.txt$","",resource$name)
  compact <- function(x) gsub("[^A-Z0-9]","",toupper(x))
  links <- links[grepl(compact(id),compact(links),fixed=TRUE)]
  if (!length(links)) return(paste0(resource$url,resource$name))
  href <- sub("(?i)^.*?href\\s*=\\s*['\"]([^'\"]+)['\"].*$","\\1",links[1],perl=TRUE)
  href <- gsub("&amp;","&",href,fixed=TRUE)
  host <- "https://gmd.mpimp-golm.mpg.de"
  href <- sub("^https?://gmd\\.mpimp-golm\\.mpg\\.de/","/",href)
  if (grepl("^//|^[a-zA-Z]+:",href)) stop("Unexpected Golm download link.")
  paste0(if (startsWith(href,"/")) host else resource$url,href)
}

library_unpack <- function(path, type, dir) {
  if (!identical(readBin(path,"raw",n=4L),as.raw(c(80,75,3,4)))) {
    if (type=="golm") return(path)
    stop("Expected a ZIP archive.")
  }
  entries <- utils::unzip(path,list=TRUE)
  pattern <- switch(type,gcmsid="\\.csv$",mona="\\.msp$",golm="\\.(txt|msp)$")
  take <- which(grepl(pattern,entries$Name,ignore.case=TRUE) &
                !grepl("(^|/)(__MACOSX/|\\.)",entries$Name))
  if (length(take)!=1L) stop("Expected exactly one spectral file in the ZIP archive.")
  member <- entries$Name[take]
  if (grepl("(^|/)\\.\\.(/|$)|^/|:|\\\\",member)) stop("Unsafe ZIP member.")
  out <- utils::unzip(path,files=member,exdir=dir,junkpaths=TRUE)
  if (length(out)!=1L || !isTRUE(file.size(out)==entries$Length[take]))
    stop("Incomplete spectral file.")
  out
}

library_cached_file <- function(type, part, cache_dir, fetch=library_download) {
  if (type=="mace") return(mace_file(cache_dir))
  item <- library_resource(type,part)
  if (!dir.exists(cache_dir)) dir.create(cache_dir,recursive=TRUE,showWarnings=FALSE)
  if (!dir.exists(cache_dir)) stop("Cannot create library cache: ",cache_dir)
  path <- file.path(cache_dir,item$name)
  sidecar <- paste0(path,".md5")
  verify <- function(file) {
    if (!is.null(item$size) && !isTRUE(file.size(file)==item$size))
      stop("Wrong file size for ",item$name)
    expected <- item$md5
    if (is.null(expected) && file.exists(sidecar)) expected <- readLines(sidecar,n=1L)
    hash <- unname(tools::md5sum(file))
    if (is.na(hash) || (!is.null(expected) && !identical(hash,expected)))
      stop("Checksum mismatch for ",item$name,". Use a new cache directory.")
    if (is.null(item$md5)) {
      detected <- detect_library(file)
      if (type=="gcmsid" && detected!="gcmsid") stop("Unexpected GCMS-ID schema.")
      if (type!="gcmsid" && !detected %in% c("msp",type))
        stop("Unexpected MSP data for ",type)
    }
    hash
  }
  if (file.exists(path)) {
    hash <- verify(path)
    if (is.null(item$md5) && !file.exists(sidecar)) writeLines(hash,sidecar)
    return(path)
  }
  dir <- tempfile("download-",tmpdir=cache_dir)
  if (!dir.create(dir)) stop("Cannot stage download in ",cache_dir)
  on.exit(unlink(dir,recursive=TRUE))
  payload <- file.path(dir,"payload")
  url <- item$url
  tryCatch({
    if (type %in% c("mona","golm")) {
      index <- file.path(dir,"catalogue")
      fetch(url,index)
      if (type=="mona") {
        export <- mona_export(index)
        url <- export$url
      } else url <- golm_export(index,item)
    }
    large <- type %in% c("icicle","icicle_ri")
    if (large) message("Downloading ",item$name," (",round(item$size/1e9,2)," GB)")
    fetch(url,payload,large=large)
    if (type=="mona" && !is.null(export$size) && file.size(payload)!=export$size)
      stop("Incomplete MoNA archive.")
    data <- if (large) payload else library_unpack(payload,type,dir)
    hash <- verify(data)
    if (file.exists(path) || !file.rename(data,path)) stop("Cannot publish cached library.")
    if (is.null(item$md5)) writeLines(hash,sidecar)
  },error=function(e) stop("Cannot cache ",item$name," from ",url,". ",
    conditionMessage(e)," You can place the original extracted file at ",path,".",call.=FALSE))
  path
}
