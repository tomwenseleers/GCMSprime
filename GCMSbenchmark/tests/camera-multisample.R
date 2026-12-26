library(GCMSbenchmark)
deps <- c("xcms","CAMERA","BiocParallel","GCMSprime","ncdf4")
if (all(vapply(deps,requireNamespace,logical(1),quietly=TRUE))) {
  work <- tempfile("camera-multisample-")
  dir.create(work)
  files <- file.path(work,c("b.cdf","a.cdf"))
  seconds <- seq(0,100,by=.4)
  for (i in seq_along(files)) {
    # Reverse the relative ion intensities in the two samples.
    spectrum <- if (i==1L) c(10,8,6,4,0,0) else c(3,5,7,9,0,0)
    peak <- 1e4 * exp(-.5 * ((seconds-35-i*.3)/1.5)^2)
    signal <- round(outer(peak,spectrum))
    GCMSprime::writeGCMSCDF(signal,files[i],time=seconds/60,mass=50:55)
  }
  config <- list(detection=list(fwhm=2.6,snthresh=1.5), fwhm_grouping=list(perfwhm=.8),
    grouping=FALSE,min_ions=4L,alignment=list(bw=2.6,mzwid=.5,minfrac=0,minsamp=1L))
  fit <- GCMSbenchmark(files,file.path(work,"joint"),method="xcms+CAMERA",
    control=list("xcms+CAMERA"=config))
  z <- fit$methods[["xcms+CAMERA"]]
  if (!identical(z$status,"ok")) {
    logs <- list.files(work,pattern="^run[.]log$",recursive=TRUE,full.names=TRUE)
    for (f in logs) cat(utils::tail(readLines(f,warn=FALSE),12L),sep="\n")
    stop(z$message,call.=FALSE)
  }
  stopifnot(nrow(z$peaks)==2L,z$shared>=1L,length(unique(z$peaks$group))==1L,
    fit$summary$estimated_rank==z$shared,all(z$peaks$group %in% z$alignment_ids))
  base_mz <- vapply(z$spectra,function(p) p[which.max(p[,2]),1],numeric(1))
  stopifnot(all(base_mz==ifelse(z$peaks$sample=="b",50,53)))
}
