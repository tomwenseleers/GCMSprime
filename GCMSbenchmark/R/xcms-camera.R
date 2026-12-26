bench_xcms_camera <- function(files,out,ncores,control,timeout,dots) {
  need_package("xcms")
  need_package("CAMERA")
  min_ions <- if (is.null(control$min_ions)) 3L else control$min_ions
  if (length(min_ions)!=1L || !is.numeric(min_ions) || !is.finite(min_ions) ||
      min_ions<1L || min_ions!=floor(min_ions))
    stop("xcms+CAMERA min_ions must be a positive integer.",call.=FALSE)
  workers <- min(ncores,length(files))
  if (!is.null(control$alignment) && (!is.list(control$alignment) || length(files)<2L))
    stop("Supply xcms density-grouping arguments in a list for two or more samples.",call.=FALSE)
  config <- file.path(out,"settings.rds")
  result <- file.path(out,"xcms-camera.rds")
  saveRDS(list(files=files,libraries=.libPaths(),workers=workers,
    min_ions=min_ions,detection=control$detection,fwhm_grouping=control$fwhm_grouping,
    grouping=control$grouping,alignment=control$alignment),config)
  rscript <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  # R CMD check sets R_TESTS to a file relative to the parent test directory.
  # The worker runs in a separate directory and reads its setup from config.
  run <- bench_time(run_logged(rscript,c("--vanilla",adapter_asset("run-xcms-camera.R"),
    config,result),out,file.path(out,"run.log"),timeout,env=c(R_TESTS="")))
  native <- readRDS(result)
  ids <- attr(native,"alignment_ids")
  parts <- lapply(seq_along(files),function(i) {
    sample <- native[[i]]
    p <- sample$peaks
    records(peak_table(sample_id(files[i]),p$id,p$rt,p$area,p$height,
      group=if (is.null(ids)) NA_character_ else p$id),
      sample$spectra,sample$profiles)
  })
  answer <- combine_records(parts,"xcms summed ion area (count-seconds)","xcms representative-ion trace")
  answer$analysis <- run$seconds
  answer$workers <- workers
  if (!is.null(ids)) {
    answer$alignment_ids <- ids
    answer$shared <- length(ids)
    answer$ion_features <- attr(native,"ion_features")
    answer$note <- "Native multisample CAMERA pseudospectra after xcms ion correspondence."
  } else if (length(files)>1L) answer$note <- "CAMERA groups coeluting ions separately within each sample."
  answer
}
