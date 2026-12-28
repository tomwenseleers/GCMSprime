# Rscript fit.R CDF_DIRECTORY PSF_STANDARD_CDF NEW_OUTPUT_DIRECTORY [MEMORY_MIB]
library(GCMSprime)
library(logconNMF)
stopifnot(packageVersion("GCMSprime") >= "0.2.3", packageVersion("logconNMF") >= "0.2.3")
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 3:4, length(list.files(args[1L], "[.]cdf$", ignore.case=TRUE))==100L)
if (length(args) == 4L) {
  budget <- as.numeric(args[4L])
  stopifnot(is.finite(budget), budget > 0)
  options(logconNMF.memory_MiB = budget)
}
out <- args[3L]
if (dir.exists(file.path(out,"analysis"))) stop("Use a fresh analysis directory.")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
print(sessionInfo())
stopifnot(!"L0glm" %in% loadedNamespaces())
Sys.setenv(R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
# Workspace for explicit blocks, subject to the memory planner.
options(logconNMF.stripe_MiB = 4096L)
ncores <- 16L
set.seed(171117L)
start <- proc.time()[["elapsed"]]
standard <- GCMSprime:::GCMS_read_cdf(args[2L],NULL)
psf <- estimatePSF(standard$Y,time=standard$time,family=quasipoisson("identity"),
  method="standard",nwindows=10L,precluster=1L,ncores=8L)
rm(standard)
calibration <- proc.time()[["elapsed"]]-start
batch <- gcmsDeco(args[1L],output_dir=file.path(out,"analysis"),ncores=ncores,
  psf_control=list(standard=psf,workers=min(10L,ncores)),
  batch=list(workers=8L),verbose=TRUE)
elapsed <- proc.time()[["elapsed"]]-start
stopifnot(!"L0glm" %in% loadedNamespaces())
summary <- cbind(data.frame(mode="package", samples=100L,seconds=elapsed,calibration_seconds=calibration),
  batch$coupled$conditional_objective)
summary$GIC <- as.numeric(GCMSprime::GIC(batch))
summary$initial_seconds <- batch$coupled$seconds["initial"]
summary$conditional_seconds <- batch$coupled$seconds["simultaneous"]
write.csv(summary,file.path(out,"fit.csv"),row.names=FALSE)
stage_times <- as.data.frame(as.list(c(calibration=calibration,batch$seconds)))
write.csv(stage_times,file.path(out,"timing.csv"),row.names=FALSE)
write.csv(as.data.frame(batch$coupled$storage), file.path(out, "storage.csv"), row.names = FALSE)
saveRDS(batch,file.path(out,"fit.rds"))
utils::write.csv(batch$coupled$initial_selection, file.path(out, "initial-selection.csv"),
                 row.names = FALSE)
utils::write.csv(as.data.frame(as.list(batch$coupled$refinement$batch_moves)),
                 file.path(out, "moves.csv"), row.names = FALSE)
