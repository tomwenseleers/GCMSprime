# The native GC alignment uses the sample filename and MSDec ScanID. Negative
# peak IDs mark missing or gap-filled cells without a deconvolved spectrum.
msdial_peak_groups <- function(peaks, group_ids, membership_file) {
  tab <- utils::read.delim(membership_file, check.names = FALSE, colClasses = "character",
                          quote = "", comment.char = "", na.strings = character())
  if (ncol(tab) < 2L || names(tab)[1L] != "alignment_master_id" ||
      anyDuplicated(names(tab)) || anyDuplicated(tab[[1L]]))
    stop("Invalid MS-DIAL alignment peak-ID matrix.", call. = FALSE)
  rows <- match(group_ids, tab[[1L]])
  if (anyNA(rows)) stop("Missing mzTab feature in the MS-DIAL peak-ID matrix.", call. = FALSE)
  cells <- as.matrix(tab[rows, -1L, drop = FALSE])
  if (any(!grepl("^-?[0-9]+$", cells)))
    stop("Invalid MS-DIAL source peak ID.", call. = FALSE)
  ix <- which(matrix(as.numeric(cells) >= 0, nrow = nrow(cells), ncol = ncol(cells)), arr.ind = TRUE)
  groups <- rep(NA_character_, nrow(peaks))
  if (!nrow(ix)) return(groups)
  key <- function(sample, id) paste(sample, id, sep = "\t")
  source_keys <- key(peaks$sample, peaks$id)
  at <- match(key(colnames(cells)[ix[, 2L]], cells[ix]), source_keys)
  if (anyDuplicated(source_keys) || anyNA(at) || anyDuplicated(at))
    stop("MS-DIAL alignment membership does not identify unique sample peaks.", call. = FALSE)
  groups[at] <- group_ids[ix[, 1L]]
  groups
}

msdial_alignment <- function(fit, out, msdial, powershell, timeout) {
  exports <- file.path(out, "export")
  mz <- list.files(exports, "\\.mzTab$", full.names = TRUE, ignore.case = TRUE)
  if (length(mz) != 1L) return(fit)
  lines <- readLines(mz, warn = FALSE)
  sml <- lines[startsWith(lines, "SML\t")]
  ids <- sub("^SML\t([^\t]+)\t.*$", "\\1", sml)
  if (any(!grepl("^[0-9]+$", ids)) || anyDuplicated(ids))
    stop("Invalid MS-DIAL mzTab alignment IDs.", call. = FALSE)
  fit$shared <- length(ids)
  if (!length(ids)) {
    fit$alignment_ids <- ids
    return(fit)
  }

  stem <- sample_id(mz)
  file <- file.path(exports, paste0(stem, ".mdpeakid.tsv"))
  if (!file.exists(file)) {
    prefix <- file.path(out, "input", stem)
    if (!file.exists(paste0(prefix, "_PeakProperties.arf"))) return(fit)
    file <- file.path(out, "msdial-peak-ids.tsv")
    run_logged(powershell, c("-NoProfile","-ExecutionPolicy","Bypass","-File",
               adapter_asset("export-msdial-alignment.ps1"), dirname(msdial), paste0(prefix, ".arf"), file),
               out, file.path(out, "alignment-export.log"), timeout)
  }
  fit$peaks$group <- msdial_peak_groups(fit$peaks, ids, file)
  fit$alignment_ids <- ids
  fit
}
