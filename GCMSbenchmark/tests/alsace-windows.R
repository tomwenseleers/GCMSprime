recipe <- system.file("benchmarks", "alsace-windows.R", package="GCMSbenchmark", mustWork=TRUE)
source(recipe, local=TRUE)

plan <- data.frame(start=c(1, 76), end=c(150, 225))
groups <- data.frame(group_id=c("A", "X", "B"), window=c(1, 1, 2),
  consensus_scan=c(70, 71, 160), aligned_rt=c(.7, .71, 1.6))
spectra <- lapply(list(c(9, 1), c(0, 10), c(10, 1)), function(v) cbind(ion=40:41, intensity=v))
peaks <- data.frame(group_id=c("A", "B", "A", "B", "X", "B"), window=c(1, 2, 1, 2, 1, 2),
  sample=c("s1", "s1", "s2", "s2", "s1", "s3"), id=as.character(1:6),
  scan=c(80, 190, 122, 123, 80, 162), FWHM=6, height=c(10, 20, 50, 20, 40, 30))
peaks$rt <- peaks$scan / 100
merged <- merge_window_groups(groups, peaks, spectra, plan)
stopifnot(identical(merged$groups$group_id, c("A", "X")),
          identical(merged$peaks$id, c("2", "4", "5", "6")),
          identical(merged$peaks$source_group, c("B", "B", "X", "B")),
          identical(merged$peaks$group_id, c("A", "A", "X", "A")),
          all(merged$groups$n_samples==c(3, 1)))

# Unrelated spectra remain separate, including in a single-window fit.
one <- groups$window==1L
unmerged <- merge_window_groups(groups[one, ], peaks[peaks$window==1L, ], spectra[one], plan[1L, ])
stopifnot(identical(unmerged$peaks$group_id, unmerged$peaks$source_group), all(is.na(unmerged$groups$partner_group)))

if (requireNamespace("ALS", quietly=TRUE)) {
  h <- c(1, 3, 7, 9, 2, 1, 4, 7, 3, 1)
  s <- c(1, 2, 4)
  fit <- unimodal_als(list(outer(h, s), outer(rev(h), s)), matrix(s), 10L)
  stopifnot(all(vapply(fit$CList, function(c) ncol(c)==1L && max(c)>0 &&
    shape_violation(c[, 1L]) < 1e-8, TRUE)))
}
