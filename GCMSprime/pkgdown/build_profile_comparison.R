# From the repository root run Rscript GCMSprime/pkgdown/build_profile_comparison.R
# Use the same targets as the eight-program comparison, selected by simulated area.
src <- "GCMSbenchmark/inst/benchmarks/results"
profiles <- readRDS(file.path(src, "profiles.rds"))
targets <- read.csv(file.path(src, "profile-targets.csv"))
quality <- subset(read.csv(file.path(src, "profile-quality.csv")), method == "GCMSprime")
colours <- c("#40519E", "#3273AE", "#00879B", "#009977",
             "#94A134", "#DB931C", "#E26132", "#BE3057")
ink <- "#132D45"
muted <- "#435E74"

panel <- function(kind, label, lim, ticks, top, ystep) {
  id <- targets$truth_id[targets$kind == kind]
  d <- profiles[profiles$truth_id == id & profiles$true_area > 0, ]
  samples <- unique(d$sample[order(d$true_area)])
  stat <- quality[quality$kind == kind, ]
  stopifnot(length(samples) == 8L, stat$recovered == 8L)
  plot.new()
  plot.window(lim, c(0, top), xaxs = "i", yaxs = "i")
  yt <- seq(0, top, ystep)
  abline(h = yt, v = ticks, col = "#DFE9EE", lwd = 1.4)
  axis(1, at = ticks, tck = 0, line = 0, col = NA, col.axis = muted)
  axis(2, at = yt, labels = format(yt, big.mark = ",", trim = TRUE),
       tck = 0, line = 0, col = NA, col.axis = muted)
  mtext(label, 3, line = 2.15, font = 2, cex = 1.24, adj = 0, col = ink)
  mtext(sprintf("Mean profile cosine %.6f", stat$mean_profile_cosine),
        3, line = 0.6, cex = 0.88, adj = 0, col = muted)
  mtext("Retention index", 1, line = 2.16, cex = 0.95, col = ink)
  for (i in seq_along(samples)) {
    a <- d[d$sample == samples[i], ]
    fit <- subset(a, method == "GCMSprime" & reciprocal)
    truth <- subset(a, method == "Ground truth")
    stopifnot(nrow(fit) > 0, nrow(truth) > 0)
    lines(fit$ri, fit$intensity / 1e6, col = colours[i], lwd = 3.8)
    # Thin the symbols only. Include the simulated apex in every injection.
    h <- truth$intensity
    j <- which(h > max(h) * .012)
    j <- union(j[seq(1L, length(j), by = 4L)], which.max(h))
    points(truth$ri[j], h[j] / 1e6, col = colours[i], bg = "white",
           pch = 21, lwd = 2.3, cex = .76)
  }
}

draw <- function() {
  png("GCMSprime/pkgdown/assets/peak-recovery.png", width = 1860, height = 838,
      res = 175, pointsize = 12, type = "cairo", bg = "white")
  on.exit(dev.off())
  par(mfrow = c(1,2), mar = c(3.55,3.8,4,0.95), oma = c(0,1.8,0,0),
      las = 1, mgp = c(2.5,.58,0), cex.axis = .9, family = "sans")
  panel("Regular", "Regular peak", c(838.8,849.2), seq(840,848,2), 1650, 400)
  panel("Acid", "Shark-fin acid peak", c(1174.6,1185.4), seq(1176,1184,2), 280, 50)
  mtext("Total-ion intensity (millions)", 2, outer = TRUE,
        line = .16, las = 0, cex = .94, col = ink)
}
draw()
