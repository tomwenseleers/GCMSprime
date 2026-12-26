# Generate publication-quality vector PDF figures and ACS TOC graphic for GCMSprime-paper.
# Run from GCMSprime-paper/:  Rscript generate_figures.R

suppressPackageStartupMessages({
  library(GCMSprime)
  library(logconNMF)
  library(Matrix)
})

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
logconNMF::logconThreads(blas = 1L, openmp = 8L)

pal_main <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
pal_dark <- "#0B1F3A"
pal_grid <- "#E6E9EF"

# ==============================================================================
main <- subset(read.csv("../GCMSbenchmark/inst/benchmarks/results/benchmark.csv"),
               method == "GCMSprime")
stopifnot(nrow(main) == 1L)

# 1. ACS TABLE OF CONTENTS GRAPHIC (EXACT SPEC: 3.25 in x 1.75 in)
# ==============================================================================
cat("=== [1/3] Drawing ACS TOC graphic (3.25 x 1.75 in) ===\n")
cairo_pdf("figures/toc_graphic.pdf", width = 3.25, height = 1.75, pointsize = 7)
par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
plot.new()
plot.window(xlim = c(0, 100), ylim = c(0, 54))

# Subtle clean background panel
rect(0.4, 0.4, 99.6, 53.6, col = "#F9FBFD", border = "#D5DFEA", lwd = 0.8)

# Title strip at top
rect(0.4, 44.5, 99.6, 53.6, col = "#0B1F3A", border = NA)
text(50, 49.1, "GCMSprime    Simultaneous log-concave GC–MS deconvolution",
     col = "#FFFFFF", font = 2, cex = 0.90)

# --- LEFT BOX: Raw co-eluting chromatogram + overloaded acid ---
rect(2.5, 4.5, 31.5, 41.5, col = "#FFFFFF", border = "#CBD5E1", lwd = 0.7)
text(17.0, 38.8, "Raw Co-Eluting CDFs", col = pal_dark, font = 2, cex = 0.78)
# Mini chromatogram axes
segments(5.0, 10.0, 29.5, 10.0, col = "#475569", lwd = 0.6)
segments(5.0, 10.0, 5.0, 34.5, col = "#475569", lwd = 0.6)
text(17.2, 6.8, "Retention time (m/z 30–579)", col = "#475569", cex = 0.62)

tt <- seq(0, 1, length.out = 160)
# Synthetic raw overlapping curves (2 narrow + 1 shark-fin acid + baseline)
bg_s <- 1.5 + 1.8 * tt
p1 <- 15 * exp(-0.5 * ((tt - 0.30) / 0.065)^2)
p2 <- 11 * exp(-0.5 * ((tt - 0.43) / 0.060)^2)
p3 <- ifelse(tt < 0.72, 12 * pmax(0, (tt - 0.14) / 0.58)^0.85,
             12 * exp(-(tt - 0.72) / 0.03))
p4 <- 13 * exp(-0.5 * ((tt - 0.80) / 0.055)^2)
xx_l <- 5.2 + 24.0 * tt
# Draw pale noisy EIC mixture + total ion curve
set.seed(7)
for (w in list(c(0.5, 0.2, 0.4, 0.1), c(0.1, 0.6, 0.3, 0.2), c(0.2, 0.1, 0.6, 0.5))) {
  yy <- bg_s + w[1]*p1 + w[2]*p2 + w[3]*p3 + w[4]*p4 + rnorm(length(tt), 0, 0.35)
  lines(xx_l, 10.0 + pmax(yy, 0) * 0.95, col = "#94A3B8", lwd = 0.55)
}
tot_l <- bg_s + 0.65*p1 + 0.55*p2 + 0.62*p3 + 0.60*p4 + rnorm(length(tt), 0, 0.45)
lines(xx_l, 10.0 + pmax(tot_l, 0) * 0.95, col = "#1E293B", lwd = 1.05)
lines(xx_l, 10.0 + bg_s * 0.95, col = "#D55E00", lwd = 0.75, lty = 2)
text(19.5, 32.5, "Co-elution &\noverloaded acid", col = "#64748B", cex = 0.58, font = 3)

# Arrow 1 -> Center
arrows(32.2, 23.0, 35.6, 23.0, length = 0.05, lwd = 1.4, col = "#0072B2")

# --- CENTER BOX: GCMSprime Engine ---
rect(36.3, 4.5, 63.7, 41.5, col = "#EFF6FB", border = "#0072B2", lwd = 0.9)
text(50.0, 38.4, "Simultaneous Engine", col = "#005A8D", font = 2, cex = 0.78)
# Three stacked clean feature pills
pills <- list(
  list(y1 = 27.8, y2 = 34.8, col = "#FFFFFF", brd = "#0072B2",
       t1 = "Hard Log-Concave NMF", t2 = "Native grids + Jacobians"),
  list(y1 = 18.8, y2 = 25.8, col = "#FFFFFF", brd = "#009E73",
       t1 = "GIC rank selection", t2 = "Overdispersed count loss"),
  list(y1 = 9.8,  y2 = 16.8, col = "#FFFFFF", brd = "#D55E00",
       t1 = "Onset RI & MoNA/NIST", t2 = "Weighted SQLite search")
)
for (pl in pills) {
  rect(38.0, pl$y1, 62.0, pl$y2, col = pl$col, border = pl$brd, lwd = 0.65)
  text(50.0, (pl$y1 + pl$y2)/2 + 1.35, pl$t1, col = pal_dark, font = 2, cex = 0.65)
  text(50.0, (pl$y1 + pl$y2)/2 - 1.45, pl$t2, col = "#475569", cex = 0.57)
}
text(50.0, 6.8, "Out-of-core C++17 / OpenMP", col = "#005A8D", font = 3, cex = 0.60)

# Arrow Center -> Right
arrows(64.4, 23.0, 67.8, 23.0, length = 0.05, lwd = 1.4, col = "#0072B2")

# --- RIGHT BOX: Pure Deconvolved Profiles + Pure EI Spectrum + Headline Badge ---
rect(68.5, 4.5, 97.5, 41.5, col = "#FFFFFF", border = "#CBD5E1", lwd = 0.7)
text(83.0, 38.8, sprintf("Rank %s / %s", format(main$estimated_rank, big.mark = ","),
                           format(main$true_rank, big.mark = ",")), col = pal_dark, font = 2, cex = 0.70)

# Upper mini-panel: cleanly separated colored profiles
segments(70.8, 23.2, 95.3, 23.2, col = "#475569", lwd = 0.6)
xx_r <- 71.0 + 24.0 * tt
lines(xx_r, 23.2 + p1 * 0.76, col = "#0072B2", lwd = 1.15)
lines(xx_r, 23.2 + p2 * 0.76, col = "#009E73", lwd = 1.15)
lines(xx_r, 23.2 + p3 * 0.76, col = "#CC79A7", lwd = 1.35)
lines(xx_r, 23.2 + p4 * 0.76, col = "#E69F00", lwd = 1.15)

# Lower mini-panel: pure stick EI spectrum
segments(70.8, 12.2, 95.3, 12.2, col = "#475569", lwd = 0.6)
mz_pos <- c(72.5, 74.0, 75.8, 77.5, 79.4, 81.2, 83.8, 86.5, 89.2, 92.4, 94.0)
mz_h   <- c(2.6,  6.2,  4.1,  1.8,  5.0,  2.3,  3.6,  1.5,  3.0,  1.2,  2.1)
segments(mz_pos, 12.2, mz_pos, 12.2 + mz_h, col = "#CC79A7", lwd = 1.05)
text(83.0, 20.4, sprintf("Median EI cosine %.7f", main$spectral_cosine), col = "#475569", cex = 0.54)

# Quantitative highlight badge at bottom of right box
rect(70.0, 5.8, 96.0, 10.6, col = "#009E73", border = NA)
text(83.0, 8.2, sprintf("%s TP, %d FP · %.3f%% error",
     format(main$TP, big.mark = ","), main$FP, main$median_area_error_pct),
     col = "#FFFFFF", font = 2, cex = 0.53)
dev.off()
cat("Saved figures/toc_graphic.pdf\n")

# ==============================================================================
# 2. FIGURE 1: Real Experimental GC-MS Deconvolution (gcmsData1 & gcmsData2)
# ==============================================================================
cat("\n=== [2/3] Running gcmsDeco() on real gcmsData1 and gcmsData2 ===\n")
data(gcmsData1)
data(gcmsData2)
tmp_dir <- file.path(tempdir(), "gcmsprime_paper_real")
dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)
cdf1 <- file.path(tmp_dir, "gcmsData1.cdf")
cdf2 <- file.path(tmp_dir, "gcmsData2.cdf")
writeGCMSCDF(gcmsData1, cdf1)
writeGCMSCDF(gcmsData2, cdf2)

t1_el <- system.time(
  fit1 <- gcmsDeco(cdf1, file.path(tmp_dir, "gcmsData1.msp"),
    xlsx_file = file.path(tmp_dir, "gcmsData1.xlsx"),
    nwindows = 1L, precluster = 7L, baseline_df = 1L,
    correlation = "auto", ncores = 8L,
    control = list(initial_relaxed = FALSE, fusion_passes = 0L),
    psf_control = list(kernel_est = convKernel("gaussian", 65L, list(sigma = 9)),
                       maxiter = 0L))
)[["elapsed"]]

t2_el <- system.time(
  fit2 <- gcmsDeco(cdf2, file.path(tmp_dir, "gcmsData2.msp"),
    xlsx_file = file.path(tmp_dir, "gcmsData2.xlsx"),
    nwindows = 1L, precluster = 32L,
    correlation = "auto", ncores = 8L,
    control = list(initial_relaxed = TRUE, fusion_passes = 0L),
    psf_control = list(kernel_est = convKernel("gaussian", 65L, list(sigma = 6)),
                       maxiter = 0L))
)[["elapsed"]]

cat(sprintf("gcmsData1: rank=%d, GIC=%.1f, elapsed=%.2f s\n",
            fit1$model$rank, as.numeric(GIC(fit1)), t1_el))
cat(sprintf("gcmsData2: rank=%d, GIC=%.1f, elapsed=%.2f s\n",
            fit2$model$rank, as.numeric(GIC(fit2)), t2_el))

# Print complete diagnostics for comparison with the installed-package examples.
examples <- read.csv("../GCMSprime/pkgdown/assets/gcms/example-results.csv")
stopifnot(all(examples$compounds == c(fit1$model$rank, fit2$model$rank)),
          max(abs(examples$GIC - c(GIC(fit1), GIC(fit2)))/examples$GIC) < 1e-6)
print(fit1$seconds)
print(fit2$seconds)
t1 <- as.numeric(rownames(gcmsData1))
mz1 <- as.numeric(colnames(gcmsData1))
H1 <- as.matrix(fit1$model$H)
S1 <- as.matrix(coef(fit1$model))
bg1 <- as.matrix(fit1$model$background) %*% as.matrix(fit1$model$alpha)
Y1_corr <- pmax(gcmsData1 - bg1, 0)
C1 <- sweep(H1, 2, apply(S1, 1, max), "*")

t2 <- as.numeric(rownames(gcmsData2))
mz2 <- as.numeric(colnames(gcmsData2))
H2 <- as.matrix(fit2$model$H)
S2 <- as.matrix(coef(fit2$model))
bg2 <- as.matrix(fit2$model$background) %*% as.matrix(fit2$model$alpha)
Y2_corr <- pmax(gcmsData2 - bg2, 0)
C2 <- sweep(H2, 2, apply(S2, 1, max), "*")

widths2 <- apply(H2, 2, function(h) {
  pos <- which(h > 0.01 * max(h))
  if (length(pos) < 2L) return(0)
  t2[max(pos)] - t2[min(pos)]
})
acid_idx <- which.max(widths2)
# Record the exact components displayed, and define the width used in the text.
inside <- which(H2[, acid_idx] > 0.01 * max(H2[, acid_idx]))
apices <- apply(H2, 2, which.max)
shown <- data.frame(
  dataset = c("gcmsData1", "gcmsData2"),
  fitted_rank = c(nrow(S1), nrow(S2)),
  displayed_component = c(4L, acid_idx),
  nonzero_ions = c(sum(S1[4L, ] > 0), sum(S2[acid_idx, ] > 0)),
  apex_min = c(t1[which.max(H1[, 4L])], t2[apices[acid_idx]]),
  width_at_one_percent_min = c(NA_real_, widths2[acid_idx]),
  other_apices_in_interval = c(NA_integer_, sum(apices %in% inside) - 1L)
)
write.csv(shown, "data/gcms-components.csv", row.names = FALSE)
cat(sprintf("gcmsData2 acid: #%d, width=%.2f min, apex=%.2f min, n_ions=%d\n",
            acid_idx, widths2[acid_idx], t2[which.max(H2[, acid_idx])], sum(S2[acid_idx, ] > 0)))

cairo_pdf("figures/fig_real_gcms.pdf", width = 6.9, height = 4.65, pointsize = 8.5)
layout(matrix(c(1, 2, 1, 3, 4, 4), nrow = 3, byrow = TRUE),
       widths = c(1.38, 1.0), heights = c(0.95, 0.95, 1.50))

# Panel (A): Cuticular hydrocarbons (gcmsData1)
par(mar = c(3.1, 4.3, 1.8, 0.6), mgp = c(2.0, 0.55, 0), tcl = -0.25, las = 1)
ymax1 <- max(sqrt(Y1_corr), sqrt(C1)) * 1.15
plot(t1, rep(0, length(t1)), type = "n", ylim = c(0, ymax1),
     xlab = "Retention time (min)", ylab = "", axes = FALSE,
     main = sprintf("(A) Cuticular hydrocarbons (119 scans, 670 ions, rank %d)", fit1$model$rank),
     cex.main = 0.94, font.main = 2)
axis(1)
yt1 <- c(0, 2e5, 4e5, 6e5, 8e5, 1e6)
axis(2, at = sqrt(yt1), labels = c("0", "0.2M", "0.4M", "0.6M", "0.8M", "1.0M"))
mtext("Base-peak intensity (sqrt scale)", side = 2, line = 3.1, las = 0, cex = 0.84)
abline(h = sqrt(yt1), col = pal_grid, lwd = 0.6)
box(col = "#333333", lwd = 0.7)
top_ions1 <- order(apply(Y1_corr, 2, max), decreasing = TRUE)[seq_len(min(90, ncol(Y1_corr)))]
for (j in top_ions1) {
  lines(t1, sqrt(Y1_corr[, j]), col = adjustcolor("#7B8494", alpha.f = 0.20), lwd = 0.45)
}
x_n1 <- c(0, 0, 0, 0.009, 0, 0)
y_n1 <- c(0.055, 0.055, 0.055, -0.075, 0.055, 0.055)
for (k in seq_len(ncol(C1))) {
  lines(t1, sqrt(C1[, k]), col = pal_main[k], lwd = 1.65)
  ipk <- which.max(C1[, k])
  text(t1[ipk] + x_n1[k], sqrt(C1[ipk, k]) + y_n1[k] * ymax1,
       labels = as.character(k), col = pal_main[k], font = 2, cex = 0.86)
}

# Panels (B) & (C): Diagnostic EI spectrum of co-eluting hydrocarbon (#4) and broadest beer peak
plot_ei <- function(mz, spec, col_s, title_s, xlim_s) {
  par(mar = c(2.6, 3.2, 1.5, 0.5), mgp = c(1.7, 0.45, 0), tcl = -0.22, las = 1)
  sp <- 100 * spec / max(spec)
  keep <- sp > 0.35
  plot(mz[keep], sp[keep], type = "h", col = col_s, lwd = 1.05,
       xlim = xlim_s, ylim = c(0, 114),
       xlab = "m/z", ylab = "Rel. int. (%)",
       main = title_s, cex.main = 0.84, font.main = 2, cex.lab = 0.84, cex.axis = 0.80)
  abline(h = c(0, 50, 100), col = pal_grid, lwd = 0.5)
  lines(mz[keep], sp[keep], type = "h", col = col_s, lwd = 1.05)
  box(col = "#333333", lwd = 0.6)
}
plot_ei(mz1, S1[4, ], pal_main[4],
        sprintf("(B) Hydrocarbon #4 (%.3f min, %d ions)", t1[which.max(H1[, 4])], sum(S1[4, ] > 0)),
        c(40, 660))
plot_ei(mz2, S2[acid_idx, ], "#B81D7A",
        sprintf("(C) Beer shark-fin acid #%d (%.2f min, %d ions)", acid_idx, t2[which.max(H2[, acid_idx])], sum(S2[acid_idx, ] > 0)),
        c(35, 300))

# Panel (D): Beer-headspace volatiles (gcmsData2)
par(mar = c(3.2, 4.3, 1.9, 0.6), mgp = c(2.0, 0.55, 0), tcl = -0.25, las = 1)
ymax2 <- max(sqrt(C2), sqrt(Y2_corr)) * 1.18
plot(t2, rep(0, length(t2)), type = "n", ylim = c(0, ymax2), xlim = c(19.0, 25.0),
     xlab = "Retention time (min)", ylab = "", axes = FALSE,
     main = sprintf("(D) Beer-headspace volatiles (1,764 scans, 518 ions, rank %d)", fit2$model$rank),
     cex.main = 0.94, font.main = 2)
axis(1, at = seq(19, 25, by = 1))
yt2 <- c(0, 2.5e7, 1e8, 2.2e8, 3.5e8)
yt2_lbl <- c("0", "25M", "100M", "220M", "350M")
keep_yt2 <- sqrt(yt2) <= ymax2 * 1.02
axis(2, at = sqrt(yt2[keep_yt2]), labels = yt2_lbl[keep_yt2])
mtext("Base-peak intensity (sqrt scale)", side = 2, line = 3.1, las = 0, cex = 0.84)
abline(h = sqrt(yt2[keep_yt2]), col = pal_grid, lwd = 0.6)
box(col = "#333333", lwd = 0.7)
top_ions2 <- order(apply(Y2_corr, 2, max), decreasing = TRUE)[seq_len(min(60, ncol(Y2_corr)))]
for (j in top_ions2) {
  lines(t2, sqrt(Y2_corr[, j]), col = adjustcolor("#7B8494", alpha.f = 0.18), lwd = 0.4)
}
cols2 <- rep(c("#0072B2", "#009E73", "#D55E00", "#56B4E9", "#E69F00", "#6A4C93"),
             length.out = ncol(C2))
for (k in seq_len(ncol(C2))) {
  if (k == acid_idx) next
  lines(t2, sqrt(C2[, k]), col = cols2[k], lwd = 1.0)
}
lines(t2, sqrt(C2[, acid_idx]), col = "#B81D7A", lwd = 2.0)

peak_h2 <- apply(C2, 2, max)
peak_t2 <- t2[apply(C2, 2, which.max)]
ord_top <- order(peak_h2, decreasing = TRUE)
label_idx <- unique(c(acid_idx, ord_top[1:4]))
label_idx <- label_idx[!(label_idx %in% c(11L, 27L))]
for (k in label_idx) {
  col_lbl <- if (k == acid_idx) "#B81D7A" else cols2[k]
  y_off <- if (k == acid_idx) 0.085 * ymax2 else 0.065 * ymax2
  lbl <- if (k == acid_idx) sprintf("#%d (overloaded acid, %.1f min wide)", k, widths2[k]) else paste0("#", k)
  adj_x <- if (k == acid_idx) 0.82 else 0.5
  text(peak_t2[k], sqrt(peak_h2[k]) + y_off, labels = lbl,
       col = col_lbl, font = 2, cex = 0.76, adj = c(adj_x, 0.5))
}
dev.off()
cat("Saved figures/fig_real_gcms.pdf\n")

# ==============================================================================
# 3. FIGURE 6: Sensitivity by Abundance Quartile + MoNA Library Search Benchmark
# ==============================================================================
cat("\n=== [3/3] Plotting Sensitivity by Quartile & MoNA Library Search ===\n")
sens <- read.csv("data/sensitivity-by-area.csv", stringsAsFactors = FALSE)
tim <- read.csv("data/library_search_weighted_timing.csv")
acc <- subset(read.csv("data/library_search_weighted_accuracy.csv"),
              cohort == "validation")
stopifnot(all(tim$queries == 500L), all(acc$queries == 250L))

cairo_pdf("figures/fig_sensitivity_and_mona.pdf", width = 6.9, height = 3.15, pointsize = 8.5)
layout(matrix(c(1, 2), nrow = 1), widths = c(1.05, 1.0))

# Panel (A): Sensitivity across true peak abundance quartiles
par(mar = c(3.5, 3.8, 2.0, 0.6), mgp = c(2.1, 0.5, 0), tcl = -0.25, las = 1)
q_ord <- c("Smallest", "Lower-middle", "Upper-middle", "Largest")
q_lbl <- c("Q1\n(Smallest)", "Q2\n(Low-mid)", "Q3\n(Up-mid)", "Q4\n(Largest)")
meth_show <- c("GCMSprime", "AMDIS", "alsace", "MS-DIAL", "mzmine", "MSHub", "eRah", "xcms+CAMERA")
meth_lbl  <- c("GCMSprime", "AMDIS", "alsace", "MS-DIAL", "mzmine", "MSHub", "eRah", "xcms+CAMERA")
meth_col  <- c("#B8261E", "#0072B2", "#475569", "#A6761D", "#009E73", "#CC79A7", "#1B9E77", "#7570B3")
meth_pch  <- c(19, 17, 15, 18, 16, 4, 2, 1)

plot(NA, xlim = c(0.85, 4.15), ylim = c(min(74, 100*min(sens$sensitivity[sens$method %in% meth_show])-3), 102),
     xaxt = "n", xlab = "", ylab = "Occurrence sensitivity (%)",
     main = "(A) Sensitivity by peak-area quartile",
     cex.main = 0.90, font.main = 2)
axis(1, at = 1:4, labels = q_lbl, padj = 0.4, cex.axis = 0.78)
abline(h = seq(75, 100, by = 5), col = pal_grid, lwd = 0.55)
abline(v = 1:4, col = pal_grid, lwd = 0.45)

for (i in rev(seq_along(meth_show))) {
  sub <- sens[sens$method == meth_show[i], ]
  sub <- sub[match(q_ord, sub$quartile), ]
  lw <- if (meth_show[i] == "GCMSprime") 2.3 else 1.25
  lines(1:4, 100 * sub$sensitivity, col = meth_col[i], lwd = lw)
  points(1:4, 100 * sub$sensitivity, col = meth_col[i], pch = meth_pch[i],
         cex = if (meth_show[i] == "GCMSprime") 0.95 else 0.75)
}
legend("bottomright", bty = "n", cex = 0.68, ncol = 2,
       legend = meth_lbl, col = meth_col, pch = meth_pch,
       lwd = c(2.2, rep(1.2, 7)), seg.len = 1.6)
box(col = "#333333", lwd = 0.7)

# Panel (B): MoNA 19,066-spectrum EI library search (top-1 & top-5 validation accuracy + timing)
par(mar = c(3.5, 3.6, 2.0, 0.6), mgp = c(2.1, 0.5, 0), tcl = -0.25, las = 1)
# Use one member of each metric pair with identical rankings. The runtimes
# belong to the eight-thread 500-query task. Accuracy uses held-out records.
methods <- c("stein_scott", "jensen_shannon", "hellinger", "cosine")
seconds <- tim$seconds[match(methods, tim$method)]
m_names <- sprintf("%s\n%.2f s", c("Stein–Scott", "JS", "Hellinger", "Cosine"), seconds)
scores <- function(field) {
  result <- vapply(methods, function(m) {
    d <- subset(acc, method == m)
    100 * d[[field]][match(c("none", "idf", "idf_squared"), d$weight)]
  }, numeric(3))
  stopifnot(all(is.finite(result)))
  result
}
top1_mat <- scores("top1")
top5_mat <- scores("top5")
cols_w <- c("#0072B2", "#009E73", "#E69F00")
bp <- barplot(top5_mat, beside = TRUE, ylim = c(0, 101),
              col = adjustcolor(cols_w, alpha.f = 0.35), border = cols_w, lwd = 0.9,
              names.arg = m_names, cex.names = 0.72,
              ylab = "Validation retrieval accuracy (%)",
              main = "(B) MoNA retrieval on 250 validation queries",
              cex.main = 0.90, font.main = 2)
abline(h = seq(0, 80, by = 20), col = pal_grid, lwd = 0.5)
# Overlay top-5 translucent bars and solid top-1 bars cleanly
barplot(top5_mat, beside = TRUE, add = TRUE, axes = FALSE, axisnames = FALSE,
        col = adjustcolor(cols_w, alpha.f = 0.32), border = cols_w, lwd = 0.9)
barplot(top1_mat, beside = TRUE, add = TRUE, axes = FALSE, axisnames = FALSE,
        col = cols_w, border = NA)

i <- which.max(top1_mat)
j <- which.max(top5_mat)
text(bp[i], top1_mat[i] - 4.5, sprintf("%.1f", top1_mat[i]),
     col = "white", font = 2, cex = .61)
text(bp[j], top5_mat[j] + 3.2, sprintf("%.1f", top5_mat[j]),
     col = pal_dark, font = 2, cex = .65)

legend("topright", bty = "n", cex = 0.68, ncol = 2,
       legend = c("Uniform", "IDF", "IDF²", "Solid = Top-1", "Light = Top-5"),
       fill = c(cols_w, "#475569", adjustcolor("#475569", 0.30)),
       border = c(cols_w, NA, "#475569"))
box(col = "#333333", lwd = 0.7)
dev.off()
cat("Saved figures/fig_sensitivity_and_mona.pdf\n")
