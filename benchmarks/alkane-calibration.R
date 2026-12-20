# Run from the repository root with a reviewed standardPeaks() CSV.
# Usage: Rscript benchmarks/alkane-calibration.R assignments.csv output.png
library(GCMSprime)
args <- commandArgs(TRUE)
d <- read.csv(args[1])
d <- subset(d, use & carbon %in% c(12, 14, 16))
# Assume equal injection volumes and reciprocal dilution labels. Use only
# relative doses, with the most dilute standard set to one.
d$concentration <- 1000 / as.numeric(sub("^alkane_ladder_", "", d$sample))
stopifnot(all(table(d$carbon, d$concentration) == 1), nrow(d) == 9)
cal <- calibrateAmounts(d, injection_volume = 1, curve = "power")
stopifnot(all(cal$curves$df == 1), all(cal$curves$status == "ok"))

# Pointwise confidence limits for the fitted median, on the log scale.
# No extra observation variance is added for a future injection.
response <- function(z, model) {
  dose <- 10^seq(0, 2, length.out = 201)
  X <- cbind(1, log(dose) - model$center)
  fit <- drop(X %*% model$coef)
  se <- model$sigma * sqrt(rowSums((X %*% model$cov) * X))
  half <- qt(.975, model$df) * se
  band <- cbind(fit, fit - half, fit + half)
  check <- predict(lm(log(area) ~ log(concentration), z),
                   data.frame(concentration = dose), interval = "confidence")
  stopifnot(max(abs(band - check)) < 1e-9)
  list(x = log10(dose), y = band / log(10) - 9)
}

draw <- function(res) {
  png(args[2], width = 10, height = 4.9, units = "in", res = res,
      type = "cairo", bg = "white", pointsize = 12)
  on.exit(dev.off())
  ink <- "#102640"
  muted <- "#445A70"
  colours <- c("#007D80", "#285DB6", "#9E4271")
  labels <- c("Dodecane", "Tetradecane", "Hexadecane")
  par(mfrow = c(1, 3), oma = c(3.95, 4.65, .2, .5), mar = c(0, .45, 2.4, .45),
      family = "sans", xaxs = "i", yaxs = "i", mgp = c(2, .5, 0), col.axis = muted, cex.axis = 1.4)
  for (i in seq_along(labels)) {
    carbon <- 10 + 2 * i
    z <- d[d$carbon == carbon, ]
    m <- cal$models[[cal$curves$model[match(paste0("C", carbon), cal$curves$standard)]]]
    p <- response(z, m)
    colour <- colours[i]
    plot.new()
    plot.window(c(-.16, 2.16), c(-.28, 2.65))
    stopifnot(all(p$y > -.28 & p$y < 2.65))
    rect(-.16, -.28, 2.16, 2.65, col = "#F5F8FB", border = NA)
    abline(h = log10(c(1, 3, 10, 30, 100, 300)), v = 0:2, col = "#DFE7EF")
    polygon(c(p$x, rev(p$x)), c(p$y[,2], rev(p$y[,3])),
            col = adjustcolor(colour, .21), border = NA)
    lines(p$x, p$y[,1], col = colour, lwd = 3.5)
    points(log10(z$concentration), log10(z$area) - 9, pch = 21, bg = colour,
           col = "white", cex = 2.2, lwd = 2)
    axis(1, 0:2, c(1, 10, 100), tick = FALSE)
    if (i == 1) {
      at <- c(1, 3, 10, 30, 100, 300)
      axis(2, log10(at), at, las = 1, tick = FALSE)
    }
    mtext(sprintf("%s (C%d)", labels[i], carbon), 3, line = .65, font = 2,
          col = colour, cex = 1.12)
  }
  mtext("Relative concentration", 1, outer = TRUE, line = 2.15, col = ink, cex = 1.1)
  mtext(expression("Peak area (" %*% 10^9 * ")"), 2, outer = TRUE,
        line = 2.5, col = ink, cex = 1.1)
}
draw(240)
