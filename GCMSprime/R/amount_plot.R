#' @rdname calibrateAmounts
#' @method plot GCMSamounts
#' @order 2
#' @param x An external calibration returned by [calibrateAmounts()].
#' @param standard One reference label from `x$curves$standard`, e.g. `"C18"`.
#'   Defaults to the first usable reference.
#' @param level Pointwise prediction level for one standard injection in the
#'   response plot. Use `type = "residuals"` to inspect weighted log residuals.
#' @md
#' @export
plot.GCMSamounts <- function(x, standard = NULL, type = c("curve", "residuals"),
                             level = 0.95, ...) {
  type <- match.arg(type)
  curves <- x$curves[x$curves$status == "ok",,drop = FALSE]
  if (is.null(standard)) standard <- curves$standard[1L]
  if (length(standard) != 1L || !standard %in% curves$standard)
    stop("Choose one fitted standard from x$curves$standard.")
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1)
    stop("level must be strictly between 0 and 1.")
  curves <- curves[curves$standard == standard,,drop = FALSE]
  d <- x$standards
  d <- d[d$used & d$standard == standard & d$batch %in% curves$batch,,drop = FALSE]
  colours <- if (nrow(curves) == 1L) "#087E83" else hcl.colors(nrow(curves), "Dark 3")
  col <- colours[match(d$batch, curves$batch)]
  label <- expression("Injected mass ("*mu*"g)")
  if (type == "residuals") {
    plot(d$injected_ug, d$weighted_residual, log = "x", main = standard, xlab = label,
         ylab = "Weighted log residual", pch = 19, col = col, ...)
    abline(h = 0, lty = 2, col = "grey50")
  } else {
    grid <- lapply(seq_len(nrow(curves)), function(i) {
      r <- curves[i,]
      model <- x$models[[r$model]]
      u <- seq(log(r$min_ug), log(r$max_ug), length.out = 201L)
      X <- amount_design(model, u, rep(r$batch, length(u)))
      eta <- drop(X %*% model$coef)
      if (model$curve == "proportional") eta <- eta + u
      half <- 0
      if (model$df) {
        width <- amount_width(model, "confidence", level, NULL)
        half <- width(rowSums((X %*% model$cov) * X), amount_sd(model, u))
      }
      data.frame(x = exp(u), y = exp(eta), lo = exp(eta - half), hi = exp(eta + half))
    })
    lim <- range(d$signal, unlist(lapply(grid, function(z) c(z$lo, z$hi))))
    plot(d$injected_ug, d$signal, type = "n", log = "xy", main = standard, xlab = label,
         ylab = "Peak area", ylim = lim, ...)
    for (i in seq_along(grid)) {
      z <- grid[[i]]
      polygon(c(z$x, rev(z$x)), c(z$lo, rev(z$hi)),
              col = adjustcolor(colours[i], alpha.f = .13), border = NA)
      lines(z$x, z$y, col = colours[i], lwd = 2)
    }
    points(d$injected_ug, d$signal, pch = 21, bg = col, col = "white", cex = 1.15)
  }
  if (nrow(curves) > 1L)
    legend("topleft", legend = curves$batch, col = colours, pch = 19, bty = "n")
  invisible(x)
}
