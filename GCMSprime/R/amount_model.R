# In log mass, each segment of a power curve is a straight line. The design
# has one intercept per batch. A proportional response fixes the slope at 1.
amount_design <- function(model, x, batch) {
  B <- outer(batch, model$batches, "==") * 1
  colnames(B) <- model$batches
  if (model$curve == "proportional") return(B)
  X <- cbind(B, slope = x - model$center)
  if (length(model$knots)) {
    hinge <- pmax(outer(x, model$knots, "-"), 0)
    colnames(hinge) <- paste0("change", seq_along(model$knots))
    X <- cbind(X, hinge)
  }
  X
}

# Standard deviations on the log scale, expressed relative to the high end.
amount_sd <- function(model, x) {
  1 + (model$sd_ratio - 1) * (model$range[2L] - x) / diff(model$range)
}

amount_fit <- function(d, curve, knots, sd_ratio) {
  x <- log(d$injected_ug)
  limits <- range(x)
  if (diff(limits) <= 0) stop("need at least two injected masses")
  if (curve == "segmented") {
    if (identical(knots, "levels")) {
      levels <- sort(unique(x))
      knots <- levels[-c(1L, length(levels))]
    } else knots <- if (is.null(knots)) mean(limits) else log(knots)
    if (any(knots <= limits[1L] | knots >= limits[2L]))
      stop("knots must be inside the calibration range")
  }
  model <- list(curve = curve, batches = unique(d$batch), center = mean(limits),
                range = limits, knots = knots, sd_ratio = sd_ratio)
  X <- amount_design(model, x, d$batch)
  y <- log(d$area)
  if (curve == "proportional") y <- y - x
  if (qr(X)$rank < ncol(X)) stop("rank-deficient calibration design")
  # For fixed relative SDs the weighted fit has an exact t pivot.
  fit <- lm.wfit(X, y, w = 1 / amount_sd(model, x)^2)
  p <- ncol(X)
  if (fit$rank < p) stop("rank-deficient weighted design")
  model$coef <- fit$coefficients
  model$df <- fit$df.residual
  rss <- sum(fit$weights * fit$residuals^2)
  model$sigma <- if (model$df) sqrt(rss / model$df) else NA_real_
  # A saturated batch-by-mass model separates replicate error from curvature
  # and batch-by-dose interaction missed by the chosen response function.
  cell <- interaction(match(x, unique(x)), match(d$batch, model$batches), drop = TRUE)
  pure_df <- nrow(d) - nlevels(cell)
  lack_df <- nlevels(cell) - p
  model$lack_of_fit_p <- NA_real_
  if (pure_df > 0L && lack_df > 0L) {
    pure <- sum(fit$weights * (y - ave(y, cell))^2)
    if (pure > 0)
      model$lack_of_fit_p <- pf(max(0, rss - pure) / lack_df / (pure / pure_df),
                               lack_df, pure_df, lower.tail = FALSE)
  }
  pivot <- order(fit$qr$pivot)
  model$cov <- chol2inv(qr.R(fit$qr))[pivot, pivot, drop = FALSE]
  slopes <- if (curve == "proportional") 1 else
    cumsum(model$coef[seq.int(length(model$batches) + 1L, p)])
  if (any(slopes <= sqrt(.Machine$double.eps))) stop("non-increasing fitted response")
  model$slopes <- unname(slopes)
  model
}

# Within each segment both the fitted value and the design vector interpolate
# linearly. Project only the vertices, even for thousands of unknown peaks.
amount_vertices <- function(model, batch, limits) {
  x <- sort(unique(c(limits, model$knots[model$knots > limits[1L] &
                                         model$knots < limits[2L]])))
  X <- amount_design(model, x, rep(batch, length(x)))
  eta <- drop(X %*% model$coef)
  if (model$curve == "proportional") eta <- eta + x
  list(x = x, eta = eta, sd = amount_sd(model, x),
       cov = X %*% model$cov %*% t(X))
}

# Normal regression tolerance factor. Conditional on the standardised error Z
# in the fitted centre, the squared radius for the desired population content
# is a noncentral chi-square quantile. The integrand decreases with |Z|. Use
# right endpoints and omit a tail of probability (1-level)/1000 so that the
# computed confidence is a lower bound, even with finite quadrature.
amount_tolerance <- function(r, df, level, content) {
  z <- seq(0, qnorm((1-level)/2000, lower.tail = FALSE), length.out = 257L)
  prob <- diff(2 * pnorm(z))
  radius2 <- qchisq(content, df = 1, ncp = r * z[-1L]^2)
  confidence <- function(k)
    sum(prob * pchisq(df * radius2 / k^2, df, lower.tail = FALSE)) - level
  uniroot(confidence, c(0, 2), extendInt = "upX", tol = 1e-9)$root
}

amount_width <- function(model, interval, level, content, vertices = NULL) {
  alpha <- 1 - level
  s <- model$sigma
  df <- model$df
  if (interval == "tolerance") {
    # X(x) / sd(x) is a convex combination of the two scaled endpoint
    # vectors on each segment. Maximum relative leverage occurs at a vertex.
    r <- max(diag(vertices$cov) / vertices$sd^2)
    k <- s * amount_tolerance(r, df, level, content)
    return(function(h, sd) k * sd)
  }
  k <- s * qt(alpha / 2, df, lower.tail = FALSE)
  function(h, sd) k * sqrt(pmax(h, 0) + sd^2)
}

# Invert the band as a set. On a segment the half-width is convex (a norm
# of an affine vector, possibly plus a linear term). On either side of the
# point inverse, rejection is a convex sublevel set. Locate its inner
# boundary only if an endpoint is rejected. Return the hull if disconnected.
amount_bounds <- function(v, y, width) {
  lower <- rep(Inf, length(y))
  upper <- -lower
  for (j in seq_len(length(v$x) - 1L)) {
    k <- j + 1L
    a <- v$eta[j]
    b <- v$eta[k] - a
    accepted <- function(t) {
      h <- (1-t)^2 * v$cov[j,j] + 2*t*(1-t) * v$cov[j,k] + t^2 * v$cov[k,k]
      abs(y - (a + t*b)) <= width(h, (1-t)*v$sd[j] + t*v$sd[k])
    }
    left <- accepted(0)
    right <- accepted(1)
    crosses <- y >= a & y <= a + b
    keep <- left | right | crosses
    if (!any(keep)) next
    anchor <- ifelse(crosses, (y - a) / b, as.numeric(right))
    edge <- function(t, ok) {
      good <- anchor
      bad <- t
      if (any(keep & !ok)) {
        for (i in seq_len(45L)) {
          mid <- (good + bad) / 2
          inside <- accepted(mid)
          good[inside] <- mid[inside]
          bad <- ifelse(inside, bad, mid)
        }
      }
      good[ok] <- t
      v$x[j] + good * (v$x[k] - v$x[j])
    }
    lower[keep] <- pmin(lower, edge(0, left))[keep]
    upper[keep] <- pmax(upper, edge(1, right))[keep]
  }
  lower[!is.finite(lower)] <- NA_real_
  upper[!is.finite(upper)] <- NA_real_
  cbind(lower, upper)
}

amount_inverse <- function(model, batch, limits, area, interval, level, content) {
  v <- amount_vertices(model, batch, log(limits))
  y <- log(area)
  # Accept a numerical round trip at either endpoint.
  for (e in range(v$eta)) y[abs(y - e) <= 1e-12] <- e
  mass <- exp(approx(v$eta, v$x, xout = y)$y)
  status <- ifelse(y < min(v$eta), "below_range",
                   ifelse(y > max(v$eta), "above_range", "ok"))
  bounds <- matrix(NA_real_, length(y), 2L)
  if (interval != "none" && model$df > 0) {
    width <- amount_width(model, interval, level, content, v)
    bounds <- exp(amount_bounds(v, y, width))
  }
  limited <- !is.na(bounds[,1L]) & (bounds[,1L] <= limits[1L] * (1 + 1e-12) |
                                     bounds[,2L] >= limits[2L] * (1 - 1e-12))
  data.frame(injected_ug = mass, lower = bounds[,1L], upper = bounds[,2L],
             range_limited = limited, status = status)
}
