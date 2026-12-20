# Injection metadata belong to runs. Never recycle part of a vector over peaks.
amount_sample <- function(d) {
  if (!is.data.frame(d) || !nrow(d) || anyDuplicated(names(d)))
    stop("Supply a nonempty peak table with distinct column names.")
  id <- if ("sample" %in% names(d)) as.character(d$sample) else as.character(seq_len(nrow(d)))
  if (anyNA(id) || any(!nzchar(trimws(id)))) stop("Missing sample identifier.")
  id
}

amount_values <- function(id, value, field, keys = NULL) {
  if (is.null(keys)) keys <- unique(id)
  if (is.null(value)) stop("Supply ", field, ".")
  if (!is.null(names(value))) {
    if (anyDuplicated(names(value)) || anyNA(names(value)) || any(!nzchar(names(value))) ||
        !all(keys %in% names(value)))
      stop("Name ", field, " uniquely for each sample.")
    return(unname(value[match(id, names(value))]))
  }
  if (length(value) == 1L) return(rep(value, length(id)))
  if (length(value) != length(keys))
    stop("Supply one ", field, " or one per sample, in order of first appearance.")
  value[match(id, keys)]
}

amount_metadata <- function(d, value, field, default = NULL) {
  if (is.null(value) && field %in% names(d)) {
    z <- d[[field]]
    if (anyNA(z) || any(z != z[match(d$sample, d$sample)]))
      stop("Supply one nonmissing ", field, " per sample.")
  } else {
    if (is.null(value)) value <- default
    z <- amount_values(d$sample, value, field, attr(d, "run_ids", exact = TRUE))
  }
  if (field == "batch") {
    z <- as.character(z)
    if (anyNA(z) || any(!nzchar(trimws(z)))) stop("Missing batch identifier.")
  } else if (!is.numeric(z) || any(!is.finite(z) | z <= 0))
    stop(field, " must be finite and positive.")
  z
}

amount_signal <- function(d, area) {
  if (!is.character(area) || length(area) != 1L || !area %in% names(d) ||
      !is.numeric(d[[area]])) stop("Supply the numeric area column used for calibration.")
  z <- d[[area]]
  if (any(!is.na(z) & (!is.finite(z) | z < 0)))
    stop("Peak areas must be nonnegative and finite or NA.")
  z
}

amount_id <- function(x) {
  # Retain chemical punctuation, locants and stereochemical qualifiers.
  tolower(trimws(gsub("[_[:space:]]+", " ", as.character(x))))
}

amount_analyte <- function(d) {
  if ("analyte" %in% names(d)) return(as.character(d$analyte))
  if ("match_name" %in% names(d)) return(as.character(d$match_name))
  if ("compound" %in% names(d) && (is.character(d$compound) || is.factor(d$compound)))
    return(as.character(d$compound))
  rep(NA_character_, nrow(d))
}

amount_standards <- function(d, type, concentration, injection_volume, batch, area) {
  if ("file" %in% names(d) && !"sample" %in% names(d)) d$sample <- as.character(d$file)
  d$sample <- amount_sample(d)
  d$signal <- amount_signal(d, area)
  d$batch <- amount_metadata(d, batch, "batch", "1")
  d$injection_volume <- amount_metadata(d, injection_volume, "injection_volume", 1)
  need_dose <- is.null(concentration) && !"concentration" %in% names(d)
  need_name <- type == "pure" && !any(c("match_name","analyte") %in% names(d)) &&
    all(is.na(amount_analyte(d))) && (need_dose || "file" %in% names(d))
  if (need_dose || need_name) {
    # A reviewed table can contain one row per peak, with only the original
    # filename supplying the nominal concentration and pure compound name.
    files <- if ("file" %in% names(d)) as.character(d$file) else d$sample
    info <- amount_filenames(files)
    if (need_dose) d$concentration <- info$concentration
    if (need_name) d$analyte <- info$analyte
  }
  if (!is.null(concentration))
    d$concentration <- amount_values(d$sample, concentration, "concentration")
  if (!"concentration" %in% names(d) || !is.numeric(d$concentration) ||
      any(!is.finite(d$concentration) | d$concentration < 0))
    stop("Supply known nonnegative concentrations in ug/uL.")
  if (!"use" %in% names(d)) d$use <- TRUE
  if (!is.logical(d$use) || anyNA(d$use)) stop("use must be TRUE or FALSE for each standard.")
  d$injected_ug <- d$concentration * d$injection_volume
  if (any(!is.finite(d$injected_ug))) stop("Non-finite injected mass.")
  d$used <- d$use & !is.na(d$signal) & d$signal > 0 & d$injected_ug > 0
  if (!any(d$used)) stop("No accepted positive standards. Inspect standardPeaks() or supply a reviewed table.")
  if (type == "alkane") {
    if (!is.numeric(d$carbon) || !is.numeric(d$retention_time) ||
        any(d$used & (!is.finite(d$carbon) | d$carbon < 1 | d$carbon != floor(d$carbon) |
                      !is.finite(d$retention_time))))
      stop("Alkane standards need integer carbon numbers and finite retention_time values.")
    d$standard <- paste0("C", d$carbon)
  } else {
    label <- amount_analyte(d)
    if (any(d$used & (is.na(label) | !nzchar(amount_id(label)))))
      stop("Pure standards need an analyte or match_name.")
    d$standard <- label[match(amount_id(label), amount_id(label))]
    if (!"retention_time" %in% names(d)) d$retention_time <- NA_real_
    if (!is.numeric(d$retention_time)) stop("Use numeric retention times in minutes.")
  }
  if (anyDuplicated(d[d$used, c("sample","standard")]))
    stop("Multiple peaks for the same standard in a sample. Resolve assignments first.")
  d
}

amount_calibration <- function(d, type, curve, knots, sd_ratio, batch_effect, area) {
  used <- which(d$used)
  group <- match(d$standard[used], unique(d$standard[used]))
  if (batch_effect == "separate")
    group <- interaction(group, match(d$batch[used], unique(d$batch[used])),
                         drop = TRUE, lex.order = TRUE)
  groups <- split(used, group)
  models <- vector("list", length(groups))
  rows <- vector("list", length(groups))
  d$fitted_area <- d$log_residual <- d$weighted_residual <- d$backfit_ug <- NA_real_
  for (i in seq_along(groups)) {
    idx <- groups[[i]]
    z <- d[idx,,drop = FALSE]
    z$area <- z$signal
    fit <- tryCatch(amount_fit(z, curve, knots, sd_ratio), error = identity)
    ok <- !inherits(fit, "error")
    if (ok) {
      models[[i]] <- fit
      X <- amount_design(fit, log(z$injected_ug), z$batch)
      eta <- drop(X %*% fit$coef)
      if (curve == "proportional") eta <- eta + log(z$injected_ug)
      d$fitted_area[idx] <- exp(eta)
      d$log_residual[idx] <- log(z$area) - eta
      d$weighted_residual[idx] <- d$log_residual[idx] / amount_sd(fit, log(z$injected_ug))
    }
    rows[[i]] <- do.call(rbind, lapply(unique(z$batch), function(b) {
      at <- z$batch == b
      limits <- range(z$injected_ug[at])
      rt <- median(z$retention_time[at], na.rm = TRUE)
      status <- if (!ok) conditionMessage(fit) else if (diff(limits) == 0)
        "need two masses in batch" else "ok"
      data.frame(standard = z$standard[1L], batch = b, retention_time = rt,
                 n = sum(at), levels = length(unique(z$injected_ug[at])),
                 min_ug = limits[1L], max_ug = limits[2L], model = i,
                 sigma = if (ok) fit$sigma else NA_real_,
                 lack_of_fit_p = if (ok) fit$lack_of_fit_p else NA_real_,
                 df = if (ok) fit$df else NA_integer_, status = status)
    }))
  }
  curves <- do.call(rbind, rows)
  rownames(curves) <- NULL
  failed <- curves$status != "ok"
  if (all(failed)) stop("No usable calibration. ", paste(unique(curves$status), collapse = ", "))
  if (any(failed)) warning(sum(failed), " unusable calibration(s). Inspect $curves.", call. = FALSE)
  if (any(!d$used)) warning(sum(!d$used), " standard row(s) excluded. Inspect $standards.", call. = FALSE)
  for (j in which(!failed)) {
    r <- curves[j,]
    take <- which(d$used & d$standard == r$standard & d$batch == r$batch)
    inverse <- amount_inverse(models[[r$model]], r$batch, c(r$min_ug, r$max_ug),
                              d$signal[take], interval = "none", level = NULL, content = NULL)
    d$backfit_ug[take] <- inverse$injected_ug
  }
  structure(list(type = type, area = area, curve = curve, batch_effect = batch_effect,
                 sd_ratio = sd_ratio, curves = curves, standards = d, models = models),
            class = "GCMSamounts")
}

#' Calibrate GC-MS peak areas against injected amounts
#'
#' Fit positive, increasing detector response curves to known external standards.
#' Use [quantify()] to invert them for unknown samples.
#'
#' @param standards A [standardPeaks()] table, a data frame of reviewed peaks
#'   or standard runs accepted by [standardPeaks()]. A table needs a numeric
#'   area column, `concentration` and either `analyte` or both `carbon` and
#'   `retention_time` in minutes. Use `sample` to identify injections. Each
#'   distinct injection must have a unique ID. A `file` column can supply
#'   these IDs. Without either column each row is a separate injection.
#'   A logical `use` column allows manual exclusions.
#' @param type `"alkane"` or `"pure"`. Defaults to alkane for files and for
#'   tables with a carbon column, pure for other tables. For plotting, use
#'   `"curve"` for the response or `"residuals"` to check the error model.
#' @param concentration Standard concentration in micrograms per microlitre.
#'   Overrides the table or filenames. A scalar or one value per run. In a
#'   mixture with unequal concentrations, set the table column per compound.
#'   Without concentrations, a reviewed table uses the filenames in `file`
#'   or `sample`. A `file` column can also supply the pure compound name
#'   when you specify the concentration separately.
#' @param injection_volume Standard injection volume in microlitres. Defaults
#'   to the `injection_volume` column, otherwise 1. Supply a scalar or one value
#'   per run in order of first appearance, optionally named by `sample`.
#' @param batch Acquisition batch or other known stratum, one label per run.
#'   Defaults to the `batch` column or a single batch.
#' @param batch_effect `"shift"` estimates batch-specific multiplicative gains
#'   with a shared curve shape and log error scale for each standard.
#'   `"separate"` fits an independent curve and error scale for each batch.
#' @param curve `"power"` estimates an exponent, `"proportional"` fixes it at
#'   one, and `"segmented"` estimates continuous piecewise powers.
#' @param knots For segmented curves, increasing breakpoints in micrograms
#'   injected, strictly inside the fitted range. The default is its geometric
#'   midpoint. Use `"levels"` for a knot at each interior mass level in a
#'   replicated series. Specify the model before analysing unknowns.
#' @param sd_ratio Prespecified ratio of log-area standard deviations at the
#'   lowest and highest injected masses. The log-scale SD varies linearly
#'   with log mass between those endpoints. The default 1 gives constant
#'   coefficient of variation on the original area scale.
#' @param area Column used in both standards and samples. Defaults to `"area"`
#'   (intensity-scans). Use `"area_min"` for intensity-minutes or supply a
#'   consistent numeric signal column in reviewed tables.
#' @param ... For standard runs, further arguments to [standardPeaks()], for
#'   example `library`, `analyte` or `deco`. For printing, passed to the data
#'   frame print method. For plotting, additional graphical parameters.
#'
#' @details
#' The predictor is the logarithm of the mass injected,
#' \eqn{x = \log(C V)}. Log area is normal about a continuous piecewise linear
#' function of x with a batch intercept. Weighted least squares uses inverse
#' relative log variances. Exponentiating gives the median response. Only
#' increasing curves are inverted. Each batch needs at least two distinct
#' positive injected masses. A fit with zero residual degrees of freedom
#' provides point estimates only.
#'
#' Blanks, missing or zero areas and manually excluded rows remain in
#' `standards` with `used = FALSE`. No constant is added before taking logs.
#' Analyse blanks, interference, saturation and detection limits separately.
#' Account for matrix effects in the design. These intervals assume independent
#' injections with known masses, fixed weights and the chosen curve shape.
#'
#' Where replicate data and residual degrees of freedom permit, `lack_of_fit_p`
#' compares the fitted model with a separate log mean for each batch and mass
#' using a weighted F test. A small value warrants investigation. Check
#' residuals and independent standards before adopting a curve.
#'
#' @return A `GCMSamounts` object. `curves` gives the reference times, mass
#'   ranges, residual SD, residual degrees of freedom and fit status.
#'   `standards` includes the signal, fitted median area, log and weighted
#'   residuals, and in-range back-calculated injected masses. `models` stores
#'   coefficients, log-log slopes and unscaled covariance matrices.
#' @seealso [standardPeaks()], [quantify()]
#' @order 1
#' @examples
#' d <- data.frame(analyte = "limonene", concentration = c(.001,.002,.004,.008),
#'                 area = c(103,197,412,774))
#' fit <- calibrateAmounts(d, injection_volume = 1)
#' fit
#' plot(fit)
#' sample <- data.frame(analyte = "limonene", area = 300)
#' quantify(sample, fit, extraction_volume = 100, injection_volume = 2)
#' @md
#' @export
calibrateAmounts <- function(standards, type = NULL, concentration = NULL,
                             injection_volume = NULL, batch = NULL,
                             batch_effect = c("shift", "separate"),
                             curve = c("power", "proportional", "segmented"),
                             knots = NULL, sd_ratio = 1, area = "area", ...) {
  batch_effect <- match.arg(batch_effect)
  curve <- match.arg(curve)
  if (is.null(type)) type <- if (is.data.frame(standards) &&
      !"carbon" %in% names(standards)) "pure" else "alkane"
  type <- match.arg(type, c("alkane", "pure"))
  if (!is.numeric(sd_ratio) || length(sd_ratio) != 1L || !is.finite(sd_ratio) || sd_ratio <= 0)
    stop("sd_ratio must be a positive finite number.")
  if (!is.null(knots) && (curve != "segmented" || (!identical(knots, "levels") &&
      (!is.numeric(knots) || !length(knots) || any(!is.finite(knots) | knots <= 0) ||
       is.unsorted(knots, strictly = TRUE)))))
    stop("Use increasing positive knots with curve = 'segmented'.")
  if (!is.data.frame(standards)) {
    standards <- standardPeaks(standards, type, concentration = concentration, ...)
    concentration <- NULL
  } else if (...length()) stop("Pass peak selection options to standardPeaks() before fitting a table.")
  d <- amount_standards(standards, type, concentration, injection_volume, batch, area)
  amount_calibration(d, type, curve, knots, sd_ratio, batch_effect, area)
}

#' @rdname calibrateAmounts
#' @method print GCMSamounts
#' @export
print.GCMSamounts <- function(x, ...) {
  cat("External", x$type, "standards,", x$curve, "response,", x$area, "\n")
  cat(sum(x$standards$used), "of", nrow(x$standards), "observations used,",
      length(unique(x$curves$batch)), "batch(es)\n")
  print(x$curves, row.names = FALSE, ...)
  invisible(x)
}
