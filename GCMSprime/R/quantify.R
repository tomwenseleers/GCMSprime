amount_references <- function(d, calibration) {
  curves <- calibration$curves
  idx <- rep(NA_integer_, nrow(d))
  outside <- rep(FALSE, nrow(d))
  for (b in unique(d$batch)) {
    rows <- which(d$batch == b)
    refs <- which(curves$batch == b)
    if (!length(refs)) next
    if (calibration$type == "pure") {
      idx[rows] <- refs[match(amount_id(amount_analyte(d)[rows]),
                              amount_id(curves$standard[refs]))]
    } else {
      if (!is.numeric(d$retention_time)) stop("Supply sample retention_time in minutes.")
      refs <- refs[order(curves$retention_time[refs])]
      rt <- curves$retention_time[refs]
      if (anyDuplicated(rt)) stop("Indistinguishable alkane retention times in batch ", b, ".")
      if (is.unsorted(as.numeric(sub("^C", "", curves$standard[refs]))))
        stop("Alkane retention times do not increase with carbon number in batch ", b, ".")
      time <- d$retention_time[rows]
      time[!is.finite(time)] <- NA_real_
      # Ties go to the earlier alkane. Keep the end reference beyond the ladder.
      mid <- head(rt, -1L) + diff(rt) / 2
      idx[rows] <- refs[1L + findInterval(time, mid, left.open = TRUE)]
      outside[rows] <- time < min(rt) | time > max(rt)
    }
  }
  list(index = idx, outside = outside)
}

amount_factors <- function(d, factors, type) {
  if (is.null(factors)) return(rep(1, nrow(d)))
  if (type == "pure") stop("Response factors apply only to alkane calibration.")
  if (!is.numeric(factors) || !length(factors) || any(!is.finite(factors) | factors <= 0))
    stop("Supply finite positive response factors.")
  if (is.null(names(factors)) && length(factors) == 1L) return(rep(factors, nrow(d)))
  key <- amount_id(names(factors))
  if (!length(key) || anyNA(key) || any(!nzchar(key)) || anyDuplicated(key))
    stop("Name each response factor by a unique analyte.")
  out <- unname(factors[match(amount_id(amount_analyte(d)), key)])
  if (".default" %in% key) out[is.na(out)] <- factors[match(".default", key)]
  out
}

#' Estimate compound amounts in the original extract
#'
#' Convert fitted peak areas to micrograms using [calibrateAmounts()]. Pure
#' standards use the compound identity. Alkane estimates are semi-quantitative
#' and use the nearest eluting linear alkane in the sample's batch.
#'
#' @param x A [gcmsDeco()] fit, a list of fits, a [GCMSbatch] result or a data
#'   frame with a signal column matching the calibration. For alkane estimates
#'   include `retention_time` in minutes. For pure compounds or named response
#'   factors provide `analyte`, `match_name` or a character `compound` column,
#'   in that order of precedence. Only use reviewed identifications.
#' @param calibration An external calibration from [calibrateAmounts()].
#' @param extraction_volume Total volume of each original extract in microlitres.
#'   Required unless supplied in the `extraction_volume` column.
#' @param injection_volume Injected sample volume in microlitres, defaulting to
#'   the `injection_volume` column or 1. Both volumes can be scalars, vectors
#'   in sample order or vectors named by sample ID. For tables use the order of
#'   first appearance of `sample`, or one value per row if `sample` is absent.
#' @param response_factors For alkane calibration, the ratio of analyte area to
#'   reference area at equal injected mass. Supply a positive scalar or a
#'   positive vector named by analyte. Omitting it assumes 1. With named
#'   factors, a missing name yields `no_factor` unless a `.default` is specified.
#' @param batch Acquisition batch labels in sample order or named by sample ID.
#'   Defaults to the `batch` column or the sole calibrated batch. An uncalibrated
#'   batch cannot borrow a different batch's sensitivity.
#' @param rt_tolerance Maximum permitted absolute difference in minutes from
#'   the median reference retention time. The default `Inf` imposes no cutoff.
#' @param interval `"confidence"` inverts a prediction band for one new response
#'   to obtain confidence limits for its unknown amount. `"tolerance"` inverts
#'   a two-sided normal tolerance band. `"none"` returns point estimates only.
#' @param level Confidence level for the selected interval, default 0.95.
#' @param content Minimum response population fraction for tolerance limits,
#'   default 0.95. At a fixed mass, with confidence `level` over calibration
#'   data, the inverse sets from at least `content` of future responses include
#'   that mass under the model.
#' @param identifications Optional reviewed character vector of analyte names
#'   named by fitted `compound` number for a single injection or by shared
#'   `coupled_compound` number for a simultaneous fit. Overrides automatic hits.
#'   IDs omitted from this vector are treated as unidentified.
#'
#' @details
#' For measured area A and relative response factor R, invert the fitted median
#' response at A/R to get the injected mass m. The extract contains
#' \eqn{m V_{extract}/V_{injection}} micrograms. Use undiluted extracts and
#' matched injection conditions or account separately for any additional
#' dilution or changes in inlet transfer. Estimates do not correct extraction
#' recovery. Surrogate curves assume comparable detector response across
#' the working range. Their intervals omit uncertainty in that assumption.
#'
#' The nearest alkane is chosen by absolute retention-time difference. Ties
#' go to the earlier alkane. An invalid nearest curve is flagged. A pure
#' compound needs a unique match within each sample after any time restriction.
#' No curve is extrapolated in mass. The bounds are the outer limits of the
#' accepted set within the reference range. They may reach a range endpoint
#' or exist even when the point estimate falls outside. Bounds can both be
#' missing for an empty set or a curve with no residual degrees of freedom.
#'
#' Confidence limits include uncertainty in the fitted curve and the independent
#' sample injection. Tolerance limits use a conservative normal regression
#' factor at the largest relative leverage in the batch. All intervals are
#' pointwise and conditional on identity, response factor, volumes, known
#' variance ratios and adequacy of the forward model.
#'
#' @return A data frame retaining each input peak, its reference, response factor,
#'   volumes, status, injected mass (`injected_ug`), concentration
#'   (`concentration_ug_ul`), whole-extract mass (`amount_ug`) and whole-extract
#'   limits (`lower_ug`, `upper_ug`). `range_limited` flags a bound touching the
#'   calibrated mass range. `outside_ladder` flags times beyond the end alkanes.
#'   Inspect `status` and `interval` before using the results.
#' @references
#' Greenwell and Schubert Kabban (2014). investr, an R package for inverse
#' estimation. The R Journal 6, 90-100. \doi{10.32614/RJ-2014-009}.
#'
#' Witkovsky (2014). On the exact two-sided tolerance intervals for univariate
#' normal distribution and linear regression. Austrian Journal of Statistics
#' 43, 279-292. \doi{10.17713/ajs.v43i4.46}.
#' @seealso [calibrateAmounts()], [standardPeaks()], [identifyCompounds()]
#' @examples
#' ladder <- data.frame(carbon = rep(c(14,15), each = 4),
#'                      retention_time = rep(c(8,9), each = 4),
#'                      concentration = rep(c(.001,.002,.004,.008), 2),
#'                      area = c(99,205,395,802,120,246,474,964))
#' cal <- calibrateAmounts(ladder)
#' peaks <- data.frame(sample = "vial", analyte = c("A","B"),
#'                     retention_time = c(8.1,8.8), area = c(300,360))
#' quantify(peaks, cal, extraction_volume = 100)
#' quantify(peaks, cal, extraction_volume = 100,
#'          response_factors = c(A = 1.2, B = .9), interval = "tolerance")
#' @md
#' @export
quantify <- function(x, calibration, extraction_volume = NULL, injection_volume = NULL,
                     response_factors = NULL, batch = NULL, rt_tolerance = Inf,
                     interval = c("confidence", "tolerance", "none"),
                     level = 0.95, content = 0.95, identifications = NULL) {
  if (!inherits(calibration, "GCMSamounts")) stop("Supply a calibrateAmounts() fit.")
  interval <- match.arg(interval)
  for (p in list(level, content))
    if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0 || p >= 1)
      stop("level and content must be probabilities strictly between 0 and 1.")
  if (!is.numeric(rt_tolerance) || length(rt_tolerance) != 1L ||
      is.na(rt_tolerance) || rt_tolerance < 0) stop("rt_tolerance must be nonnegative.")
  d <- if (is.data.frame(x)) x else amount_samples(x)
  d$sample <- amount_sample(d)
  if (!is.null(identifications)) {
    id <- if ("coupled_compound" %in% names(d)) d$coupled_compound else {
      if (length(unique(d$sample)) > 1L)
        stop("For independent samples, supply an analyte column on each peak.")
      d$compound
    }
    key <- names(identifications)
    if (is.null(id) || !is.character(identifications) || is.null(key) ||
        anyNA(key) || any(!nzchar(key)) || anyDuplicated(key))
      stop("Name identifications by unique fitted compound IDs.")
    d$analyte <- unname(identifications[match(as.character(id), key)])
  }
  signal <- amount_signal(d, calibration$area)
  curves <- calibration$curves
  batches <- unique(curves$batch)
  d$batch <- amount_metadata(d, batch, "batch", if (length(batches) == 1L) batches)
  d$injection_volume <- amount_metadata(d, injection_volume, "injection_volume", 1)
  d$extraction_volume <- amount_metadata(d, extraction_volume, "extraction_volume")
  attr(d, "run_ids") <- NULL
  d$calibration_type <- calibration$type
  d$response_factor <- amount_factors(d, response_factors, calibration$type)
  ref <- amount_references(d, calibration)
  idx <- ref$index
  d$standard <- curves$standard[idx]
  d$standard_rt <- curves$retention_time[idx]
  d$outside_ladder <- ref$outside
  d$status <- ifelse(is.na(idx), "no_standard", "ok")
  d$status[!is.na(idx) & curves$status[idx] != "ok"] <- "invalid_curve"
  if (is.finite(rt_tolerance)) {
    if (!is.numeric(d$retention_time)) stop("rt_tolerance requires sample retention_time.")
    delta <- abs(d$retention_time - d$standard_rt)
    d$status[d$status == "ok" & (!is.finite(delta) | delta > rt_tolerance)] <- "rt_mismatch"
  }
  d$status[is.na(d$response_factor)] <- "no_factor"
  d$status[!d$batch %in% batches] <- "unknown_batch"
  d$status[is.na(signal) | signal == 0] <- "not_detected"
  if (calibration$type == "pure") {
    ok <- which(d$status == "ok")
    key <- d[ok, c("sample","standard")]
    duplicate <- duplicated(key) | duplicated(key, fromLast = TRUE)
    d$status[ok[duplicate]] <- "ambiguous_match"
  }
  d$injected_ug <- NA_real_
  lower <- upper <- rep(NA_real_, nrow(d))
  d$range_limited <- FALSE
  d$interval <- interval
  d$level <- if (interval == "none") NA_real_ else level
  d$content <- if (interval == "tolerance") content else NA_real_
  ok <- which(d$status == "ok")
  for (rows in split(ok, idx[ok])) {
    r <- curves[idx[rows[1L]],]
    model <- calibration$models[[r$model]]
    # A relative response factor compares *areas at equal mass*. Correct
    # the signal before inverting, since the curve need not be proportional.
    z <- amount_inverse(model, r$batch, c(r$min_ug, r$max_ug),
                        signal[rows] / d$response_factor[rows], interval, level, content)
    d$injected_ug[rows] <- z$injected_ug
    lower[rows] <- z$lower
    upper[rows] <- z$upper
    d$status[rows] <- z$status
    d$range_limited[rows] <- z$range_limited
    if (interval != "none" && !model$df) d$interval[rows] <- "insufficient_df"
  }
  scale <- d$extraction_volume / d$injection_volume
  d$concentration_ug_ul <- d$injected_ug / d$injection_volume
  d$amount_ug <- d$injected_ug * scale
  d$lower_ug <- lower * scale
  d$upper_ug <- upper * scale
  d
}
