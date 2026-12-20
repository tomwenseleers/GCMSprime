# Sum the original fitted signal. Spectral display cutoffs and rounded MSP
# intensities must never enter a calibration area.
amount_peak <- function(fit, rows, rt, status, hit = NA_character_, score = NA_real_) {
  p <- fit$compounds[rows,,drop = FALSE]
  data.frame(retention_time = rt, area = if (nrow(p)) sum(p$area) else NA_real_,
             area_min = if (nrow(p)) sum(p$area_min) else NA_real_,
             n_components = nrow(p), components = paste(p$compound, collapse = ","),
             match_name = hit, match_score = score, status = status,
             use = status %in% c("anchored", "matched", "single_peak"))
}

amount_search <- function(S, mass, library, ri = NULL, ri_tolerance = Inf) {
  colnames(S) <- mass
  hit <- librarySearch(S, library, ri = ri, ri_tolerance = ri_tolerance,
                       method = "cosine", n_matches = 2L, distinct = TRUE)$matches
  if (!nrow(hit))
    return(data.frame(match_name = rep(NA_character_, nrow(S)), match_score = NA_real_))
  first <- match(seq_len(nrow(S)), hit$query)
  second <- hit[hit$rank == 2L,,drop = FALSE]
  runner_up <- second$score[match(seq_len(nrow(S)), second$query)]
  name <- hit$name[first]
  score <- hit$score[first]
  # A tie between distinct chemicals gives no spectral evidence for the
  # filename assignment. Library row order must not decide the reference.
  name[which(abs(score - runner_up) < 1e-8)] <- NA_character_
  data.frame(match_name = name, match_score = score)
}

amount_ladder <- function(fit, carbon, library, min_score, ri_tolerance) {
  a <- calibrateRI(fit$cdf_file, carbon = carbon)$anchors
  a <- a[a$apex >= min(fit$time) & a$apex <= max(fit$time),,drop = FALSE]
  if (!nrow(a)) stop("No alkane anchors in the fitted time window.")
  p <- fit$compounds
  windows <- lapply(seq_len(nrow(a)), function(j)
    which(p$retention_time >= a$start[j] & p$retention_time <= a$end[j]))
  members <- unlist(windows)
  shared <- members[duplicated(members)]
  out <- do.call(rbind, lapply(seq_along(windows), function(j) {
    rows <- windows[[j]]
    status <- if (!length(rows)) "not_detected" else if (any(rows %in% shared))
      "overlap" else if (a$start[j] < min(fit$time) || a$end[j] > max(fit$time))
      "truncated" else "anchored"
    amount_peak(fit, rows, a$apex[j], status)
  }))
  out$carbon <- a$carbon
  good <- which(out$use)
  if (length(good) && !is.null(library)) {
    S <- do.call(rbind, lapply(windows[good], function(rows)
      colSums(fit$model$S[p$compound[rows],,drop = FALSE])))
    hits <- amount_search(S, fit$mass, library, 100 * a$carbon[good], ri_tolerance)
    out[good, c("match_name","match_score")] <- hits
    ok <- amount_carbon(hits$match_name) == a$carbon[good] & hits$match_score >= min_score
    out$use[good] <- !is.na(ok) & ok
    out$status[good] <- ifelse(out$use[good], "matched", "unconfirmed")
  }
  out
}

# Some single standards split across overlapping profiles. Disjoint profiles
# with the same hit remain ambiguous, even if one of them is much larger.
amount_overlap <- function(fit, rows) {
  H <- fit$model$H[, fit$compounds$compound[rows], drop = FALSE]
  span <- apply(H, 2L, function(h) range(which(h >= .01 * max(h))))
  max(span[1L,]) <= min(span[2L,])
}

amount_pure <- function(fit, analyte, library, min_score) {
  p <- fit$compounds
  if (!nrow(p)) return(amount_peak(fit, integer(), NA_real_, "not_detected"))
  if (!is.null(library)) {
    S <- as.matrix(fit$model$S[p$compound,,drop = FALSE])
    hits <- amount_search(S, fit$mass, library)
    p$match_name <- hits$match_name
    p$match_score <- hits$match_score
  }
  if (!"match_name" %in% names(p)) {
    j <- which.max(p$area)
    return(amount_peak(fit, j, p$retention_time[j],
                       if (nrow(p) == 1L) "single_peak" else "unverified"))
  }
  if (!"match_score" %in% names(p)) p$match_score <- NA_real_
  target <- which(amount_id(p$match_name) == amount_id(analyte))
  rows <- target[which(p$match_score[target] >= min_score)]
  if (!length(rows)) {
    j <- if (length(target)) target[which.max(p$area[target])] else which.max(p$area)
    return(amount_peak(fit, j, p$retention_time[j], "unconfirmed",
                       p$match_name[j], p$match_score[j]))
  }
  j <- rows[which.max(p$area[rows])]
  status <- if (length(rows) > 1L && !amount_overlap(fit, rows)) "ambiguous_match" else "matched"
  amount_peak(fit, rows, p$retention_time[j], status, p$match_name[j], min(p$match_score[rows]))
}

#' Review external standard peaks before calibration
#'
#' Deconvolve each standard independently, read the concentration from its
#' original CDF filename and check peak identities. Inspect the returned table
#' before passing it to [calibrateAmounts()].
#'
#' @param standards A vector of ANDI-MS CDF paths, a directory containing those
#'   files (nonrecursive), a [gcmsDeco()] fit, a list of independent fits or a
#'   [GCMSbatch] of standards. For an experiment containing unknown samples,
#'   pass its `$standards` or `$pure_standards` paths.
#' @param type Use `"alkane"` for a ladder or `"pure"` for one target per run.
#' @param concentration Known concentration in micrograms per microlitre, per
#'   compound in a ladder. Supply one number, a vector in file order or a vector
#'   named by sample. Overrides filename parsing.
#' @param analyte Expected names of pure compounds, as a scalar or one per
#'   standard run. Overrides the names inferred from the filenames.
#' @param library An optional GCMSlibrary from [importlib()]. The quick check
#'   uses the first cosine match from [librarySearch()]. A small library
#'   containing expected compounds and plausible contaminants is usually enough.
#' @param min_score Minimum match score on the 0 to 1000 scale. The default 700
#'   is a screening threshold for the squared cosine, not a probability.
#' @param carbon Possible carbon numbers for [calibrateRI()]. At least four
#'   molecular ions must be observed. Use a reviewed table for shorter ladders.
#' @param ri_tolerance Optional DB5 retention-index tolerance for the alkane
#'   library check. The default uses spectra alone. A finite tolerance requires
#'   a library with DB5 indices.
#' @param deco Named list of fitting options for [gcmsDeco()] with CDF input.
#'   Each fit writes a temporary MSP which is removed after use. No exports
#'   are written to the standards directory.
#'
#' @details
#' A single decimal number with a point or comma, such as `0.001` or `0,001`,
#' or a number in scientific notation specifies the concentration. An integer
#' requires an explicit unit such as `1 ug_ul`. Use explicit concentrations for
#' dilution codes, other units, or ambiguous filenames. For example,
#' `ethyl_acetate_0,001_rep2.cdf` gives ethyl acetate at 0.001 micrograms
#' per microlitre. A separate volume such as `1.0 uL` and a trailing 12-
#' or 14-digit acquisition timestamp are ignored. Specify the actual
#' `injection_volume` in [calibrateAmounts()]. Review names containing
#' locants and run identifiers.
#'
#' For isolated alkane standards, [calibrateRI()] checks the molecular ion,
#' fragment pattern and elution order in the original file. The area sums
#' fitted components with apices inside each anchor's peak boundaries. A
#' supplied library checks the summed spectrum against the expected carbon
#' number. Use well separated standards and inspect any split peaks.
#'
#' For pure compounds, a supplied library or existing annotations must support
#' the expected name. Tied first hits for distinct chemicals in the quick
#' search are unconfirmed. Matching ignores case and treats underscores as spaces.
#' Overlapping components with that hit are combined when their 1 percent
#' profile spans intersect. Separate peaks with the same hit are flagged.
#' Without spectral assignments a single peak is accepted by filename alone.
#' In a run with several unidentified peaks, the largest is shown for review
#' with `use = FALSE`. A filename or library hit alone cannot establish identity.
#'
#' @return One row per anchor or pure run with the sample identifier, file,
#'   concentration, retention time in minutes, fitted areas, component numbers,
#'   spectral evidence, `status` and `use`. Ladder rows have `carbon` and pure
#'   rows have `analyte`. Review the assignments and any exclusions before fitting.
#' @seealso [calibrateAmounts()], [quantify()], [identifyCompounds()]
#' @examples
#' \dontrun{
#' ladder <- standardPeaks("chromatograms/standards")
#' cal <- calibrateAmounts(ladder, injection_volume = 1)
#' targets <- standardPeaks("chromatograms/standards/pure", "pure",
#'                          library = importlib("reference.msp"))
#' targets[, c("sample", "analyte", "match_name", "match_score", "use")]
#' }
#' @md
#' @export
standardPeaks <- function(standards, type = c("alkane", "pure"), concentration = NULL,
                          analyte = NULL, library = NULL, min_score = 700,
                          carbon = 7:40, ri_tolerance = Inf, deco = list()) {
  type <- match.arg(type)
  runs <- amount_inputs(standards, deco)
  info <- amount_filenames(runs$files)
  if (is.null(concentration) && anyNA(info$concentration))
    stop("Missing or ambiguous concentration in ",
         paste(basename(runs$files[is.na(info$concentration)]), collapse = ", "),
         ". Supply concentration in ug/uL.")
  if (!is.null(concentration))
    info$concentration <- amount_values(runs$id, concentration, "concentration")
  if (!is.numeric(info$concentration) || any(!is.finite(info$concentration) | info$concentration < 0))
    stop("Supply nonnegative concentration in ug/uL for each standard.")
  if (type == "pure") {
    if (!is.null(analyte)) info$analyte <- amount_values(runs$id, analyte, "analyte")
    if (anyNA(info$analyte) || any(!nzchar(amount_id(info$analyte))))
      stop("Supply an analyte name for each pure standard.")
  } else if (!is.null(analyte)) stop("analyte is for pure standards only.")
  if (!is.numeric(ri_tolerance) || length(ri_tolerance) != 1L ||
      is.na(ri_tolerance) || ri_tolerance < 0) stop("ri_tolerance must be nonnegative.")
  if (is.finite(ri_tolerance) && (type == "pure" || is.null(library)))
    stop("Use ri_tolerance with an alkane ladder and a reference library.")
  if (!is.numeric(min_score) || length(min_score) != 1L || !is.finite(min_score) ||
      min_score < 0 || min_score > 1000) stop("min_score must be between 0 and 1000.")
  if (!is.null(library) && !inherits(library, "GCMSlibrary"))
    stop("Use a GCMSlibrary for the quick spectral check.")
  tables <- lapply(seq_along(runs$id), function(i) {
    fit <- runs$read(i)
    if (type == "alkane") {
      tab <- amount_ladder(fit, carbon, library, min_score, ri_tolerance)
    } else {
      tab <- amount_pure(fit, info$analyte[i], library, min_score)
      tab$analyte <- info$analyte[i]
    }
    data.frame(sample = runs$id[i], file = runs$files[i],
               concentration = info$concentration[i], tab)
  })
  ans <- do.call(rbind, tables)
  rownames(ans) <- NULL
  ans
}
