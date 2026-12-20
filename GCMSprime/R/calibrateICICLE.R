#' Calibrate the probability that the first ICICLE hit is correct
#'
#' Fit a small ridge logistic model on identified standards. The outcome
#' is a correct first-ranked connectivity, conditional on a returned hit.
#' Only the first hit gets an estimated probability.
#' @md
#'
#' @param results Output of [searchICICLE()] with at least two matches requested.
#' @param truth Character vector in the original query order. Supply verified
#'   14-letter connectivity keys or full InChIKeys. Use \code{"absent"} for
#'   a structure known to be outside the searched library, and \code{NA} when
#'   the identity is unknown. A named vector is also interpreted by position.
#' @param rerank Set TRUE to learn a local correction to the candidate scores.
#'   First call [searchICICLE()] with \code{audit=TRUE} on the standards.
#'   By default, only the probabilities are calibrated.
#' @return An \code{ICICLEcalibration} for the \code{confidence} argument of
#'   [searchICICLE()]. The object contains coefficients, centring and scaling
#'   constants, counts and search settings. It contains no spectra or keys.
#' @details
#' The calibration set must contain both correct and incorrect first hits.
#' Include representative out-of-library standards if these occur in the
#' intended application. Unknown standards and queries without hits are
#' omitted. A first hit for a known absent compound counts as incorrect.
#' Split training and validation by compound, keeping replicate spectra
#' together. Check calibration again if library coverage, instrumentation,
#' column chemistry or sample composition changes.
#'
#' The logistic model uses the leading score, the log of one plus the lead
#' over the runner-up, Hellinger affinity, RI agreement and whether the
#' reference RI or runner-up was missing. The six standardised slopes receive
#' unit ridge penalties. The intercept is unpenalised. Use the same library parts and preset when
#' applying it to independent samples.
#'
#' With \code{rerank=TRUE}, a conditional logistic regression learns how to
#' adjust the spectral and RI contributions. Each query competes against its
#' own shortlist. The default score is an offset, and the adjustment slopes
#' receive a ridge penalty. Out-of-fold scores grouped by connectivity train
#' the confidence model. A final ranking adjustment uses all eligible standards.
#' The local fit does not change the initial screen or the library index.
#' @examples
#' \dontrun{
#' db <- openICICLE()
#' training <- searchICICLE(standards, ri=standard_ri, index=db, audit=TRUE)
#' confidence <- calibrateICICLE(training, known_keys)
#' adjusted <- calibrateICICLE(training, known_keys, rerank=TRUE)
#' test <- searchICICLE(unknowns, ri=measured_ri, index=db, confidence=confidence)
#' subset(test$matches,rank==1,select=c(compound,inchikey14,p_correct))
#' }
#' @export
calibrateICICLE <- function(results,truth,rerank=FALSE) {
  if (!is.logical(rerank) || length(rerank)!=1L || is.na(rerank))
    stop("rerank must be TRUE or FALSE.")
  if (!inherits(results,"GCMSmatches") || !identical(results$settings$method,"ICICLE") ||
      !isTRUE(results$settings$n_matches>=2L))
    stop("Supply searchICICLE() results with n_matches of at least two.")
  if (!is.character(truth) || length(truth)!=nrow(results$queries) || !is.null(dim(truth)))
    stop("Supply one verified key or NA per query in the original order.")
  truth <- toupper(trimws(truth))
  if (any(!is.na(truth) & truth!="ABSENT" &
          !grepl("^[A-Z]{14}(-[A-Z]{10}-[A-Z])?$",truth)))
    stop('Use a connectivity key, full InChIKey, "absent" or NA.')
  if (isTRUE(results$settings$adapted))
    stop("Use a fresh standards search without a fitted ranking adjustment.")
  local <- if (rerank) icicle_adapt(results,truth)
  h <- if (rerank) local$matches else results$matches
  top <- which(h$rank==1L)
  actual <- truth[h$query[top]]
  keep <- !is.na(actual)
  y <- as.numeric(h$inchikey14[top[keep]]==substr(actual[keep],1L,14L))
  if (length(unique(y))<2L)
    stop("Calibration requires both correct and incorrect first hits.")
  if (min(sum(y),sum(1-y))<20)
    warning("Few examples of correct or incorrect hits. Validate on independent standards.")
  X <- icicle_confidence_features(h)[keep,,drop=FALSE]
  centre <- colMeans(X)
  scale <- apply(X,2L,stats::sd)
  scale[scale<1e-8] <- 1
  X <- cbind(intercept=1,scale(X,center=centre,scale=scale))
  objective <- function(b) {
    eta <- drop(X%*%b)
    sum(pmax(eta,0)+log1p(exp(-abs(eta)))-y*eta)+sum(b[-1L]^2)/2
  }
  gradient <- function(b) drop(crossprod(X,stats::plogis(drop(X%*%b))-y))+c(0,b[-1L])
  ans <- stats::optim(rep(0,ncol(X)),objective,gradient,method="BFGS",
                      control=list(maxit=300L,reltol=1e-12))
  if (ans$convergence!=0L || any(!is.finite(ans$par))) stop("Confidence fit failed to converge.")
  settings <- results$settings[c("model","preset","parts","records","phase")]
  structure(list(settings=settings,centre=centre,scale=scale,
                 adjustment=local$coefficients,ranking_n=local$standards,
                 folds=local$folds,distinct=local$distinct,
                 coefficients=stats::setNames(ans$par,colnames(X)),
                 n=length(y),correct=sum(y),absent=sum(actual[keep]=="ABSENT"),
                 excluded=length(truth)-length(y)),class="ICICLEcalibration")
}

icicle_confidence_features <- function(h) {
  i <- which(h$rank==1L)
  j <- which(h$rank==2L)
  b <- j[match(h$query[i],h$query[j])]
  gap <- h$score[i]-h$score[b]
  d <- abs(h$delta_RI[i])
  cbind(score=h$score[i],lead=log1p(ifelse(is.na(b),0,pmax(0,gap))),
        affinity=h$hellinger_affinity[i],ri=log1p(ifelse(is.na(d),0,d)),
        noRI=as.numeric(is.na(d)),single=as.numeric(is.na(b)))
}

icicle_check_confidence <- function(model,settings) {
  if (!inherits(model,"ICICLEcalibration") ||
      !identical(model$settings,settings[c("model","preset","parts","records","phase")]))
    stop("Use calibrateICICLE() results for the same index, preset and model.")
}

icicle_apply_confidence <- function(ans,model) {
  h <- ans$matches
  h$p_correct <- rep(NA_real_,nrow(h))
  if (nrow(h)) {
    X <- scale(icicle_confidence_features(h),center=model$centre,scale=model$scale)
    h$p_correct[h$rank==1] <- stats::plogis(drop(cbind(1,X)%*%model$coefficients))
  }
  h
}
