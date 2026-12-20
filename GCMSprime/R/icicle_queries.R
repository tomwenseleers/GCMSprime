# Preserve one query per shared spectrum, even if some samples lack that peak.
icicle_stored_ri <- function(d, ids) {
  if (is.null(d$retention_index)) return(NULL)
  if (any(!is.na(d$ri_phase) & d$ri_phase!="DB5"))
    stop("Indexed ICICLE search needs DB-5-family retention indices.",call.=FALSE)
  if (anyDuplicated(d$compound)) stop("Duplicated compound identifiers.")
  d$retention_index[match(ids,d$compound)]
}

icicle_batch_ri <- function(x,calibration,extrapolate) {
  ids <- seq_len(nrow(x$coupled$P))
  if (is.null(calibration)) return(icicle_stored_ri(x$retentionIndices,ids))
  n <- length(x$paths)
  if (!n || !all(file.exists(x$paths)))
    stop("Supply ri for each shared spectrum or provide the sample files for calibration.")
  if (inherits(calibration,"RIcalibration")) calibration <- rep(list(calibration),n)
  if (!is.list(calibration) || length(calibration)!=n ||
      !all(vapply(calibration,inherits,logical(1),what="RIcalibration")))
    stop("Use one RI calibration for the batch or one per sample in sample order.")
  observations <- lapply(seq_len(n),function(i) {
    fit <- readRDS(x$paths[i])
    p <- fit$compounds
    group <- p$coupled_compound
    if (length(group)!=nrow(p) || any(!group %in% ids))
      stop("The sample and shared component identifiers disagree.")
    q <- search_queries(fit,calibration[[i]],NULL,NULL,extrapolate)$queries
    data.frame(group=group,ri=q$query_RI[match(p$compound,q$compound)])
  })
  a <- do.call(rbind,observations)
  values <- split(a$ri,factor(a$group,levels=ids))
  unname(vapply(values,stats::median,numeric(1),na.rm=TRUE))
}

icicle_queries <- function(x,ri,calibration,extrapolate) {
  if (!is.null(ri) && !is.null(calibration)) stop("Choose either ri or calibration.")
  if (!is.null(ri) && (!is.numeric(ri) || !is.null(dim(ri))))
    stop("Supply the measured indices in a numeric vector.")
  if (!is.logical(extrapolate) || length(extrapolate)!=1L || is.na(extrapolate))
    stop("extrapolate must be TRUE or FALSE.")
  present <- NULL
  stored <- FALSE
  if (inherits(x,"GCMSbatch")) {
    if (is.null(x$coupled$P)) stop("A GCMSbatch needs a shared spectral matrix.")
    if (is.null(ri)) ri <- icicle_batch_ri(x,calibration,extrapolate)
    calibration <- NULL
    if (!is.null(x$areas)) present <- unname(colSums(x$areas>0,na.rm=TRUE))
    mz <- x$coupled$mass
    # coef() restores the fitted totals and applies the same reporting
    # threshold as the exported consensus spectra.
    x <- as.matrix(stats::coef(x))
    if (length(mz)==ncol(x)) colnames(x) <- as.character(mz)
  } else if (inherits(x,"GCMSdeco")) {
    if (is.null(ri) && is.null(calibration)) {
      ri <- icicle_stored_ri(x$compounds,x$compounds$compound)
      stored <- !is.null(ri)
    }
  } else if (!is.null(calibration)) {
    stop("For spectra without chromatograms, supply ri instead of calibration.")
  }
  if (!inherits(x,"GCMSdeco")) {
    if (is.numeric(x) && is.null(dim(x)))
      x <- matrix(x, nrow=1L, dimnames=list(NULL,names(x)))
    x <- as.matrix(x)
    if (is.null(colnames(x)) && ncol(x)==518L) colnames(x) <- 33:550
    if (is.null(ri)) stop("Supply one measured DB-5 RI per query, or use annotateRI() on a fitted batch.")
  }
  z <- search_queries(x,calibration,ri,NULL,extrapolate)
  q <- z$queries
  # Carry the calibration and peak coordinates through identifyCompounds()
  # when the measured indices came from an earlier annotateRI() call.
  if (stored) {
    z$calibration <- x$ri_calibration
    fields <- intersect(c("retention_coordinate","peak_onset","narrow_width"),
                        names(x$compounds))
    q[fields] <- x$compounds[fields]
  }
  if (!is.null(present) && length(present)==nrow(q)) q$samples_present <- present
  if (any(!is.na(q$query_RI) & (q$query_RI<=0 | q$query_RI>1e4)))
    stop("Use positive DB-5 retention indices up to 10000 or NA.")
  m <- which(z$mass>=33L & z$mass<=550L)
  if (!length(m)) stop("No query masses in the ICICLE search range of m/z 33 to 550.")
  X <- matrix(0,518L,nrow(q))
  X[z$mass[m]-32L,] <- t(z$S[,m,drop=FALSE])
  q$search_total <- colSums(X)
  # A common scale prevents loss of precision with large integrated counts.
  X <- sweep(X,2L,ifelse(q$search_total>0,q$search_total,1),"/")
  q$status <- ifelse(q$search_total<=0,"empty_spectrum",
                     ifelse(is.na(q$query_RI),"uncalibrated","no_eligible_reference"))
  list(x=X,queries=q,calibration=z$calibration)
}
