# The two conditional models used by default stay fixed. A local fit learns
# a ridge-regularised correction to the second model's score, on the same
# candidates. The first 20 comparisons describe ion intensities only.
icicle_evidence <- function(s,delta,half) {
  spec <- t(s[8:27,,drop=FALSE])
  colnames(spec) <- c("stein","mass","cosine","affinity","idf","js","weighted",
    "major_recall","support_1","support_01","overlap","reverse","forward",
    "tail","absent_query","absent_reference","ratio_sd","ratio_match","base_q","base_r")
  d <- abs(delta)
  d[is.na(d)] <- 0
  half[is.na(half) | is.na(delta)] <- 60
  cbind(spec,ri_score=s[7L,],log_error=log1p(d),log_width=log(half/60),
        scaled=log1p(d/half*5),missing=as.numeric(is.na(delta)),
        local_error=log1p((d/5)^2),broad_error=log1p((d/50)^2),precision=60/half-1)
}

icicle_correction <- function(x,beta) {
  if (!identical(colnames(x),names(beta))) stop("Incompatible ICICLE ranking model.")
  cbind(spectral=drop(x[,1:20,drop=FALSE]%*%beta[1:20]),
        ri=drop(x[,-(1:20),drop=FALSE]%*%beta[-(1:20)]))
}

icicle_fit_adjustment <- function(features,query,offset,correct,eligible) {
  # The conditional response is defined only for queries with a positive
  # candidate. Share the target weight if several rows have the same key.
  keep <- eligible[query]
  group <- query[keep]
  sizes <- tabulate(group)
  sizes <- sizes[sizes>0L]
  y <- as.numeric(correct[keep])
  y <- y/rep(drop(rowsum(y,group,reorder=FALSE)),sizes)
  x <- features[keep,,drop=FALSE]
  scale <- pmax(apply(x,2L,stats::sd),.05)
  Z <- t(sweep(x,2L,scale,"/"))
  b <- offset[keep]
  cache <- new.env(parent=emptyenv())
  evaluate <- function(beta) {
    if (!identical(cache$last,beta)) {
      cache$result <- icicle_loss_cpp(Z,b,y,sizes,beta)
      cache$last <- beta+0
    }
    cache$result
  }
  objective <- function(beta) evaluate(beta)$loss
  gradient <- function(beta) evaluate(beta)$gradient
  ans <- stats::optim(numeric(ncol(x)),objective,gradient,method="L-BFGS-B",
                      control=list(maxit=300L,factr=1e7,pgtol=1e-6))
  if (ans$convergence!=0L)
    ans <- stats::optim(ans$par,objective,gradient,method="BFGS",control=list(maxit=300L))
  if (ans$convergence!=0L || any(!is.finite(ans$par)))
    stop("Local ICICLE ranking model failed to converge.")
  stats::setNames(ans$par/scale,colnames(x))
}

icicle_adapt <- function(results,truth) {
  candidates <- results$candidates
  x <- results$evidence
  if (is.null(x) || !nrow(x) || nrow(x)!=nrow(candidates) || isTRUE(results$settings$adapted))
    stop("For local ranking, first run searchICICLE() with audit=TRUE and no confidence model.")
  i <- candidates$query
  if (is.unsorted(i) || any(!is.finite(x))) stop("Invalid local candidate table.")
  correct <- !is.na(truth[i]) & candidates$inchikey14==substr(truth[i],1,14)
  n <- length(truth)
  eligible <- tabulate(i[correct],n)>0 & tabulate(i,n)>1L
  keys <- substr(truth,1L,14L)
  unique_keys <- unique(keys[eligible])
  if (length(unique_keys)<2L)
    stop("Local ranking needs at least two distinct standards with competing candidates.")
  # Cross-fit by connectivity so replicates never train their own confidence
  # scores. Unretrieved and absent compounds count as errors in calibration.
  folds <- min(5L,length(unique_keys))
  fold <- (match(keys,unique_keys)-1L)%%folds+1L
  fold[is.na(fold)] <- 1L
  score <- candidates$score
  train <- function(mask) icicle_fit_adjustment(x,i,candidates$score,correct,mask)
  for (k in seq_len(folds)) {
    beta <- train(eligible & fold!=k)
    test <- which(fold[i]==k)
    score[test] <- score[test]+drop(x[test,,drop=FALSE]%*%beta)
  }
  ix <- order(i,-score,candidates$library_id,method="radix")
  ix <- ix[!duplicated(candidates[ix,c("query","inchikey14")])]
  rank <- sequence(tabulate(i[ix],nbins=n))
  use <- ix[rank<=2L]
  h <- candidates[use,,drop=FALSE]
  h$rank <- rank[rank<=2L]
  h$score <- score[use]
  list(coefficients=train(eligible),matches=h,standards=sum(eligible),
       distinct=length(unique_keys),folds=folds)
}
