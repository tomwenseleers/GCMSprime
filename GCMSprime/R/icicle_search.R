icicle_settings <- function(preset) {
  # RI bands are cumulative. A separate heap prevents missing reference RIs
  # from crowding the list of structures with comparable RI predictions.
  make <- function(bypass,inner,outer,high,k,extra=0L,gap=Inf,missing=8L)
    list(preset=preset,bypass=bypass,inner=inner,outer=outer,high=high,
         keep=as.integer(c(k,rep_len(extra,3L))),gap=gap,missing=missing)
  switch(preset,
    fast=make(0,60,300,4,96,gap=4),
    balanced=make(15,100,600,4,96),
    sensitive=make(15,150,600,4,192,missing=12),
    extended=make(15,150,600,4,512,c(24,30,12),gap=4,missing=12),
    simple=make(0,150,150,2,96,missing=0),
    stop("Unknown ICICLE preset."))
}

icicle_weights <- function() {
  dir <- system.file("icicle",package="GCMSprime",mustWork=TRUE)
  list(priority=scan(file.path(dir,"priority.txt"),quiet=TRUE),
       rank=scan(file.path(dir,"rank.txt"),quiet=TRUE),version="icicle-v1")
}

icicle_scan <- function(X,ri,db,opt,ncores,model) {
  scan <- icicle_shortlist_cpp(X,ri,db$files,db$indexes,db$parts,opt$outer,3L,
    c(0L,0L,1L,1L,as.integer(opt$high)),opt$keep,ncores,0,model$priority,
    opt$inner,opt$bypass,opt$missing)
  a <- scan$locator
  h <- scan$hits
  if (is.finite(opt$gap)) {
    j <- which(h$method==0L)
    best <- h$score[j[match(h$query[j],h$query[j])]]
    omit <- j[h$rank[j]>20L & (best-h$score[j])>opt$gap]
    if (length(omit)) {
      h <- h[-omit,,drop=FALSE]
      a <- a[-omit,,drop=FALSE]
    }
  }
  # Deduplicate the union of all retrieval lists before reading full spectra.
  o <- order(h$query,a[,"rid"],method="radix")
  use <- if (length(o)) o[c(TRUE,diff(h$query[o])!=0 | diff(a[o,"rid"])!=0)] else integer()
  refs <- a[use[!duplicated(a[use,"rid"])],,drop=FALSE]
  list(refs=refs,query=h$query[use],ref=match(a[use,"rid"],refs[,"rid"]),
       counts=c(scan$counts,shortlist_pairs=length(use),rows_fetched=nrow(refs)),
       threads=scan$threads,seconds=scan$seconds)
}

icicle_chunk <- function(X,ri,db,opt,ncores,model,n_matches,audit) {
  t0 <- proc.time()[["elapsed"]]
  p <- icicle_scan(X,ri,db,opt,ncores,model)
  t1 <- proc.time()[["elapsed"]]
  values <- icicle_fetch_cpp(p$refs,db$files,db$parts,ncores,TRUE)
  t2 <- proc.time()[["elapsed"]]
  detail <- audit || !is.null(model$adjustment)
  s <- icicle_rank_cpp(X,ri,values$raw,p$refs,p$query,p$ref,model$rank,ncores,detail)
  if (any(!is.finite(s))) stop("Non-finite ICICLE score.")
  evidence <- NULL
  if (detail) {
    pred <- p$refs[p$ref,"ri"]/1e5
    half <- p$refs[p$ref,"half"]/1e5
    pred[pred==0] <- NA_real_
    half[half==0] <- NA_real_
    delta <- pred-ri[p$query]
    evidence <- icicle_evidence(s,delta,half)
    if (!is.null(model$adjustment) && length(p$query)) {
      adjust <- icicle_correction(evidence,model$adjustment)
      s[6L,] <- s[6L,]+adjust[,1L]
      s[7L,] <- s[7L,]+adjust[,2L]
      s[1L,] <- s[6L,]+s[7L,]
    }
  }
  # One row per distinct connectivity, with original source row as a stable
  # tie breaker, irrespective of how threads divided the search.
  ix <- order(p$query,-s[1L,],p$refs[p$ref,"rid"],method="radix")
  ix <- ix[!duplicated(data.frame(i=p$query[ix],key=values$key[p$ref[ix]]))]
  rank <- sequence(tabulate(p$query[ix],nbins=ncol(X)))
  keep <- rank<=n_matches
  a <- ix[keep]
  j <- p$ref[a]
  id <- p$refs[j,"rid"]
  pred <- p$refs[j,"ri"]/1e5
  half <- p$refs[j,"half"]/1e5
  pred[pred==0] <- NA_real_
  half[half==0] <- NA_real_
  hits <- data.frame(query=p$query[a],rank=rank[keep],score=s[1L,a],
    spectral_score=s[6L,a],ri_score=s[7L,a],
    inchikey14=values$key[j],smiles=values$smiles[j],library_RI=pred,
    ri_half95=half,cosine=s[2L,a],stein_scott=1000*s[3L,a]^2,
    mass_similarity=s[4L,a],hellinger_affinity=s[5L,a],library_id=id+1L,
    part=id%/%10000000L,source_record=id%%10000000L+1L,stringsAsFactors=FALSE)
  candidates <- if (audit) data.frame(query=p$query,library_id=p$refs[p$ref,"rid"]+1L,
    inchikey14=values$key[p$ref],score=s[1L,],hellinger_affinity=s[5L,],delta_RI=delta) else NULL
  list(matches=hits,candidates=candidates,evidence=if (audit) evidence,
       counts=p$counts,threads=p$threads,
       timings=c(scan=t1-t0,fetch=t2-t1,rank=proc.time()[["elapsed"]]-t2))
}

icicle_metadata <- function(hits,q) {
  n <- nrow(hits)
  i <- hits$query
  hits$compound <- q$compound[i]
  hits$method <- rep("ICICLE",n)
  hits$name <- hits$smiles
  hits$cas <- rep(NA_character_,n)
  hits$source <- rep("ICICLE",n)
  hits$source_file <- sprintf("icicle_random_split_predictions_part%02d.hdf5",hits$part)
  hits$source_id <- as.character(hits$source_record)
  hits$format <- rep("icicle",n)
  hits$origin <- rep("predicted",n)
  hits$query_total <- q$query_total[i]
  hits$query_RI <- q$query_RI[i]
  hits$delta_RI <- hits$library_RI-hits$query_RI
  has <- !is.na(hits$library_RI)
  hits$ri_phase <- rep("DB5",n)
  hits$ri_origin <- rep("predicted",n)
  hits$ri_source <- rep("GCMSprime-PubChem-v1",n)
  hits$ri_phase[!has] <- NA_character_
  hits$ri_origin[!has] <- NA_character_
  hits$ri_source[!has] <- NA_character_
  hits$ri_assumed <- rep(FALSE,n)
  rownames(hits) <- NULL
  hits
}

# One scan usually suffices. Bound the raw 518-float buffers and the
# thread-local candidate heaps for large experiments.
icicle_run <- function(input,index,opt,ncores,n_matches,audit,model) {
  q <- input$queries
  which_query <- which(q$status=="no_eligible_reference")
  block <- max(1L,min(2048L,floor(620000/(sum(opt$keep)+opt$missing))))
  chunks <- split(which_query,ceiling(seq_along(which_query)/block))
  if (!length(chunks)) chunks <- list(integer())
  run <- lapply(chunks,function(ix) {
    if (!length(ix)) {
      # Keep the same schema for an all-missing or out-of-range batch.
      empty <- data.frame(query=integer(),rank=integer(),score=double(),
        spectral_score=double(),ri_score=double(),
        inchikey14=character(),smiles=character(),library_RI=double(),ri_half95=double(),
        cosine=double(),stein_scott=double(),mass_similarity=double(),hellinger_affinity=double(),
        library_id=integer(),part=integer(),source_record=integer())
      empty$delta_RI <- numeric()
      cols <- c("query","library_id","inchikey14","score","hellinger_affinity","delta_RI")
      return(list(matches=empty,candidates=if (audit) empty[cols],
        counts=c(ri_pairs=0,pre_mass_pairs=0,kept_pairs=0,rows_checked=0,rows_scored=0,
                 blocks=0,blocks_decoded=0,profile_bytes=0,shortlist_pairs=0,rows_fetched=0),
        threads=0L,timings=c(scan=0,fetch=0,rank=0)))
    }
    out <- icicle_chunk(input$x[,ix,drop=FALSE],q$query_RI[ix],index,opt,ncores,model,n_matches,audit)
    out$matches$query <- ix[out$matches$query]
    if (audit) out$candidates$query <- ix[out$candidates$query]
    out
  })
  hits <- do.call(rbind,unname(lapply(run,"[[","matches")))
  q$status[hits$query] <- "matched"
  candidates <- if (audit) do.call(rbind,unname(lapply(run,"[[","candidates"))) else NULL
  evidence <- if (audit) do.call(rbind,unname(lapply(run,"[[","evidence"))) else NULL
  list(matches=icicle_metadata(hits,q),queries=q,candidates=candidates,evidence=evidence,
       counts=Reduce("+",lapply(run,"[[","counts")),
       timings=Reduce("+",lapply(run,"[[","timings")),
       threads=max(vapply(run,"[[",integer(1),"threads")))
}
