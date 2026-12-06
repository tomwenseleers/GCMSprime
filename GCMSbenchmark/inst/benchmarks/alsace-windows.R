# Companion to simulated-16.R for the full, windowed alsace benchmark.
# Workers read all 16 samples in each window and share one spectrum per component.
# Store contiguous scan records for cheap random access by window workers.
prepare_sample <- function(file,cache) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  count <- as.integer(ncdf4::ncvar_get(nc,"point_count"))
  p <- count[1L]
  stopifnot(all(count==p))
  mass <- as.numeric(ncdf4::ncvar_get(nc,"mass_values",start=1,count=p))
  clock <- as.numeric(ncdf4::ncvar_get(nc,"scan_acquisition_time"))
  units <- tolower(ncdf4::ncatt_get(nc,"scan_acquisition_time","units")$value)
  stopifnot(units %in% c("second","seconds","minute","minutes"),all(diff(clock)>0))
  if (units %in% c("second","seconds")) clock <- clock/60
  y <- matrix(ncdf4::ncvar_get(nc,"intensity_values"),ncol=p,byrow=TRUE)
  stopifnot(nrow(y)==length(clock),all(is.finite(y)))
  for (j in seq_len(p)) y[,j] <- pmax(0,ptw::baseline.corr(y[,j]))
  path <- file.path(cache,paste0(tools::file_path_sans_ext(basename(file)),".bin"))
  con <- file(path,"wb")
  tryCatch(writeBin(as.double(t(y)),con,size=8L,endian="little"),finally=close(con))
  list(id=tools::file_path_sans_ext(basename(file)),path=path,time=clock,mass=mass)
}

read_window <- function(s,first,last) {
  width <- last-first+1L
  p <- length(s$mass)
  con <- file(s$path,"rb")
  on.exit(close(con))
  seek(con,where=(first-1)*p*8,origin="start")
  a <- readBin(con,"double",n=width*p,size=8L,endian="little")
  stopifnot(length(a)==width*p)
  matrix(a,ncol=p,byrow=TRUE,dimnames=list(as.character(first:last),as.character(s$mass)))
}

# OPA's Gram determinant equals the determinant for the selected rows times
# the squared norm orthogonal to their span. Avoid forming a Gram per scan.
opa_start <- function(matrices,k) {
  x <- do.call(rbind,matrices)
  norm <- sqrt(rowSums(x*x))
  x <- x[norm>0,,drop=FALSE]/norm[norm>0]
  mean_row <- colMeans(x)
  mean_row <- mean_row/sqrt(sum(mean_row^2))
  pick <- integer(k)
  pick[1L] <- which.max(1-drop(x %*% mean_row)^2)
  q <- matrix(0,ncol(x),k)
  dist <- rep(1,nrow(x))
  for (i in seq_len(k)) {
    if (i>1L) pick[i] <- which.max(dist)
    v <- x[pick[i],]
    if (i>1L) {
      prev <- q[,seq_len(i-1L),drop=FALSE]
      v <- v-drop(prev %*% crossprod(prev,v))
    }
    q[,i] <- v/sqrt(sum(v*v))
    dist <- dist-drop(x %*% q[,i])^2
    dist[pick[seq_len(i)]] <- -Inf
  }
  t(x[pick,,drop=FALSE])
}

# getAllPeaks delegates to these two native functions. A flat trace can
# have no maxima. Bypass fitpeaks only for that empty input.
call_curves <- function(curves,info,scans,span) {
  findpeaks <- getFromNamespace("findpeaks","alsace")
  fitpeaks <- getFromNamespace("fitpeaks","alsace")
  empty <- matrix(numeric(),0,6L,dimnames=list(NULL,c("rt","sd","FWHM","height","area","scan")))
  Map(function(cmat,s) lapply(seq_len(ncol(cmat)),function(j) {
    y <- cmat[,j]
    pos <- findpeaks(y,span=span)
    if (!length(pos)) return(empty)
    pk <- fitpeaks(y,pos)
    ok <- is.finite(rowSums(pk)) & pk[,"sd"]>.1 & pk[,"area"]>0
    pk <- pk[ok,,drop=FALSE]
    if (!nrow(pk)) return(empty)
    scan <- scans[as.integer(pk[,"rt"])]
    pk[,"rt"] <- s$time[scan]
    cbind(pk,scan=scan)
  }),curves,info)
}

align_calls <- function(peaks,maxdiff,relative_area) {
  stopifnot(length(peaks)>0L,!is.null(names(peaks)))
  for (k in seq_along(peaks[[1L]])) {
    areas <- lapply(peaks,function(x) x[[k]][,"area"])
    cutoff <- relative_area * max(c(0,unlist(areas,use.names=FALSE)))
    for (i in seq_along(peaks)) {
      p <- peaks[[i]][[k]]
      peaks[[i]][[k]] <- p[p[,"area"]>=cutoff,,drop=FALSE]
    }
  }
  tab <- alsace::getPeakTable(peaks,response="area",use.cor=FALSE,maxdiff=maxdiff)
  if (is.null(tab) || !nrow(tab)) return(list(calls=NULL,groups=NULL))
  rows <- vector("list",nrow(tab))
  for (g in seq_len(nrow(tab))) {
    k <- as.integer(tab[g,"Component"])
    cells <- which(tab[g,names(peaks)]>0)
    selected <- lapply(cells,function(i) {
      p <- peaks[[i]][[k]]
      idx <- which(p[,"area"]==tab[g,names(peaks)[i]])
      stopifnot(length(idx)>0L)
      p[idx[which.min(abs(p[idx,"rt"]-tab[g,"RT"]))],,drop=FALSE]
    })
    rows[[g]] <- data.frame(group=g,component=k,sample=names(peaks)[cells],
                            do.call(rbind,selected),row.names=NULL)
  }
  calls <- do.call(rbind,rows)
  groups <- data.frame(group=seq_len(nrow(tab)),component=as.integer(tab[,"Component"]),
    aligned_rt=tab[,"RT"],consensus_scan=as.numeric(tapply(calls$scan,factor(calls$group,levels=seq_len(nrow(tab))),median)))
  stopifnot(!anyDuplicated(calls[c("group","sample")]),!anyDuplicated(calls[c("sample","component","scan")]))
  list(calls=calls,groups=groups)
}

# alsace uses this ALS solver and OPA start. Keep a matrix even for a single factor.
unimodal_als <- function(y, initial, maxiter) {
  k <- ncol(initial)
  start <- lapply(y, function(m) m[, seq_len(k), drop=FALSE])
  utils::capture.output(fit <- ALS::als(PsiList=y, CList=start, S=initial,
    maxiter=maxiter, normS=.5, optS1st=FALSE, nonnegS=TRUE, nonnegC=TRUE,
    uniC=TRUE, baseline=FALSE))
  fit
}

shape_violation <- function(h) {
  apex <- which.max(h)
  if (h[apex] == 0) return(0)
  max(0, -diff(h[seq_len(apex)]), diff(h[apex:length(h)])) / h[apex]
}

fit_window <- function(index,plan,info,setting,destination,check_opa=FALSE) {
  win <- plan[index,]
  tm <- proc.time()[["elapsed"]]
  y <- lapply(info,read_window,first=win$start,last=win$end)
  diagn <- NMFbenchmarks::nmfRankDiagnostics(y,type="parallel_cor",
    permutations=setting$permutations,seed=setting$seed+index)
  k <- diagn$rank
  t_rank <- proc.time()[["elapsed"]]
  spectra <- NULL
  aligned <- list(calls=NULL,groups=NULL)
  iter <- 0L
  positive <- 0L
  violation <- 0
  t_opa <- t_fit <- t_rank
  if (k>0L) {
    initial <- opa_start(y,k)
    if (check_opa) {
      native <- alsace::opa(y,ncomp=k)
      stopifnot(isTRUE(all.equal(unname(native),unname(initial),tolerance=1e-8)))
    }
    t_opa <- proc.time()[["elapsed"]]
    fit <- unimodal_als(y,initial,setting$maxiter)
    iter <- fit$iter
    stopifnot(all(is.finite(fit$S)),all(vapply(fit$CList,function(c) all(is.finite(c)),TRUE)))
    scales <- colSums(fit$S)
    stopifnot(all(scales>0))
    spectra <- sweep(fit$S,2,scales,"/")
    curves <- lapply(fit$CList,function(c) sweep(c,2,scales,"*"))
    names(curves) <- names(info)
    positive <- sum(vapply(curves,function(h) sum(colSums(h)>0),integer(1)))
    violation <- max(vapply(curves,function(h) max(apply(h,2,shape_violation)),numeric(1)))
    stopifnot(violation < 1e-8)
    t_fit <- proc.time()[["elapsed"]]
    pk <- call_curves(curves,info,win$start:win$end,setting$span)
    aligned <- align_calls(pk,setting$maxdiff,setting$relative_area)
  }
  ans <- list(window=index,spectra=spectra,curves=if (k>0L) curves,aligned=aligned,
    summary=data.frame(window=index,rank=k,iterations=iter,groups=nrow(as.data.frame(aligned$groups)),
      calls=nrow(as.data.frame(aligned$calls)),rank_s=t_rank-tm,opa_s=t_opa-t_rank,
      als_s=t_fit-t_opa,peak_s=proc.time()[["elapsed"]]-t_fit,profiles=length(info)*k,
      positive_profiles=positive,max_shape_violation=violation),
    rank_eigen=diagn[c("singular","cutoff")])
  path <- file.path(destination,sprintf("window-%03d.rds",index))
  saveRDS(ans,path)
  ans$summary
}

plan_windows <- function(n,width,stride) {
  starts <- unique(c(seq.int(1L,n-width+1L,by=stride),n-width+1L))
  ends <- starts+width-1L
  centres <- (starts+ends)/2
  boundaries <- floor((head(centres,-1L)+tail(centres,-1L))/2)
  data.frame(window=seq_along(starts),start=starts,end=ends,
    core_start=c(1L,boundaries+1L),core_end=c(boundaries,n))
}

# Merge reciprocal spectral neighbours in adjacent windows. The two apices may
# shift between injections. Each source group participates in at most one pair.
merge_window_groups <- function(groups, peaks, spectra, plan) {
  ids <- groups$group_id
  ions <- sort(unique(unlist(lapply(spectra, function(s) s[, 1L]), use.names=FALSE)))
  normalized <- vapply(spectra, function(s) {
    v <- numeric(length(ions))
    v[match(s[, 1L], ions)] <- s[, 2L]
    v / sqrt(sum(v*v))
  }, numeric(length(ions)))
  dim(normalized) <- c(length(ions), length(ids))
  samples <- split(peaks$sample, factor(peaks$group_id, levels=ids))
  edges <- lapply(seq_len(nrow(plan)-1L), function(w) {
    a <- which(groups$window == w)
    b <- which(groups$window == w+1L)
    cosine <- crossprod(normalized[, a, drop=FALSE], normalized[, b, drop=FALSE])
    ij <- which(cosine >= .90, arr.ind=TRUE)
    if (!nrow(ij)) return(NULL)
    left <- a[ij[, 1L]]
    right <- b[ij[, 2L]]
    shared <- vapply(seq_along(left), function(i)
      length(intersect(samples[[left[i]]], samples[[right[i]]])), integer(1))
    data.frame(left, right, cosine=pmin(1, cosine[ij]), shared,
      gap=abs(groups$consensus_scan[left]-groups$consensus_scan[right]))
  })
  edges <- do.call(rbind, edges)
  target <- ids
  groups$partner_group <- NA_character_
  if (NROW(edges)) {
    row <- seq_len(nrow(edges))
    directions <- data.frame(from=c(edges$left, edges$right), to=c(edges$right, edges$left),
                             row=rep(row, 2))
    r <- directions$row
    best <- directions[order(directions$from, -edges$cosine[r], -edges$shared[r],
                             edges$gap[r], ids[directions$to]), ]
    votes <- tabulate(best$row[!duplicated(best$from)], nbins=nrow(edges))
    pairs <- edges[votes == 2L, ]
    target[pairs$right] <- ids[pairs$left]
    groups$partner_group[pairs$left] <- ids[pairs$right]
  }
  peaks$source_group <- peaks$group_id
  peaks$group_id <- target[match(peaks$source_group, ids)]

  # For coincident peaks use the interior fit. For conflicting apices the
  # larger fitted total-ion height selects the spectrum, area and profile together.
  key <- interaction(peaks$group_id, peaks$sample, drop=TRUE)
  repeated <- duplicated(key) | duplicated(key, fromLast=TRUE)
  distance <- pmin(peaks$scan-plan$start[peaks$window], plan$end[peaks$window]-peaks$scan)
  keep <- rep(TRUE, nrow(peaks))
  for (pair in split(which(repeated), droplevels(key[repeated]))) {
    stopifnot(length(pair)==2L)
    conflict <- abs(diff(peaks$scan[pair])) > .5*min(peaks$FWHM[pair])
    height <- if (conflict) peaks$height[pair] else c(0, 0)
    preference <- order(-height, -distance[pair], peaks$window[pair], peaks$id[pair])
    keep[pair[preference[2L]]] <- FALSE
  }
  peaks <- peaks[keep, , drop=FALSE]
  groups <- groups[ids == target, , drop=FALSE]
  members <- split(seq_len(nrow(peaks)), factor(peaks$group_id, levels=groups$group_id))
  groups$n_samples <- lengths(members)
  for (i in which(!is.na(groups$partner_group))) {
    at <- members[[i]]
    groups$aligned_rt[i] <- median(peaks$rt[at])
    groups$consensus_scan[i] <- median(peaks$scan[at])
  }
  stopifnot(all(groups$n_samples>0L), !anyDuplicated(peaks[c('group_id','sample')]))
  list(groups=groups, peaks=peaks)
}

# Assign each aligned group to the central region containing its median apex,
# then match the remaining groups across neighbouring windows.
assemble_windows <- function(directory,info,plan) {
  paths <- file.path(directory,"windows",sprintf("window-%03d.rds",plan$window))
  stopifnot(all(file.exists(paths)))
  results <- lapply(paths,readRDS)
  mass <- info[[1L]]$mass
  group_list <- peak_list <- spectra <- vector("list",length(paths))
  for (i in seq_along(results)) {
    item <- results[[i]]
    stopifnot(item$window==plan$window[i])
    g <- item$aligned$groups
    if (!nrow(as.data.frame(g))) next
    g <- g[g$consensus_scan>plan$core_start[i]-1 & g$consensus_scan<=plan$core_end[i],,drop=FALSE]
    if (!nrow(g)) next
    spectra[[i]] <- lapply(seq_len(ncol(item$spectra)),function(k) {
      s <- item$spectra[,k]
      stopifnot(all(is.finite(s)),min(s)>=-1e-10,abs(sum(s)-1)<1e-8)
      cbind(mass=mass[s>0],intensity=s[s>0])
    })
    g$window <- i
    g$key <- paste(i,g$group,sep="_")
    group_list[[i]] <- g
    p <- item$aligned$calls
    p <- p[p$group %in% g$group,,drop=FALSE]
    p$window <- i
    p$key <- paste(i,p$group,sep="_")
    peak_list[[i]] <- p
  }
  g <- do.call(rbind,group_list)
  p <- do.call(rbind,peak_list)
  stopifnot(nrow(g)>0L,nrow(p)>0L,!anyDuplicated(g$key))
  g <- g[order(g$aligned_rt,g$window,g$component,g$group),,drop=FALSE]
  g$group_id <- sprintf("G%05d",seq_len(nrow(g)))
  p <- p[order(p$sample,p$rt,p$window,p$component),,drop=FALSE]
  p$group_id <- g$group_id[match(p$key,g$key)]
  p$id <- as.character(ave(seq_len(nrow(p)),p$sample,FUN=seq_along))
  g$n_samples <- tabulate(match(p$group_id,g$group_id),nrow(g))
  rownames(g) <- rownames(p) <- NULL
  stopifnot(all(g$n_samples>=1L & g$n_samples<=length(info)),!anyNA(p$group_id),
            !anyDuplicated(p[c("sample","group_id")]),!anyDuplicated(p[c("sample","id")]),
            all(p$area>0 & p$height>0))
  for (name in names(info)) {
    s <- p[p$sample==name,]
    stopifnot(all(s$rt==info[[name]]$time[s$scan]))
  }
  spectra_by_group <- lapply(seq_len(nrow(g)),function(i) spectra[[g$window[i]]][[g$component[i]]])
  names(spectra_by_group) <- g$group_id
  merged <- merge_window_groups(g,p,spectra_by_group,plan)
  g <- merged$groups
  p <- merged$peaks
  peaks <- GCMSbenchmark:::peak_table(sample=p$sample,id=p$id,rt=p$rt,area=p$area,
    height=p$height,group=p$group_id)
  record <- GCMSbenchmark:::records(peaks,unname(spectra_by_group[p$source_group]),
    profiles=lapply(seq_len(nrow(p)),function(j) {
      i <- p$window[j]
      sample <- p$sample[j]
      scan <- plan$start[i]:plan$end[i]
      cbind(time=info[[sample]]$time[scan],intensity=results[[i]]$curves[[sample]][,p$component[j]])
    }),area_kind="integrated counts",profile_kind="component TIC",shared=nrow(g))
  record$tic_units <- TRUE
  record$alignment_ids <- g$group_id
  record$status <- "ok"
  record$message <- ""
  record$note <- "Unimodal windowed MCR-ALS, reciprocal adjacent-window spectral matching and native Gaussian-equivalent areas."
  record$native_area_kind <- "TIC-scaled alsace height and FWHM"
  record$rank_source <- "parallel_cor"
  write.csv(g,file.path(directory,"groups.csv"),row.names=FALSE)
  write.csv(p,file.path(directory,"peaks.csv"),row.names=FALSE)
  saveRDS(record,file.path(directory,"raw.rds"),compress=FALSE)
  data.frame(groups=nrow(g),calls=nrow(p))
}

# The rank test and every peak/alignment decision use the CDFs alone.
fitAlsaceWindows <- function(files, out, ncores, recipe) {
  start <- proc.time()[["elapsed"]]
  setting <- list(width=150L, stride=75L, permutations=19L, seed=50901L,
                  span=11L, relative_area=.01, maxdiff=.2, maxiter=100L)
  cache <- file.path(out, "cache")
  windows <- file.path(out, "windows")
  dir.create(cache, showWarnings=FALSE)
  dir.create(windows, showWarnings=FALSE)
  pool <- parallel::makePSOCKcluster(ncores, outfile=file.path(out,"workers.log"), useXDR=FALSE)
  on.exit(if (!is.null(pool)) parallel::stopCluster(pool))
  parallel::clusterCall(pool, function(libs, file) {
    .libPaths(libs)
    Sys.setenv(OPENBLAS_NUM_THREADS=1, GOTO_NUM_THREADS=1, MKL_NUM_THREADS=1, OMP_NUM_THREADS=1)
    for (pkg in c("alsace", "ALS", "NMFbenchmarks", "ncdf4", "ptw"))
      if (!requireNamespace(pkg, quietly=TRUE)) stop("Install ", pkg, " for the alsace benchmark.")
    sys.source(file, envir=.GlobalEnv)
    TRUE
  }, .libPaths(), recipe)
  info <- parallel::parLapplyLB(pool, files, prepare_sample, cache=cache)
  names(info) <- vapply(info,`[[`,"","id")
  n <- length(info[[1L]]$time)
  stopifnot(n>=setting$width, all(vapply(info,function(s)
    length(s$time)==n && identical(s$mass,info[[1L]]$mass),TRUE)))
  prep <- proc.time()[["elapsed"]]
  plan <- plan_windows(n, setting$width, setting$stride)
  write.csv(plan, file.path(out,"window-plan.csv"), row.names=FALSE)
  summaries <- parallel::parLapplyLB(pool, seq_len(nrow(plan)), fit_window,
    plan=plan, info=info, setting=setting, destination=windows, chunk.size=1L)
  parallel::stopCluster(pool)
  pool <- NULL
  fit <- proc.time()[["elapsed"]]
  write.csv(merge(plan,do.call(rbind,summaries),by="window"),file.path(out,"window-ranks.csv"),row.names=FALSE)
  assemble_windows(out, info, plan)
  end <- proc.time()[["elapsed"]]
  write.csv(data.frame(stage=c("prepare","window fits and alignment","stitch and export","total"),
    seconds=c(prep-start,fit-prep,end-fit,end-start)), file.path(out,"timing.csv"), row.names=FALSE)
  capture.output(sessionInfo(), file=file.path(out,"session-info.txt"))
  result <- readRDS(file.path(out,"raw.rds"))
  result$analysis <- result$total <- end-start
  invisible(result)
}
