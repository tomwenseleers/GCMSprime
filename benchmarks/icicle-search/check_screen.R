# Run with Rscript --vanilla using an installed GCMSprime.
# Synthetic tests only. No external files or internet access are required.
# Exercise the compiled screen, query chunk boundaries and parallel retrieval.
# The matrix comparison tests filtering before any shortlist size limits.
library(GCMSprime)
stopifnot(packageVersion("GCMSprime")>="0.1.0.9025")
dir <- tempfile("GCMSprime_test_")
dir.create(dir)
set.seed(100838L)
spectra <- function(n) {
  x <- matrix(0,518L,n)
  for(i in seq_len(n)) {
    j <- sample(c(1:18,19:518),sample(1:22,1),prob=c(rep(16,18),rep(1,500)))
    x[j,i] <- sample(seq_len(20),length(j),replace=TRUE)
  }
  x
}
nref <- 187L
n <- 2061L
ref <- spectra(nref)
x <- spectra(n)
x[,1:nref] <- ref
# Ties in intensity, exact band boundaries, mass range endpoints and duplicates.
x[,n-1L] <- x[,n] <- ref[,1]
y <- sample(750:1850,nref,replace=TRUE)
y[2:6] <- 0L
y[1] <- 1400L
ri <- sample(200:2500,n,replace=TRUE)
ri[1:19] <- 1400+c(0,15,-15,60,-60,100,-100,150,-150,300,-300,600,-600,61,-61,301,-301,601,-601)
k <- paste0(strrep("Q",12),LETTERS[1+(seq_len(nref)-1)%/%26],LETTERS[1+(seq_len(nref)-1)%%26])
f <- GCMSprime:::icicle_paths(dir,0L)
GCMSprime:::icicle_write_cpp(f$files,f$indexes,0L,0L,nref,ref,rbind(y,ifelse(y,40,0))*1e5,k,rep("C",nref),4L)
idx <- openICICLE(dir)
strong <- function(x,w) apply(x,2,function(z){
  v <- order(-z,seq_along(z)); seq_along(z) %in% head(v[z[v]>0],w)
})
high <- function(z) apply(z,2,function(v)max(which(v>0)))
d <- abs(outer(ri,y,"-"))
strong_match <- crossprod(strong(x,3L)*1,strong(ref,5L)*1)>0
mass <- abs(outer(high(x),high(ref),"-"))
noRI <- matrix(y==0L,n,nref,byrow=TRUE)
for(p in c("simple","balanced","fast","sensitive","extended")) {
  setting <- GCMSprime:::icicle_settings(p)
  either <- strong_match | mass<=if(p=="simple")2L else 4L
  both <- strong_match & mass<=4L
  direct <- switch(p,
     simple=d<=150 & either,
     balanced=d<=15 | (d<=100 & either) | (d<=600 & both),
     fast=(d<=60 & either) | (d<=300 & both),
     d<=15 | (d<=150 & either) | (d<=600 & both))
  direct[noRI] <- if (p=="simple") FALSE else either[noRI]
  S <- t(x)
  a <- searchICICLE(S,ri=ri,index=idx,preset=p,ncores=4L,n_matches=20L,audit=TRUE)
  b <- searchICICLE(S,ri=ri,index=idx,preset=p,ncores=1L,n_matches=20L,audit=TRUE)
  j <- a$candidates
  stopifnot(identical(a$matches,b$matches),identical(j,b$candidates),identical(a$evidence,b$evidence),
    sum(direct)==a$counts[["kept_pairs"]],all(direct[cbind(j$query,j$library_id)]),
    identical(sort(unique(j$query)), which(rowSums(direct)>0)),
    identical(a$queries$status, ifelse(rowSums(direct)>0,"matched","no_eligible_reference")))
  # Disable shortlist pruning for the exact comparison of every pair.
  truth <- GCMSprime:::icicle_shortlist_cpp(x,ri,idx$files,idx$indexes,0L,setting$outer,3L,
       c(0L,0L,1L,1L,as.integer(setting$high)),c(nref,0,0,0),4L,0,GCMSprime:::icicle_weights()$priority,
       setting$inner,setting$bypass,setting$missing)
  ok <- matrix(FALSE,n,nref)
  ok[cbind(truth$hits$query,truth$locator[,"rid"]+1L)] <- TRUE
  stopifnot(identical(ok,direct))
  cat(p,n*nref,"comparisons",sum(direct),"eligible",nrow(j),"shortlisted, exact screen agreement\n")
}
cat("Passed independent screen and large-batch checks on",R.version.string,"\n")
