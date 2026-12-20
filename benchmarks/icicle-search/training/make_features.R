# Compute the 20 spectral covariates on hard negatives and the simulated source.
args <- commandArgs(trailingOnly = TRUE)
dir <- normalizePath(args[1L], winslash="/")
s <- file.path(dir, "part00.sqlite")
q <- matrix(readBin("q.f32", "numeric", 518L * 12288L, 4L), 518L)
ri <- readBin("ri.f64", "numeric", ncol(q), 8L)
idf <- readBin("idf.f64","numeric",518L,8L)
t <- readBin("addresses.i32", "integer", file.size("addresses.i32") %/% 4)
a <- t(matrix(t,8))
stopifnot(nrow(a)>12288, ncol(a)==8)
con <- file("features.f32","wb")
for (i in seq(1L,nrow(a),by=60000L)) {
  ix <- i:min(i+59999L,nrow(a))
  u <- a[ix,-1,drop=FALSE]
  j <- !duplicated(u[,1])
  jj <- match(u[,1],u[j,1])
  ids <- u[j,,drop=FALSE]
  v <- GCMSprime:::icicle_fetch_cpp(ids,s,0L,12L,TRUE)
  h <- GCMSprime:::icicle_rank_cpp(q, ri, v$raw,ids,a[ix,1]+1L,jj,c(idf,numeric(20)),12L,TRUE)
  writeBin(as.numeric(h[-(1:7),,drop=FALSE]),con,size=4L)
  cat(max(ix),length(ix),"\n")
  flush.console()
}
close(con)
