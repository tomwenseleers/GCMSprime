# Run in a scratch directory with the files written by make_queries.py.
args <- commandArgs(trailingOnly = TRUE)
dir <- normalizePath(args[1L], winslash="/")
s <- file.path(dir, "part00.sqlite")
q <- matrix(readBin("q.f32", "numeric", 518L * 12288L, 4L), 518L)
ri <- readBin("ri.f64", "numeric", ncol(q), 8L)
stopifnot(length(ri)==ncol(q))
getPool <- function(x,y,w,b) GCMSprime:::icicle_shortlist_cpp(x, y, s, sub("sqlite$","idx",s),0L,
    300, 3L, c(0L,0L,1L,1L,4L), b, 12L, if(length(w)) 0 else .03,w,300,0,0L)
stopifnot(args[2L] %in% c('priority','final'))
if (args[2L]=="priority") {
  w <- numeric()
  budget <- c(60L,40L,60L,20L)
} else {
  w <- scan("priority.txt",quiet=TRUE)
  budget <- c(64L,8L,8L,4L)
}
con <- file(paste0(args[2L],".i32"),"wb")
for (i in seq(1L,ncol(q),by=1024L)) {
  ix <- i:min(i+1023L,ncol(q))
  a <- getPool(q[,ix,drop=FALSE],ri[ix],w,budget)
  writeBin(as.integer(rbind(ix[a$hits$query]-1L,a$locator[,"rid"])),con,size=4L)
  cat(max(ix),length(a$hits$query),a$seconds,"\n")
  flush.console()
}
close(con)
