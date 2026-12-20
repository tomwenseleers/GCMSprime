icicle_directory <- function(cache_dir=tools::R_user_dir("GCMSprime", "cache")) {
  getOption("GCMSprime.icicle_dir", file.path(cache_dir, "icicle-index"))
}

icicle_parts <- function(parts) {
  if (identical(parts, "all")) return(0:9)
  sort(as.integer(sub("^part", "", library_parts("icicle", parts, NULL, NULL))))
}

icicle_paths <- function(index_dir, parts) {
  stem <- file.path(index_dir, sprintf("part%02d", parts))
  list(files=enc2utf8(paste0(stem, ".sqlite")), indexes=enc2utf8(paste0(stem, ".idx")))
}

icicle_directory_check <- function(index_dir) {
  if (!is.character(index_dir) || length(index_dir)!=1L || is.na(index_dir) ||
      !nzchar(trimws(index_dir))) stop("Supply one ICICLE index directory.", call.=FALSE)
  if (.Platform$endian!="little")
    stop("ICICLE indexes require a little-endian machine.", call.=FALSE)
  normalizePath(path.expand(index_dir), winslash="/", mustWork=FALSE)
}

# Each completed SQLite file is paired with an index. A broken or half-written
# pair must never silently become a smaller collection in subsequent searches.
icicle_existing <- function(paths) {
  a <- file.exists(paths$files)
  b <- file.exists(paths$indexes)
  dirty <- Reduce("|",lapply(c("-journal","-wal","-shm"),function(ext)
    file.exists(paste0(paths$files,ext))))
  bad <- which(xor(a,b) | dirty)
  if (length(bad))
    stop("Incomplete or open ICICLE part at ",paths$files[bad[1L]],
         ". Close any writer and use a complete pair or rebuild in a fresh directory.",
         call.=FALSE)
  a
}

# Write both temporary files next to their final paths. Publish a part only
# after the complete pair passes the same checks as a reopened index.
icicle_build_part <- function(file, sidecar, part, index_dir, ncores, quiet=FALSE,
                               chunk=16384L) {
  paths <- icicle_paths(index_dir,part)
  if (icicle_existing(paths)) stop("ICICLE part already exists.")
  lock <- paste0(paths$files,".lock")
  if (!dir.create(lock,showWarnings=FALSE))
    stop("Cannot lock ",lock,". Check for an active setup or use a new directory.")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  db <- tempfile("icicle-",tmpdir=lock,fileext=".sqlite")
  idx <- sub("[.]sqlite$",".idx",db)
  h <- hdf5r::H5File$new(file,mode="r")
  on.exit(h$close_all(),add=TRUE)
  a <- hdf5r::H5File$new(sidecar,mode="r")
  on.exit(a$close_all(),add=TRUE)
  if (!all(c("intensities","inchikey14","smiles") %in% names(h)) ||
      icicle_first_mass(h)!=0L) stop("Expected an official zero-based ICICLE file.")
  y <- h[["intensities"]]
  keys <- h[["inchikey14"]]
  smiles <- h[["smiles"]]
  dims <- y$dims
  if (length(dims)!=2L || dims[1L]!=750 || dims[2L]<1 || dims[2L]>1e7 ||
      !isTRUE(keys$dims==dims[2L]) || !isTRUE(smiles$dims==dims[2L]))
    stop("Incompatible ICICLE spectrum or annotation dimensions.")
  n <- as.integer(dims[2L])
  key_reader <- icicle_key_reader(keys)
  ri_reader <- icicle_ri_reader(a,sprintf("part%02d",part),n,db5=TRUE)
  last <- -1L
  for (start in seq.int(1L,n,by=chunk)) {
    rows <- start:min(n,start+chunk-1L)
    key <- key_reader(rows)
    pred <- ri_reader(rows,key)
    # Row one represents m/z 0. Keep m/z 33 through 550, inclusive.
    icicle_write_cpp(enc2utf8(db),enc2utf8(idx),part,start-1L,n,
                     y[34:551,rows,drop=FALSE],pred,key,as.character(smiles[rows]),ncores)
    progress <- floor(10*max(rows)/n)
    if (!quiet && progress!=last) {
      message(sprintf("ICICLE part %02d   %d%%",part,10*progress))
      last <- progress
    }
  }
  stopifnot(icicle_check_cpp(enc2utf8(db),enc2utf8(idx),part)==n)
  if (icicle_existing(paths) || !file.rename(db,paths$files))
    stop("Could not install the SQLite part.")
  if (!file.rename(idx,paths$indexes)) {
    file.rename(paths$files, db)
    stop("Could not install the compact ICICLE index.")
  }
  invisible(n)
}

#' Set up or reopen an indexed ICICLE spectral library
#'
#' Download and index the requested ICICLE EI predictions and matching
#' GCMSprime retention indices once. Reopen the index in a later R session
#' without downloading or converting any data. Run \code{exampleICICLE()}
#' for an offline example with the first 256 predictions from part 00.
#' @md
#'
#' @param parts Zero-based part numbers, for example \code{0} or \code{0:9}.
#'   The string \code{"all"} selects all ten parts. \code{openICICLE()} uses
#'   every locally indexed part when \code{parts = NULL}.
#' @param cache_dir Folder for the original HDF5 downloads. This is the same
#'   cache used by [importlib()].
#' @param index_dir Directory for paired SQLite and compact index files.
#'   Defaults to the \code{icicle-index} subdirectory of the GCMSprime cache.
#'   Set \code{options(GCMSprime.icicle_dir = "...")} to use a different drive.
#' @param ncores Number of native threads for building the index.
#' @param quiet Suppress setup progress messages.
#' @return An \code{ICICLEindex} containing paths, part numbers and record
#'   counts. Pass it to [searchICICLE()] or [librarySearch()].
#' @details
#' The default builds part 00 only. Allow about 24 GB of free disk space
#' for this part or 230 GB for all ten parts including the source downloads.
#' Setup requires the optional package \pkg{hdf5r}. Searching an existing
#' index uses compiled code included with GCMSprime. No Python installation,
#' spectral prediction model, internet connection or original HDF5 files are
#' needed for a search. Keep both files of each indexed part together.
#'
#' Each part is verified before use. If setup is interrupted, rerun the same
#' command to reuse completed parts. A shorter selection of parts searches
#' a smaller set of structures. The index covers nominal m/z 33 to 550 and
#' DB-5-family retention indices. Use [importlib()] for custom mass ranges
#' or other column classes.
#' @references
#' Lederbauer M, Wang R and Coley CW (2026). Fragment-Grounded Neural
#' Simulation of Electron Ionization Mass Spectra at Library Scale.
#' \doi{10.1021/acs.analchem.6c06136}. Predictions at
#' \doi{10.5281/zenodo.22854374}.
#' @examples
#' db <- exampleICICLE()
#' sum(db$rows)
#' \dontrun{
#' install.packages("hdf5r")
#' db <- setupICICLE()            # first part, once
#' db <- openICICLE()             # later, offline
#' db <- setupICICLE(parts=0:9)   # optional full library
#' }
#' @export
setupICICLE <- function(parts=0L, cache_dir=tools::R_user_dir("GCMSprime","cache"),
                        index_dir=icicle_directory(cache_dir), ncores=NULL, quiet=FALSE) {
  parts <- icicle_parts(parts)
  if (!is.logical(quiet) || length(quiet)!=1L || is.na(quiet))
    stop("quiet must be TRUE or FALSE.")
  index_dir <- icicle_directory_check(index_dir)
  if (!dir.exists(index_dir) && !dir.create(index_dir,recursive=TRUE,showWarnings=FALSE))
    stop("Cannot create the ICICLE index directory.")
  ncores <- GCMS_threads(ncores)
  paths <- icicle_paths(index_dir,parts)
  done <- icicle_existing(paths)
  if (any(done)) openICICLE(index_dir,parts[done])
  if (!all(done) && !requireNamespace("hdf5r",quietly=TRUE))
    stop('Install hdf5r once with install.packages("hdf5r") to set up ICICLE.',call.=FALSE)
  for (k in parts[!done]) {
    if (!quiet) message(sprintf("Preparing ICICLE part %02d in %s",k,index_dir))
    file <- importlib("ICICLE",icicle_parts=k,icicle_ri=TRUE,
                      download_only=TRUE,cache_dir=cache_dir)
    icicle_build_part(file[[1L]],attr(file,"icicle_ri")[[1L]],k,index_dir,ncores,quiet)
  }
  openICICLE(index_dir,parts)
}

#' @rdname setupICICLE
#' @export
openICICLE <- function(index_dir=icicle_directory(), parts=NULL) {
  index_dir <- icicle_directory_check(index_dir)
  if (is.null(parts)) {
    all <- icicle_paths(index_dir,0:9)
    parts <- (0:9)[file.exists(all$files)|file.exists(all$indexes)]
  } else parts <- icicle_parts(parts)
  paths <- icicle_paths(index_dir,parts)
  if (!length(parts) || !all(icicle_existing(paths)))
    stop("No complete index for the requested ICICLE parts in ",index_dir,
         ". Run setupICICLE() once or supply the existing index_dir.",call.=FALSE)
  rows <- icicle_check_cpp(paths$files,paths$indexes,parts)
  structure(c(paths,list(parts=parts,rows=rows,index_dir=index_dir)),class="ICICLEindex")
}

#' @rdname setupICICLE
#' @export
exampleICICLE <- function() {
  openICICLE(system.file("icicle","example",package="GCMSprime",mustWork=TRUE),0L)
}

#' @rdname setupICICLE
#' @param x An ICICLE index.
#' @param ... Additional print arguments.
#' @method print ICICLEindex
#' @export
print.ICICLEindex <- function(x,...) {
  n <- length(x$parts)
  cat("ICICLE  ",format(sum(x$rows),big.mark=",",scientific=FALSE),
      " spectra across ",n,if (n==1L) " part" else " parts",
      " for DB-5\n",x$index_dir,"\n",sep="")
  invisible(x)
}
