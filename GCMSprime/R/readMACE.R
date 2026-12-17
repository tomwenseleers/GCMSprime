#' Download and import the MACE EI reference library
#'
#' Retrieve the conventional electron ionization spectra from Mass Spectra for
#' Chemical Ecology (MACE), Release 9. The separate Orbitrap file is excluded.
#'
#' @param cache_dir Directory for the original \code{04_MACE_r9.mspec} file.
#'   Created if needed. The default is the per-user GCMSprime cache.
#' @return An in-memory \code{GCMSlibrary} for \code{\link{librarySearch}} or \code{\link{gcmsDeco}}.
#' @details The first call downloads about 1.1 MB from TU Braunschweig.
#'   Subsequent calls reuse the file offline after checking the repository MD5.
#'   A mismatched file is left untouched. Move it aside or choose a new directory.
#'   For offline installation, copy the original file into \code{cache_dir}.
#'
#'   The 803 experimental spectra have 794 distinct full InChIKeys. The 424
#'   spectra with positive indices supply 469 phase-specific entries. The normalized metadata use the complete key
#'   for one record with two InChIKey fields. Original fields and contributor
#'   credits remain available via \code{libraryMetadata(x, raw = TRUE)}.
#'
#'   The repository lists CC BY-SA 4.0. Individual spectrum labels vary,
#'   including CC BY-NC-SA. Check the original terms before reuse.
#' @references Stefan Schulz and Anton Moellerke (2026).
#'   MACE - Mass Spectra for Chemical Ecology (Release 9).
#'   \doi{10.24355/dbbs.084-202608061011-0}.
#' @seealso \code{\link{readMSP}}, \code{\link{retentionIndices}}
#' @examples
#' \dontrun{
#' mace <- readMACE()
#' libraryMetadata(mace, which = 1L)
#' retentionIndices(mace, phase = "DB5")
#' }
#' @export
readMACE <- function(cache_dir = tools::R_user_dir("GCMSprime", "cache")) {
  if (!is.character(cache_dir) || length(cache_dir) != 1L ||
      is.na(cache_dir) || !nzchar(trimws(cache_dir)))
    stop("Supply a single cache directory.", call. = FALSE)
  importlib("MACE", cache_dir=cache_dir)
}

mace_file <- function(cache_dir, download = utils::download.file,
                      md5 = "185685b57383037cc303ba9521c3b95e") {
  name <- "04_MACE_r9.mspec"
  url <- paste0("https://leopard.tu-braunschweig.de/api/v2/objects/",
                "dbbs_mods_00080193/derivates/dbbs_derivate_00058143/contents/", name)
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(cache_dir)) stop("Cannot create MACE cache at ", cache_dir, call. = FALSE)
  path <- file.path(cache_dir, name)
  verify <- function(file) {
    if (!identical(unname(tools::md5sum(file)), md5))
      stop("MACE Release 9 checksum mismatch. Check the file or use a new cache directory: ",
           file, call. = FALSE)
  }
  if (file.exists(path)) {
    verify(path)
    return(path)
  }
  tmp <- tempfile("mace-", tmpdir = cache_dir)
  on.exit(unlink(tmp), add = TRUE)
  status <- download(url, tmp, mode = "wb", quiet = TRUE)
  if (status != 0L) stop("MACE download failed.", call. = FALSE)
  verify(tmp)
  if (!file.rename(tmp, path)) stop("Cannot save MACE file at ", path, call. = FALSE)
  path
}

mace_metadata <- function(lib) {
  # MACE stores unquoted key-value pairs in Comments, unlike MoNA.
  comments <- vapply(lib$fields, function(fields) paste(fields[tolower(names(fields))=="comments"], collapse=" "), character(1))
  extract <- function(pattern) {
    found <- grepl(pattern, comments, perl = TRUE)
    result <- rep(NA_character_, length(comments))
    result[found] <- sub(pattern, "\\1", comments[found], perl = TRUE)
    result
  }
  lib$metadata$smiles <- extract(".*\\bSmiles[=:]\\s*([^\\s]+).*")
  license <- extract(".*\\bLicense[=:]\\s*(CC[-_ ]BY(?:-NC)?(?:-SA)?).*")
  lib$metadata$license <- chartr("_ ", "--", license)
  # Retain both source fields, including the truncated key.
  valid <- "^[A-Z]{14}-[A-Z]{10}-[A-Z]$"
  for (i in which(!grepl(valid, lib$metadata$inchikey))) {
    fields <- lib$fields[[i]]
    keys <- fields[names(fields) == "InChIKey"]
    lib$metadata$inchikey[i] <- grep(valid, keys, value = TRUE)[1L]
  }
  lib
}
