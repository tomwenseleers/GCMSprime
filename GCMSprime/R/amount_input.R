# Read one fit at a time, keeping standard runs independent of the shared
# sample fit. The original CDF stem can contain commas lost in a batch ID.
amount_inputs <- function(x, deco = NULL) {
  if (inherits(x, "GCMSdeco")) x <- list(x)
  if (inherits(x, "GCMSbatch")) {
    id <- x$samples$sample_id
    files <- x$samples$cdf_file
    read <- function(i) readRDS(x$paths[i])
  } else if (is.list(x) && length(x) && all(vapply(x, inherits, TRUE, "GCMSdeco"))) {
    files <- vapply(x, function(z) z$cdf_file, "")
    id <- vapply(x, function(z) z$sample_name, "")
    read <- function(i) x[[i]]
  } else if (is.character(x) && !is.null(deco)) {
    if (length(x) == 1L && dir.exists(x))
      x <- list.files(x, "[.]cdf$", full.names = TRUE, ignore.case = TRUE)
    if (!length(x) || any(!file.exists(x) | !grepl("[.]cdf$", x, ignore.case = TRUE)))
      stop("Supply existing standard CDFs or a directory of standard CDFs.")
    managed <- c("cdf_file","msp_file","xlsx_file","output_dir","sample_name","library","search")
    allowed <- setdiff(names(formals(gcmsDeco)), managed)
    if (!is.list(deco) || length(names(deco)) != length(deco) ||
        anyDuplicated(names(deco)) || any(!names(deco) %in% allowed))
      stop("Use named gcmsDeco fitting arguments in deco.")
    files <- normalizePath(x, winslash = "/")
    id <- tools::file_path_sans_ext(basename(files))
    read <- function(i) {
      msp <- tempfile(fileext = ".msp")
      on.exit(unlink(msp))
      do.call(gcmsDeco, c(list(cdf_file = files[i], msp_file = msp), deco))
    }
  } else stop("Supply a GCMSdeco fit, a list of fits or a GCMSbatch object.")
  if (anyDuplicated(files)) stop("Each run must be supplied only once.")
  if (anyDuplicated(id)) id <- files
  list(id = unname(id), files = unname(files), read = read)
}

amount_samples <- function(x) {
  runs <- amount_inputs(x)
  tables <- lapply(seq_along(runs$id), function(i) {
    peaks <- runs$read(i)$compounds
    peaks$sample <- rep(runs$id[i], nrow(peaks))
    peaks
  })
  fields <- unique(unlist(lapply(tables, names)))
  tables <- lapply(tables, function(d) {
    for (field in setdiff(fields, names(d))) d[[field]] <- rep(NA, nrow(d))
    d
  })
  d <- do.call(rbind, tables)
  # Include runs with no detected peaks when indexing per-sample volumes.
  attr(d, "run_ids") <- runs$id
  d
}

amount_filenames <- function(files) {
  files <- gsub("[\u00b5\u03bc](?=[gGlL])", "u", enc2utf8(files), perl = TRUE)
  stem <- sub("[.]cdf$", "", basename(files), ignore.case = TRUE)
  # A volume label is never a concentration. Ignore these tokens for name
  # matching too. Volumes used in the model come from the injection metadata.
  volume <- "(?<![[:alnum:].,])[0-9]+(?:[.,][0-9]+)?[ _]*[num]?l(?=$|[ _-])"
  stem <- gsub(volume, " ", stem, perl = TRUE, ignore.case = TRUE)
  stem <- sub("[ _-]+$", "", stem)
  # Autosamplers often append YYMMDDhhmmss or YYYYMMDDhhmmss.
  stem <- sub("[ _-]+[0-9]{12}(?:[0-9]{2})?$", "", stem, perl = TRUE)
  stem <- sub("[ _-]+(?:rep(?:licate)?|r)[ _-]*[0-9]+$", "", stem,
              ignore.case = TRUE, perl = TRUE)
  # Exclude integer sample numbers, dates and chemical locants such as 2,3-.
  number <- paste0("(?<![0-9.,])(?![1-9][0-9]*,[0-9]+-[[:alpha:]])",
                   "(?:[0-9]+[.,][0-9]+(?:[eE][+-]?[0-9]+)?|",
                   "[0-9]+[eE][+-]?[0-9]+|[0-9]+(?=[ _]*[uU][gG]))")
  units <- "(?:[ _]*ug(?:[ _.-]*(?:per[ _.-]*)?ul(?:-1)?)?)?"
  token <- paste0(number, units, "(?=$|[ _-])")
  hits <- regmatches(stem, gregexpr(token, stem, perl = TRUE, ignore.case = TRUE))
  # Reject incompatible unit labels rather than shifting a calibration
  # by orders of magnitude.
  other <- paste0("(?:^|[0-9 _-])(?:[nmp]g|ppm|ppb|ug[ _.-]*(?:per[ _.-]*)?m?l)",
                  "(?:$|[ _.-]|[mu]?l)")
  one <- lengths(hits) == 1L & !grepl(other, stem, ignore.case = TRUE, perl = TRUE)
  label <- stem
  label[!one & lengths(hits) > 0L] <- NA_character_
  conc <- rep(NA_real_, length(files))
  if (any(one)) {
    value <- sub("[ _]*ug.*$", "", unlist(hits[one]), ignore.case = TRUE)
    conc[one] <- as.numeric(sub(",", ".", value, fixed = TRUE))
    label[one] <- sub(token, " ", stem[one], perl = TRUE, ignore.case = TRUE)
  }
  label <- gsub("^[ _-]+|[ _-]+$", "", label)
  label <- gsub("[_[:space:]]+", " ", label)
  label[!nzchar(label)] <- NA_character_
  data.frame(concentration = conc, analyte = label)
}

amount_carbon <- function(name) {
  alkane <- c("heptane","octane","nonane","decane","undecane","dodecane",
              "tridecane","tetradecane","pentadecane","hexadecane","heptadecane",
              "octadecane","nonadecane","eicosane","heneicosane","docosane",
              "tricosane","tetracosane","pentacosane","hexacosane","heptacosane",
              "octacosane","nonacosane","triacontane","hentriacontane","dotriacontane",
              "tritriacontane","tetratriacontane","pentatriacontane","hexatriacontane",
              "heptatriacontane","octatriacontane","nonatriacontane","tetracontane")
  label <- sub("^n(?:[- ]|(?=c[0-9]))", "", amount_id(name), perl = TRUE)
  label <- sub("^icosane$", "eicosane", label)
  carbon <- match(label, alkane) + 6L
  short <- which(grepl("^c[0-9]+$", label))
  carbon[short] <- as.integer(sub("^c", "", label[short]))
  carbon
}
