ri_model_name <- "GCMSprime-PubChem-v1.npz"
ri_model_label <- "GCMSprime PubChem v1"
ri_model_url <- paste0("https://github.com/tomwenseleers/GCMSprime/releases/download/",
                       "v0.1.0.9022/", ri_model_name)

ri_single_path <- function(x, arg) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(trimws(x)) ||
      grepl("[\r\n]", x))
    stop("Supply one path for ", arg, ".", call. = FALSE)
  path.expand(x)
}

ri_model_paths <- function(cache_dir) {
  dir <- file.path(ri_single_path(cache_dir, "cache_dir"), "ri-models")
  env <- file.path(dir, "rdkit-2024.09.6-numpy-1.26.4")
  py <- if (.Platform$OS.type == "windows") "Scripts/python.exe" else "bin/python"
  list(dir = dir, env = env, python = file.path(env, py),
       model_file = file.path(dir, ri_model_name))
}

ri_run <- function(cmd, args, context) {
  # Pass paths as individual arguments. Structure strings never go on the command line.
  result <- tryCatch(
    suppressWarnings(system2(cmd, vapply(args, shQuote, "", USE.NAMES = FALSE),
                             stdout = TRUE, stderr = TRUE)),
    error = function(e) stop(context, ". ", conditionMessage(e), call. = FALSE)
  )
  if (!is.null(attr(result, "status")))
    stop(context, ". ", paste(utils::tail(result, 6L), collapse = "\n"), call. = FALSE)
  result
}

ri_call_python <- function(python, args) {
  script <- system.file("python", "predict_ri.py", package = "GCMSprime", mustWork = TRUE)
  ri_run(ri_single_path(python, "python"), c("-I", "-B", script, args),
         "RI prediction failed. See setupRI()")
}

ri_find_python <- function(python) {
  if (!is.null(python)) {
    choices <- ri_single_path(python, "python")
  } else {
    # Prefer an installed standalone CPython. Never fetch an interpreter here.
    choices <- unname(Sys.which(c("python3.11", "python3.12", "python3.10",
                                 "python3", "python")))
    if (.Platform$OS.type == "windows") {
      choices <- choices[!grepl("WindowsApps[/\\\\]", choices, ignore.case = TRUE)]
      home <- Sys.getenv("LOCALAPPDATA")
      if (nzchar(home))
        choices <- c(file.path(home, "Programs", "Python",
                               paste0("Python", c("311", "312", "310")), "python.exe"), choices)
    }
    uv <- Sys.which("uv")
    if (nzchar(uv)) {
      versions <- c("3.11", "3.12", "3.10")
      found <- lapply(versions, function(ver) {
        tryCatch(ri_run(uv, c("python", "find", "--offline", "--no-project", ver),
                        "Python lookup failed"), error = function(e) character())
      })
      choices <- c(unlist(found, use.names = FALSE), choices)
    }
  }
  for (candidate in unique(choices[nzchar(choices)])) {
    if (!file.exists(candidate)) candidate <- unname(Sys.which(candidate))
    if (!nzchar(candidate) || !file.exists(candidate) || dir.exists(candidate)) next
    version <- tryCatch(
      ri_run(candidate, c("-I", "-B", "-c",
        "import sys, venv, ensurepip; print(sys.version_info[:2])"), "Python check failed"),
      error = function(e) character())
    if (any(version %in% c("(3, 10)", "(3, 11)", "(3, 12)"))) return(candidate)
  }
  stop("Supply python = with the path to Python 3.10, 3.11 or 3.12 ",
       "including venv and pip. Python 3.11 is recommended.", call. = FALSE)
}

ri_setup_python <- function(paths, python, install) {
  if (!install) {
    py <- if (is.null(python)) paths$python else python
    ri_call_python(py, "--check")
    return(py)
  }
  py <- paths$python
  if (file.exists(py) && isTRUE(tryCatch({
    ri_call_python(py, "--check")
    TRUE
  }, error = function(e) FALSE))) return(py)
  base <- ri_find_python(python)
  if (dir.exists(paths$env))
    stop("An incomplete environment exists at ", paths$env,
         ". Use another cache_dir or select a working interpreter with install = FALSE.")
  # Retain the final environment path because venv launchers embed it.
  if (!dir.create(paths$env)) stop("Cannot create the Python environment.")
  complete <- FALSE
  on.exit(if (!complete) unlink(paths$env, recursive = TRUE, expand = FALSE))
  message("Creating a separate Python environment for RI prediction.")
  ri_run(base, c("-I", "-B", "-m", "venv", paths$env), "Cannot create a virtual environment")
  if (!file.exists(py) || !file.exists(file.path(paths$env, "pyvenv.cfg")))
    stop("Python did not create the expected virtual environment.")
  ri_run(py, c("-I", "-B", "-m", "pip", "--require-virtualenv",
               "--disable-pip-version-check", "--no-input", "install", "--only-binary=:all:",
               "numpy==1.26.4", "rdkit==2024.9.6"), "Cannot install the RI dependencies")
  ri_call_python(py, "--check")
  complete <- TRUE
  py
}

#' Set up local structure-based retention-index prediction
#'
#' Prepare the optional CPU model for \code{\link{predictRI}}. Run this once
#' per cache. Neither GCMSprime installation nor library import runs this step.
#'
#' @param python Path to Python 3.10, 3.11 (recommended) or 3.12. With
#'   \code{install = TRUE}, this interpreter creates a separate virtual
#'   environment. By default GCMSprime looks for an installed interpreter,
#'   including local Python installations managed by uv.
#' @param model_file Optional local copy of \code{GCMSprime-PubChem-v1.npz}.
#'   Otherwise download the versioned model from the GCMSprime release on
#'   GitHub. A verified cached copy is reused.
#' @param cache_dir Writable user cache, also used by \code{\link{predictRI}}.
#' @param install Create an isolated environment if necessary and install
#'   NumPy 1.26.4 and RDKit 2024.09.6 (which also installs Pillow).
#'   Use \code{FALSE} to check an already prepared environment. In that case
#'   pass the same \code{python} path to \code{\link{predictRI}}.
#' @return Invisibly, a list with \code{python} and \code{model_file} paths.
#' @details The model (72.3 MB) contains only numerical inference parameters
#'   and feature definitions. The predictor checks the SHA-256 digest and
#'   performs local CPU inference. Setup also tests an n-octane prediction.
#'   A preconfigured interpreter and a local model file allow offline setup.
#'   No Python packages are installed into the supplied interpreter.
#' @examples
#' \dontrun{
#' setupRI()
#' predictRI(smiles = "CCCCCCCC")
#' }
#' @export
setupRI <- function(python = NULL, model_file = NULL,
                    cache_dir = tools::R_user_dir("GCMSprime", "cache"),
                    install = TRUE) {
  if (!is.logical(install) || length(install) != 1L || is.na(install))
    stop("Use TRUE or FALSE for install.")
  paths <- ri_model_paths(cache_dir)
  if (!is.null(model_file)) {
    model_file <- ri_single_path(model_file, "model_file")
    if (!file.exists(model_file) || dir.exists(model_file)) stop("Model file does not exist.")
  }
  if (!dir.exists(paths$dir)) dir.create(paths$dir, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(paths$dir)) stop("Cannot create the RI cache.")
  py <- ri_setup_python(paths, python, install)
  model <- paths$model_file
  if (!file.exists(model)) {
    staged <- tempfile("ri-weights-", tmpdir = paths$dir, fileext = ".npz")
    on.exit(unlink(staged), add = TRUE)
    if (is.null(model_file)) {
      message("Downloading the GCMSprime PubChem RI model (72.3 MB).")
      library_download(ri_model_url, staged)
    } else if (!file.copy(model_file, staged)) stop("Cannot stage the RI model.")
    check <- ri_call_python(py, c("--check", "--model", staged))
    if (file.exists(model) || !file.rename(staged, model))
      stop("Cannot publish the verified RI model in the cache.")
  } else {
    check <- ri_call_python(py, c("--check", "--model", model))
  }
  message(paste(check, collapse = "\n"))
  invisible(list(python = py, model_file = model))
}
