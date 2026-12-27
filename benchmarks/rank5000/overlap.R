# Optional diagnostic after score.py, using only the files in the scored output.
# Rscript benchmarks/rank5000/overlap.R path/to/scored/output
# The generating spectra enter only this diagnostic and the evaluation.
# No matches, fitted factors or peak areas are changed.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[1L], mustWork = TRUE)
load_csv <- function(name) read.csv(file.path(root, name))
read_mat <- function(name) {
  path <- file.path(root, name)
  n <- file.size(path) / 8
  stopifnot(n %% 550 == 0L)
  x <- matrix(readBin(path, "double", n, endian = "little"),
              ncol = 550L, byrow = TRUE)
  stopifnot(all(is.finite(x)), all(x >= 0), all(rowSums(x) > 0))
  x / rowSums(x)
}
reference <- load_csv("scoring/references.csv")
truth <- load_csv("scoring/occurrences.csv")
matches <- load_csv("matches.csv")
calls <- load_csv("calls.csv")
unmatched <- load_csv("unmatched.csv")
spectra <- read_mat("scoring/reference.f64")
fitted <- read_mat("P.bin")
stopifnot(nrow(reference) == nrow(spectra))
key <- function(sample, id) paste(sample, id, sep = "/")
miss <- !key(truth$sample, truth$id) %in% key(matches$sample, matches$truth_id)
missed <- truth[miss, c("sample", "id")]
write.csv(missed, file.path(root, "missed.csv"), row.names = FALSE)

# For each unmatched call take the two highest spectral cosines within
# the scoring RI window, irrespective of occurrence in this injection.
# For unit-sum spectra a, b and y, project y onto a + w(b-a), 0 <= w <= 1.
cosine <- function(x, y) sum(x*y) / sqrt(sum(x^2)*sum(y^2))
assess <- function(i) {
  h <- unmatched[i, ]
  y <- fitted[h$factor, ]
  v <- which(abs(reference$ri - h$ri) <= 30)
  if (length(v) < 2L) return(NULL)
  sc <- as.vector(spectra[v, , drop = FALSE] %*% y) /
    sqrt(rowSums(spectra[v, , drop = FALSE]^2) * sum(y^2))
  top <- order(-sc, v)[1:2]
  j <- v[top]
  ids <- reference$id[j]
  a <- spectra[j[1L], ]
  d <- spectra[j[2L], ] - a
  w <- if (sum(d*d) > 0) min(1, max(0, sum((y-a)*d) / sum(d*d))) else 0
  # The local area includes the unmatched call, plus the credited detections
  # of the two references in that sample. Only compare if both are present.
  targets <- truth[truth$sample == h$sample & truth$id %in% ids, ]
  paired <- matches$sample == h$sample & matches$truth_id %in% ids
  local <- calls$sample == h$sample & calls$call %in% c(h$call, matches$call[paired])
  ratio <- if (nrow(targets) == 2L) sum(calls$area[local]) / sum(targets$area) else NA_real_
  data.frame(sample = h$sample, factor = h$factor, first = ids[1L], second = ids[2L],
             first_present = ids[1L] %in% targets$id, second_present = ids[2L] %in% targets$id,
             single_cosine = sc[top[1L]], second_weight = w,
             pair_cosine = cosine(y, a + w*d), local_area_ratio = ratio)
}
# Always replace a previous audit, including when there are no unmatched calls
# or fewer than two reference spectra within every retention-index window.
audit <- do.call(rbind, lapply(seq_len(nrow(unmatched)), assess))
if (is.null(audit)) {
  audit <- data.frame(sample = character(), factor = integer(), first = integer(),
                      second = integer(), first_present = logical(), second_present = logical(),
                      single_cosine = numeric(), second_weight = numeric(),
                      pair_cosine = numeric(), local_area_ratio = numeric())
}
write.csv(audit, file.path(root, "overlap.csv"), row.names = FALSE)
print(audit, row.names = FALSE)
print(missed, row.names = FALSE)
