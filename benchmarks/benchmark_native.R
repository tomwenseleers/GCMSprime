# Run from the repository root with GCMSprime installed.
# Throughput and numerical checks only. The queries are in the test library.
library(GCMSprime)
library(Matrix)
set.seed(901L)
Y <- matrix(rpois(10000L * 550L, lambda = 250), 10000L)
source_cdf <- tempfile(fileext = ".cdf")
writeGCMSCDF(Y, source_cdf, time = seq_len(nrow(Y)) / 200, mass = 30:579)
read_one <- function() {
  s <- system.time(z <- GCMSprime:::GCMS_read_cdf(source_cdf, NULL))
  stopifnot(isTRUE(all.equal(unname(z$Y), unname(Y), tolerance = 0)))
  unname(s["elapsed"])
}
cdf <- replicate(3, read_one())

# Make a larger, reproducible in-memory workload from all 541 bundled spectra.
# Jitter the intensities and RI of each copy to avoid ties between copies.
lib <- importlib("methylalkanes")
ri <- retentionIndices(lib, phase = "DB5")
ix <- rep(seq_len(lib$n), 37L)
stopifnot(length(ix) == 20017L)
value <- ri$value[match(ix, ri$id)] + runif(length(ix), -250, 250)
stopifnot(all(is.finite(value)))
lib$n <- length(ix)
lib$metadata <- lib$metadata[ix, ]
lib$metadata$id <- seq_along(ix)
lib$indices <- data.frame(id = seq_along(ix), value = value, phase_class = "DB5")
lib$matrix <- lib$matrix[, ix, drop = FALSE]
lib$matrix@x <- lib$matrix@x * runif(length(lib$matrix@x), .85, 1.15)
ref <- sample.int(lib$n, 500L)
Q <- t(as.matrix(lib$matrix[, ref, drop = FALSE]))
colnames(Q) <- lib$mass
qrt <- value[ref]
search <- function(tol) librarySearch(Q, lib, ri = qrt, ri_tolerance = tol,
  phase = "DB5", method = "stein_scott", ncores = 8L, n_matches = 5L)
elapsed <- matrix(0, 3L, 2L)
for (i in seq_len(nrow(elapsed))) {
  invisible(gc())
  a <- search(Inf)
  invisible(gc())
  b <- search(30)
  stopifnot(identical(as.integer(a$matches$library_id[a$matches$rank == 1]), ref),
            identical(as.integer(b$matches$library_id[b$matches$rank == 1]), ref))
  elapsed[i, ] <- c(a$seconds, b$seconds)
}
# Check all 2,500 ranks outside the timing loop. Use an explicit RI mask in R,
# then score only those references with the unconstrained native routine.
for (j in seq_len(nrow(Q))) {
  ids <- which(abs(value - qrt[j]) <= 30)
  sub <- lib
  sub$matrix <- lib$matrix[, ids, drop = FALSE]
  sub$n <- length(ids)
  sub$metadata <- lib$metadata[ids, ]
  sub$metadata$id <- seq_along(ids)
  sub$indices <- data.frame(id = seq_along(ids), value = value[ids], phase_class = "DB5")
  hit <- librarySearch(Q[j, , drop = FALSE], sub, ri = qrt[j],
    ri_tolerance = Inf, n_matches = 5L, method = "stein_scott", ncores = 1L)$matches
  reduced <- b$matches[b$matches$query == j, ]
  stopifnot(all(ids[hit$library_id] == reduced$library_id),
    isTRUE(all.equal(hit$score, reduced$score, tolerance = 1e-12)))
}
durations <- rbind(cdf, t(elapsed))
result <- data.frame(operation = c("CDF read and bin", "Unrestricted", "RI +/-30"),
  repeats = 3L, seconds = apply(durations, 1, median),
  run1 = durations[, 1], run2 = durations[, 2], run3 = durations[, 3])
print(result)
write.csv(result, "benchmarks/results/native-timings.csv", row.names = FALSE)
