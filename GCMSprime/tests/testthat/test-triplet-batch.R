test_that("a directory of similar CDFs is fitted in triplets at original mass resolution", {
  skip_if_not_installed("ncdf4")
  skip_if_not_installed("openxlsx")
  n <- 180L
  m <- 8L
  t <- seq_len(n)
  d <- tempfile()
  out <- tempfile()
  dir.create(d)
  on.exit(unlink(c(d, out), recursive = TRUE))
  s <- cbind(diag(c(10000, 7000, 9200)), matrix(800, 3, 5))
  for (i in seq_len(3L)) {
    h <- exp(-.5 * (outer(t, c(32, 90, 146)+i-2, "-")/2.5)^2)
    writeGCMSCDF(round(3 + h %*% s), file.path(d, paste0("inj",i,".cdf")),
                 time = t/60, mass = 40L + seq_len(m),
                 acquired_at = as.POSIXct("2026-11-01", tz = "UTC")+i*3600)
  }
  seen <- new.env()
  callback <- function(manifest) {
    seen$n <- nrow(manifest)
    seen$duplicate <- list.files(out, "(^observed|psf-design)[.]rds$", recursive = TRUE)
  }
  old <- options(logconNMF.storage = "auto", logconNMF.memory_MiB = .01)
  on.exit(options(old), add = TRUE)
  a <- gcmsDeco(d, output_dir = out, nwindows = 1L, dispersion = 1, ncores = 1L,
                correlation = "none", precluster = 5L,
                batch = list(coupling = list(after_store = callback)))
  expect_identical(a$coupled$storage$mode, "recompute")
  expect_identical(seen$n, 3L)
  expect_length(seen$duplicate, 0L)
  expect_true(all(a$coupled$initial_selection$method == "triplet"))
  expect_identical(ncol(a$coupled$P), m)
  expect_equal(a$samples$compounds, unname(vapply(a$paths, function(p) readRDS(p)$model$rank, 0)))
  expect_equal(a$samples$GIC, unname(vapply(a$paths, function(p) as.numeric(GIC(readRDS(p))), 0)))
  expect_true(is.finite(GIC(a)))
  expect_length(list.files(d, "[.]cdf$"), 3L)
  expect_true(all(file.exists(file.path(out, c("consensus.msp", "experiment.xlsx", "areas.csv")))))
  expect_equal(dim(fitted(a, sample = 2L)), c(n, m))

  pair <- tempfile()
  on.exit(unlink(pair, recursive = TRUE), add = TRUE)
  dir.create(pair)
  expect_true(all(file.copy(list.files(d, full.names = TRUE)[1:2], pair)))
  b <- gcmsDeco(pair, output_dir = file.path(out, "paired"), nwindows = 1L,
                dispersion = 1, ncores = 1L, correlation = "none", precluster = 5L)
  expect_identical(b$coupled$initial_selection$method, rep("doublet", 2L))
  expect_true(all(is.na(b$coupled$initial_selection$staged_background)))
  expect_identical(b$coupled$initial_selection$triplet_start, c(1L, 1L))
  expect_identical(dim(b$coupled$P), c(3L, m))
  expect_equal(dim(fitted(b, sample = 2L)), c(n, m))
  expect_true(is.finite(GIC(b)))
})

test_that("areas retain all sample and compound identifiers beyond the Excel column limit", {
  k <- 16384L
  x <- matrix(NA_real_, 3L, k, dimnames = list(letters[1:3], paste0("compound",seq_len(k))))
  occ <- data.frame(sample = rep_len(1:3, k), root = seq_len(k), area = seq_len(k)*1.5)
  x[cbind(occ$sample, occ$root)] <- occ$area
  y <- GCMS_area_sheets(x, occ)$areas
  expect_identical(y$sample_id, rownames(x)[occ$sample])
  expect_identical(y$compound, occ$root)
  expect_identical(y$area, x[cbind(occ$sample, occ$root)])
  expect_equal(ncol(GCMS_area_sheets(x[,1:4], occ[1:4, ])$areas), 5L)
})
