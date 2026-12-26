test_that("gcmsDeco supports harmonised ic = prediction/support, zero L0glm, and exact fast CDF/RI paths", {
  skip_if_not_installed("ncdf4")
  expect_false("L0glm" %in% loadedNamespaces())

  set.seed(901)
  n <- 70L; m <- 4L
  kernel <- logconNMF::convKernel("gaussian", 11L, list(sigma = 1.5))
  X <- logconNMF::convMatrix(kernel, n)
  mu <- as.matrix(X[, c(22L, 50L)] %*% rbind(c(4000, 1000, 2500, 500), c(800, 5000, 1200, 3500))) + 10
  Y <- matrix(rpois(n * m, mu), n, m)
  cdf <- tempfile(fileext = ".cdf")
  msp_p <- tempfile(fileext = ".msp")
  msp_s <- tempfile(fileext = ".msp")
  on.exit(unlink(c(cdf, msp_p, msp_s)))
  writeGCMSCDF(Y, cdf, time = seq_len(n) / 60, mass = 40:43)

  # Fast cdf_bin_cpp path matches exact matrix values
  rd <- GCMSprime:::GCMS_read_cdf(cdf)
  expect_equal(unname(rd$Y), unname(Y), tolerance = 0)

  fp <- gcmsDeco(cdf, msp_p, nwindows = 1L, baseline_df = 1L, precluster = 2L,
                 family = poisson("identity"), ic = "prediction",
                 correlation = "none", ncores = 1L,
                 psf_control = list(kernel_est = kernel, maxiter = 0L))
  fs <- gcmsDeco(cdf, msp_s, nwindows = 1L, baseline_df = 1L, precluster = 2L,
                 family = poisson("identity"), ic = "support", alpha = 0.05,
                 correlation = "none", ncores = 1L,
                 psf_control = list(kernel_est = kernel, maxiter = 0L))
  expect_equal(fp$model$rank, 2L)
  expect_equal(fs$model$rank, 2L)
  expect_gt(fs$model$lambda, fp$model$lambda)

  # Sorted RI-windowed librarySearch matches unfiltered-then-filtered results identically
  lib <- importlib("methylalkanes")
  q_sp <- t(as.matrix(lib$matrix[, 1:5, drop = FALSE]))
  colnames(q_sp) <- as.character(lib$mass)
  ri_df <- retentionIndices(lib, phase = "DB5")
  q_ri <- vapply(1:5, function(id) {
    v <- ri_df$value[ri_df$id == id]
    if (length(v)) v[1] else NA_real_
  }, 0)
  hits_tol <- librarySearch(q_sp, lib, phase = "DB5", ri = q_ri,
                            ri_tolerance = 30, n_matches = 3L, method = "stein_scott", ncores = 2L)
  expect_true(all(abs(hits_tol$matches$delta_RI) <= 30 + 1e-9, na.rm = TRUE))
  expect_equal(hits_tol$matches$library_id[hits_tol$matches$rank == 1L], 1:5)
  # Cross-check against unconstrained scan restricted to the same RI window
  hits_all <- librarySearch(q_sp, lib, phase = "DB5", ri = q_ri,
                            ri_tolerance = Inf, n_matches = lib$n, method = "stein_scott", ncores = 1L)
  m_all <- hits_all$matches[!is.na(hits_all$matches$delta_RI) & abs(hits_all$matches$delta_RI) <= 30 + 1e-9, ]
  for (qi in 1:5) {
    ref_ids <- head(m_all$library_id[m_all$query == qi], 3L)
    got_ids <- hits_tol$matches$library_id[hits_tol$matches$query == qi]
    expect_equal(got_ids, ref_ids)
  }
})
