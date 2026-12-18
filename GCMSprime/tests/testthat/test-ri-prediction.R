test_that("RI input validation and model lookup never trigger a download", {
  expect_error(predictRI(), "SMILES")
  expect_error(predictRI(smiles = c("CCO", "CC"), inchi = ""), "equally long")
  expect_error(predictRI("CCO", phase = "DB17"), "phase")
  expect_error(predictRI("CCO", DB5 = 0), "positive")
  expect_error(predictRI("CCO", DB5 = NaN), "positive")
  expect_error(predictRI("CCO", DB5 = Inf), "positive")
  expect_error(predictRI("CCO", DB5 = 433, DB5_origin = "wrong"), "DB5_origin")
  expect_error(predictRI("CCO", DB5 = 433, DB5_origin = NA_character_), "DB5_origin")
  expect_error(predictRI("CCO", DB5_origin = c("unknown", "predicted")), "DB5_origin")
  expect_error(predictRI("CCO", id = 1:2), "id")
  expect_error(setupRI(install = NA), "install")
  expect_error(setupRI(model_file = tempfile()), "does not exist")
  empty <- tempfile()
  expect_error(predictRI("CCO", cache_dir = empty, model_file = NULL), "setupRI")
  expect_false(dir.exists(empty))
})

ri_example_predictions <- function() {
  key <- "JVSWJIKNEAIKJW-UHFFFAOYSA-N"
  structure(data.frame(
    inchikey = c(key, key, NA),
    DB5_pred = c(769, 769, NA), DB5_origin = c("predicted", "predicted", NA),
    DB5_method = c("direct", "direct", NA),
    DB1_pred = c(756, 756, NA), DB1_origin = c("predicted", "predicted", NA),
    DB1_method = c("measured_DB5", "measured_DB5", NA),
    RI_model = c(ri_model_label, ri_model_label, NA),
    input_DB5 = c(765, 765, NA)
  ), class = c("GCMSriPrediction", "data.frame"))
}

test_that("only predictions reach SQLite and identical inputs do not multiply records", {
  skip_if_not_installed("DBI")
  skip_if_not_installed("RSQLite")
  skip_if_not_installed("jsonlite")
  p <- ri_example_predictions()
  db <- asPredictedRI(p)
  expect_equal(db$n, 2)
  tab <- retentionIndices(openRI(db$path))
  expect_true(all(tab$origin == "predicted"))
  expect_equal(sort(tab$value), c(756, 769))
  expect_match(tab$source[tab$phase_class == "DB1"], "transfer from experimental DB5")
  expect_error(asPredictedRI(p, db$path), "new db_file")
  p$DB1_pred[2] <- 726
  expect_error(asPredictedRI(p), "conflicting predictions")
  p <- ri_example_predictions()
  p$DB5_origin[1] <- "experimental"
  expect_error(asPredictedRI(p), "provenance")
  expect_error(asPredictedRI(data.frame()), "predictRI")
})

test_that("direct prediction annotation fills only missing phases by default", {
  skip_if_not_installed("DBI")
  skip_if_not_installed("RSQLite")
  skip_if_not_installed("jsonlite")
  p <- ri_example_predictions()
  f <- tempfile(fileext = ".msp")
  writeLines(c("Name: Molecule", paste("InChIKey:", p$inchikey[1]),
               "RI_DB5: 765", "RI DB5 Origin: experimental",
               "Spectrum Origin: experimental", "Num Peaks: 1", "43 100;"), f)
  for (backend in c("memory", "sqlite")) {
    lib <- importlib(f, backend = backend)
    augmented <- annotateLibraryRI(lib, p)
    ri <- retentionIndices(augmented)
    expect_equal(nrow(ri), 2)
    expect_equal(ri$value[ri$phase_class == "DB5"], 765)
    expect_identical(ri$origin[ri$phase_class == "DB5"], "experimental")
    expect_identical(ri$origin[ri$phase_class == "DB1"], "predicted")
    expect_identical(libraryMetadata(augmented)$origin, "experimental")
    expect_equal(nrow(retentionIndices(lib)), 1)
    both <- annotateLibraryRI(lib, p, missing_only = FALSE)
    expect_equal(sort(retentionIndices(both)$value), c(756, 765, 769))
    expect_equal(nrow(retentionIndices(annotateLibraryRI(both, p, missing_only = FALSE))), 3)
  }
})

test_that("the optional CPU ensemble supports both identifiers and phase transfers", {
  py <- Sys.getenv("GCMSPRIME_TEST_RI_PYTHON")
  model <- Sys.getenv("GCMSPRIME_TEST_RI_MODEL")
  skip_if(!nzchar(py) || !nzchar(model), "Offline predictor not configured for this test")
  cache <- tempfile("local cache ")
  conf <- setupRI(python = py, model_file = model, cache_dir = cache, install = FALSE)
  expect_true(file.exists(conf$model_file))
  acetone <- "InChI=1S/C3H6O/c1-3(2)4/h1-2H3"
  x <- predictRI(smiles = c("CCCCCCCC", "CC(=O)C", NA, "CCO", NA, "CC.O",
                             "bad", "[13CH4]", "[13CH3]C", "[CH3]C[CH2]", "CC name"),
                 inchi = c(NA, NA, acetone, acetone, rep(NA, 7)),
                 DB5 = c(800, rep(NA_real_, 10)), id = c("001", as.character(2:11)),
                 cache_dir = cache, python = py, model_file = NULL)
  expect_s3_class(x, "GCMSriPrediction")
  expect_identical(x$row, 1:11)
  expect_identical(x$id[1], "001")
  expect_true(abs(x$DB5_pred[1] - 800) < 40)
  expect_lt(abs(x$DB1_pred[1] - 800), 40)
  expect_lt(abs(x$DBWAX_pred[1] - 800), 70)
  expect_lt(max(abs(x$DB5_pred[1:3] - c(797.02, 487.92, 487.92))), 0.1)
  expect_lt(max(abs(x$DB1_pred[1:3] - c(804.67, 472.56, 472.56))), 0.1)
  expect_lt(max(abs(x$DBWAX_pred[1:3] - c(804.59, 818.69, 818.69))), 0.1)
  expect_lt(abs(x$DB5_pred[2] - x$DB5_pred[3]), 0.01)
  expect_identical(x$DB1_method[1:3], c("measured_DB5", "direct", "direct"))
  expect_true(all(x$DB1_origin[1:3] == "predicted"))
  expect_true(all(is.finite(x$DBWAX_half95[1:3])))
  expect_true(all(is.na(x$DB5_pred[4:11])))
  expect_identical(x$status[4:7], c("structure conflict", "empty structure",
                                     "disconnected", "parse failed"))
  expect_identical(x$status[9:11], c("isotopic label", "radical", "parse failed"))
  z <- predictRI(inchi = acetone, phase = c("DB-1", "db-wax"), method = "transfer",
                 python = py, model_file = model)
  expect_false("DB5_pred" %in% names(z))
  expect_identical(z$DBWAX_method, "predicted_DB5")
  expect_true(all(is.na(c(z$DBWAX_half95, z$DB1_half95))))
  expect_true(all(is.finite(c(z$DBWAX_pred, z$DB1_pred))))
  direct <- predictRI("CCCCCCCC", DB5 = 900, method = "direct",
                      python = py, model_file = model)
  expect_identical(direct$input_DB5, 900)
  expect_identical(direct$DB1_method, "direct")
  expect_lt(abs(direct$DB5_pred - x$DB5_pred[1]), 0.01)
  t <- predictRI(smiles = rep("CCO", 3), DB5 = rep(432, 3),
                 DB5_origin = c("experimental", "predicted", "unknown"),
                 phase = "DB1", python = py, model_file = model)
  expect_identical(t$DB1_method, c("measured_DB5", "predicted_DB5", "unknown_DB5"))
  expect_identical(t$input_DB5_origin, c("experimental", "predicted", "unknown"))
  expect_identical(is.finite(t$DB1_half95), c(TRUE, FALSE, FALSE))
  expect_lt(diff(range(t$DB1_pred)), 0.01)
  bad <- predictRI(smiles = c("", NA), phase = "DB-5", python = py, model_file = model)
  expect_identical(bad$DB5_pred, c(NA_real_, NA_real_))
  expect_identical(bad$DB5_origin, c(NA_character_, NA_character_))
  tiny <- tempfile(fileext = ".npz")
  writeBin(as.raw(1:10), tiny)
  expect_error(predictRI("CC", python = py, model_file = tiny), "size")
})
