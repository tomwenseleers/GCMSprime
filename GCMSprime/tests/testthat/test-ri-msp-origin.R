test_that("RI origin and source are independent of spectrum metadata across MSP phases", {
  f <- tempfile(fileext = ".msp")
  writeLines(c(
    "Name: A", "Spectrum Origin: predicted", "RI_DB5: 1200", "RI_DBWAX: 1700",
    "RI DB5 Origin: measured", "RI DB5 Source: Standard 23",
    "RI DBWAX Origin: predicted", "RI DBWAX Source: Model 3",
    "Num Peaks: 2", "43 100; 57 70;",
    "Name: B", "Origin: experimental", "RI: SemiStdNP=780 StdNP=760",
    "RI Origin: predicted", "RI Source: Model 5", "RI DB1 Origin: unknown",
    "Num Peaks: 1", "55 100;",
    "Name: C", "Origin: predicted", "RI_DB1: 850", "RI Origin: observed",
    "Retention Index Origin: predicted", "Retention Index Source: Reference 102",
    "Num Peaks: 1", "57 100;"), f)
  for (backend in c("memory", "sqlite")) {
    lib <- importlib(f, format = "msp", backend = backend,
                     db_file = if (backend == "sqlite") tempfile(fileext = ".sqlite") else NULL)
    expect_equal(libraryMetadata(lib)$origin, c("predicted", "experimental", "predicted"))
    ri <- retentionIndices(lib)
    expect_equal(nrow(ri), 5L)
    ri <- ri[match(c(1200, 1700, 780, 760, 850), ri$value), ]
    expect_equal(ri$phase_class, c("DB5", "DBWAX", "DB5", "DB1", "DB1"))
    expect_equal(ri$origin, c("experimental", "predicted", "predicted", "unknown", "unknown"))
    expect_equal(ri$source, c("Standard 23", "Model 3", "Model 5", "Model 5", "Reference 102"))
  }
})
