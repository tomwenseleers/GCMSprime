test_that("MACE downloads only verified EI data and reuses the cache", {
  cache <- tempfile()
  fixture <- tempfile()
  writeLines("test payload", fixture)
  hash <- unname(tools::md5sum(fixture))
  fetch <- function(url, destfile, mode, quiet) {
    expect_true(endsWith(url, "/04_MACE_r9.mspec"))
    expect_identical(mode, "wb")
    file.copy(fixture, destfile)
    0L
  }
  offline <- function(...) stop("unexpected download")
  expect_error(mace_file(cache, fetch, "wrong"), "checksum mismatch")
  expect_length(list.files(cache), 0L)
  path <- mace_file(cache, fetch, hash)
  expect_identical(mace_file(cache, offline, hash), path)
  writeLines("damaged", path)
  expect_error(mace_file(cache, offline, hash), "checksum mismatch")
  expect_identical(readLines(path), "damaged")
  expect_error(readMACE(""), "cache directory")
})

test_that("MACE normalizes keys and contributor labels without changing raw fields", {
  file <- tempfile()
  key <- "ABCDEFGHIJKLMN-ABCDEFGHIJ-N"
  writeLines(c("Name: A", "InChIKey: truncated", paste("InChIKey:", key),
               "Comments: Smiles= CCO License=CC_BY-NC-SA Source=test",
               "Retention_index: SemiStdNP=1020", "Num Peaks: 2", "43 50; 57 70;",
               "Name: B", "Comments: Smiles: CO License: CC BY-SA",
               "Retention_index: User=0", "Num Peaks: 2", "45 90; 57 30;"), file)
  original <- readMSP(file, origin = "experimental")
  lib <- mace_metadata(original)
  meta <- libraryMetadata(lib)
  expect_identical(meta$inchikey, c(key, NA_character_))
  expect_identical(meta$smiles, c("CCO", "CO"))
  expect_identical(meta$license, c("CC-BY-NC-SA", "CC-BY-SA"))
  expect_identical(libraryMetadata(lib, raw = TRUE),
                   libraryMetadata(original, raw = TRUE))
  expect_equal(retentionIndices(lib)$value, 1020)
})
