test_that("remote selections expand in order before import", {
  expect_error(importlib("ICICLE"),"icicle_parts")
  for (p in list(-1,1.5,10,c(0,0),NA_real_))
    expect_error(importlib("ICICLE",icicle_parts=p),"icicle_parts")
  expect_error(importlib("MoNA",icicle_parts=0),"requires")
  expect_error(importlib("GCMS-ID",gcmsid_sets="bad"),"gcmsid_sets")
  expect_error(importlib("Golm",golm_column="bad"),"golm_column")
  local_mocked_bindings(library_cached_file=function(type,part,cache_dir) {
    path <- file.path(cache_dir,library_resource(type,part)$name)
    file.create(path)
    path
  })
  cache <- tempfile()
  dir.create(cache)
  paths <- importlib(c("ICICLE","GCMS-ID","Golm","MoNA"),icicle_parts=c("09","00"),
    gcmsid_sets=c("NP-Atlas","NP-MRD"),golm_column=c("VAR5","MDN35"),
    cache_dir=cache,download_only=TRUE)
  expect_equal(basename(paths),c("icicle_random_split_predictions_part09.hdf5",
    "icicle_random_split_predictions_part00.hdf5","NP-Atlas.csv","NP-MRD_Plants.csv",
    "GMD_20111121_VAR5_ALK_MSP.txt","GMD_20111121_MDN35_ALK_MSP.txt",
    "MoNA-export-GC-MS_Spectra.msp"))
  expect_length(importlib("gcmsid",cache_dir=cache,download_only=TRUE),5)
})

test_that("Golm resolves catalogue links and preserves RI metadata offline", {
  cache <- tempfile()
  fetch <- function(url,path,large=FALSE) {
    if (endsWith(url,"download/"))
      writeLines('<a href="get.aspx?k=1&amp;f=2">GMD_20111121_VAR5_ALK_MSP.txt</a>',path)
    else {
      expect_equal(url,"https://gmd.mpimp-golm.mpg.de/download/get.aspx?k=1&f=2")
      writeLines(c("Name: tag","Synon: MST N: Analyte","Synon: RI: 1.234,56",
                   "Num Peaks: 2","43:100 57:20"),path)
    }
  }
  file <- library_cached_file("golm","VAR5",cache,fetch)
  expect_identical(library_cached_file("golm","VAR5",cache,function(...) stop()),file)
  lib <- importlib("Golm",cache_dir=cache)
  expect_equal(libraryMetadata(lib)$name,"Analyte")
  expect_equal(retentionIndices(lib)$value,1234.56)
  expect_equal(retentionIndices(lib)$phase_class,"DB5")
  writeLines("broken",file)
  expect_error(importlib("Golm",cache_dir=cache),"Checksum mismatch")
})

test_that("failed downloads are never cached and ICICLE parts are verified", {
  cache <- tempfile()
  fetch <- function(url,path,large=FALSE) writeLines("error page",path)
  expect_error(library_cached_file("gcmsid","HMDB",cache,fetch),"ZIP")
  expect_error(suppressMessages(library_cached_file("icicle","part00",cache,fetch)),"size")
  expect_length(list.files(cache),0L)
  expect_equal(library_resource("icicle","part09")$md5,"d1753ec8755d267f53c49e1c4eab866d")
})

test_that("MoNA selects the GC-MS MSP export", {
  skip_if_not_installed("jsonlite")
  f <- tempfile()
  writeLines('[{"label":"LC-MS Spectra"},{"label":"GC-MS Spectra","mspExport":{"id":"a-b","size":123,"format":"msp"}}]',f)
  expect_equal(mona_export(f)$url,"https://mona.fiehnlab.ucdavis.edu/rest/downloads/retrieve/a-b")
})

test_that("cached GCMS-ID collections keep independent source labels", {
  cache <- tempfile()
  dir.create(cache)
  for (part in c("HMDB","NSLE")) {
    utils::write.csv(data.frame(compound_name="test_StdNP",inchikey="EXAMPLE",
      compound_formula="C2H6O",retention_index_value=560,exact_mass=46,
      peak_list="31 100; 43 2;"),file.path(cache,paste0(part,".csv")),row.names=FALSE)
  }
  x <- importlib(c(Atlas="GCMS-ID"),gcmsid_sets=c("NSLE","HMDB"),cache_dir=cache)
  expect_equal(libraryMetadata(x)$source,c("Atlas: NSLE","Atlas: HMDB"))
  expect_equal(libraryMetadata(x)$origin,c("predicted","predicted"))
})
