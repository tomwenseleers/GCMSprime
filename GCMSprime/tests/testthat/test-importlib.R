mixed_files <- function() {
  f <- tempfile(fileext=".txt")
  writeLines(c("Name: A, isomer 1","DB#: 42","Comments: SemiStdNP=701 ; NIST MS# 42",
               "Num Peaks: 2","43 100; 57 30;", "Name: B","Origin: predicted",
               "Num Peaks: 1","57 100;"),f)
  g <- tempfile(fileext=".txt")
  utils::write.csv(data.frame(compound_name="A_SemiStdNP",inchikey="EXAMPLE",
    compound_formula="C2H6O",retention_index_value=703,exact_mass=46,
    peak_list="31 100; 43 2;"),g,row.names=FALSE)
  c(Standards=f,Atlas=g)
}

test_that("a mixed library keeps global IDs, source rows, spectrum and RI origins", {
  files <- mixed_files()
  lib <- importlib(files,batch_size=1)
  m <- libraryMetadata(lib)
  expect_equal(m$source,c("Standards","Standards","Atlas"))
  expect_equal(m$source_file,unname(basename(files[c(1,1,2)])))
  expect_equal(m$format,c("nist","nist","gcmsid"))
  expect_equal(m$origin,c("experimental","predicted","predicted"))
  expect_equal(m$source_record,c(1,2,1))
  expect_equal(m$source_id[c(1,3)],c("42","1"))
  expect_equal(retentionIndices(lib)$id,c(1,3))
  expect_equal(retentionIndices(lib)$origin,c("unknown","predicted"))
  expect_error(importlib(files,origin="experimental"),"Conflicting")
  expect_error(importlib(rep(files[1],2)),"unique source")
  f <- tempfile()
  writeLines(c("Name: no provenance","Num Peaks: 1","43 100;"),f)
  expect_equal(libraryMetadata(importlib(f))$origin,"unknown")
  expect_equal(libraryMetadata(importlib(f,format="golm"))$origin,"experimental")
  expect_equal(libraryMetadata(importlib(f,format="openchrom",origin="experimental"))$origin,"experimental")
})

test_that("mixed SQLite import, search and reopening agree with memory", {
  skip_if_not_installed("RSQLite")
  files <- mixed_files()
  db <- tempfile()
  mem <- importlib(files)
  importlib(files,db_file=db,batch_size=1)
  disk <- openLibrary(db)
  expect_equal(libraryMetadata(mem),libraryMetadata(disk),ignore_attr=TRUE)
  expect_equal(retentionIndices(mem),retentionIndices(disk),ignore_attr=TRUE)
  expect_equal(spectra(mem),spectra(disk))
  query <- matrix(c(100,2,0),1,dimnames=list(NULL,c(31,43,57)))
  for (x in list(mem,disk)) {
    hit <- librarySearch(query,x,ri=703,ncores=1,n_matches=1)$matches
    expect_equal(hit$library_id,3)
    expect_equal(hit$source,"Atlas")
    expect_equal(hit$source_record,1)
    expect_equal(hit$origin,"predicted")
  }
  broken <- tempfile()
  writeLines(c("Name: incomplete","Num Peaks: 2","43 100;"),broken)
  out <- tempfile()
  expect_error(importlib(c(files,broken),db_file=out),"Num Peaks mismatch")
  expect_false(file.exists(out))
})

test_that("ICICLE preserves nonconsecutive rows, bin endpoints and partial keys", {
  skip_if_not_installed("hdf5r")
  f <- tempfile()
  h <- hdf5r::H5File$new(f,mode="w")
  h[["smiles"]] <- c("CC","CO","CN")
  h[["inchikey14"]] <- c("AAAAAAAAAAAAAA","BBBBBBBBBBBBBB","CCCCCCCCCCCCCC")
  h[["mw"]] <- c(30,32,31)
  h[["num_fragments"]] <- 1:3
  y <- matrix(0,750,3)
  y[cbind(c(1,31,750),1:3)] <- 1:3
  h[["intensities"]] <- y
  h$close_all()
  z <- importlib(f,icicle_rows=c(1,3),batch_size=1)
  m <- libraryMetadata(z)
  expect_equal(m$origin,rep("predicted",2))
  expect_equal(m$source_record,c(1,3))
  expect_true(all(is.na(m$inchikey)))
  expect_equal(m$inchikey14,c("AAAAAAAAAAAAAA","CCCCCCCCCCCCCC"))
  expect_equal(rownames(spectra(z)),c("1","750"))
  expect_equal(nrow(retentionIndices(z)),0)
  expect_error(importlib(f,icicle_rows=4),"outside")
  expect_error(importlib(f,origin="experimental"),"Conflicting")
})
