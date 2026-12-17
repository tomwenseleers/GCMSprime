test_that("a single MSP tag preserves each of its phase-labelled values", {
  f <- tempfile()
  writeLines(c("Name: test","Retention_index: SemiStdNP=1210 StdNP=1197 StdPolar=1530",
               "Num Peaks: 1","43 100;"),f)
  x <- importlib(f)
  z <- retentionIndices(x)
  expect_equal(z$value,c(1210,1197,1530))
  expect_equal(z$phase_class,c("DB5","DB1","DBWAX"))
  expect_equal(sum(libraryMetadata(x,raw=TRUE)[[1]]$tag=="Retention_index"),1)
})

ri_example_file <- function() {
  file <- tempfile(fileext=".sdf")
  key <- "AAAAAAAAAAAAAA-BBBBBBBBBB-C"
  block <- function(value,cl="Standard non-polar",s=key,k=s,kind="Linear RI") {
    fields <- c("KOVATS INDEX"=value,"COLUMN CLASS"=cl,"INCHIKEY"=k,
                "StdInChIKey"=paste0("InChIKey=",s),"DATA TYPE"=kind,
                "PROGRAM TYPE"="Ramp","COLUMN TYPE"="Capillary")
    c("Test","M  END",as.vector(rbind(paste0(">  <",names(fields),">"),fields,"")),"$$$$")
  }
  writeLines(c(block(700),block(700),block(720),block(732,"Semi-standard non-polar"),
               block(740,"Semi-standard non-polar"),block(100,kind="Lee RI"),
               block(1000,"Standard polar",s="CCCCCCCCCCCCCC-BBBBBBBBBB-C",k=key)),file)
  file
}
ri_example_msp <- function() {
  file <- tempfile(fileext=".msp")
  writeLines(c("Name: example","InChIKey: AAAAAAAAAAAAAA-BBBBBBBBBB-C",
               "RI_DB1: 690","Num Peaks: 2","43 100;57 30;",
               "Name: second","InChIKey: AAAAAAAAAAAAAA-DDDDDDDDDD-C",
               "Num Peaks: 1","57 100;"),file)
  file
}
test_that("RI observations append by phase and remain separate from CID links", {
  skip_if_not_installed("RSQLite")
  skip_if_not_installed("jsonlite")
  dir <- tempfile()
  db <- file.path(dir,"test.sqlite")
  f <- ri_example_file()
  ri <- importRI(sdf=f,db_file=db,phase="DB1")
  expect_equal(ri$n,4)
  ri <- importRI(sdf=f,db_file=db)
  expect_equal(ri$n,7)
  expect_equal(importRI(sdf=f,db_file=db)$n,7)
  expect_equal(nrow(retentionIndices(ri,phase="DB5")),2)
  expect_equal(retentionIndices(openRI(db),which=7)$key_status,"conflict")
  page <- function(i) list(Annotations=list(Page=i,TotalPages=2L,Annotation=list(list(
    SourceName="Example",SourceID="RI for AAAAAAAAAAAAAA-BBBBBBBBBB-C",Name="A",
    ANID=i,LinkedRecords=list(CID=if(i==1L) list(100,101) else list()),
    Data=list(list(Name="Standard polar",Value=list(Number=list(930,930,940))))))))
  fetch <- function(url,dest,...) {
    jsonlite::write_json(page(as.integer(sub(".*=","",url))),dest,auto_unbox=TRUE)
    0L
  }
  files <- ri_pages(dir,fetch=fetch)
  expect_identical(ri_pages(dir,fetch=function(...) stop("network")),files)
  ri <- importRI(cache_dir=dir,db_file=db)
  expect_equal(ri$n,13)
  expect_equal(nrow(retentionIndices(ri,phase="DBWAX")),7)
  con <- ri_connection(db)
  expect_equal(DBI::dbGetQuery(con,"SELECT count(*) AS n FROM ri_cids")$n,2L)
  DBI::dbDisconnect(con)
  writeLines("damaged",files[1L])
  expect_error(importRI(cache_dir=dir,db_file=db),"damaged")
  expect_equal(openRI(db)$n,13)
  write("truncated",f,append=TRUE)
  expect_error(importRI(sdf=f,db_file=db),"Source changed")
  expect_error(importRI(sdf=f,db_file=db,refresh=TRUE,batch_size=1L),"Incomplete")
  expect_equal(openRI(db)$n,13)
})

test_that("memory and disk annotations preserve identities, RI provenance and original inputs", {
  skip_if_not_installed("RSQLite")
  skip_if_not_installed("jsonlite")
  ri <- importRI(sdf=ri_example_file(),db_file=tempfile(),label="Standards")
  file <- ri_example_msp()
  mem <- importlib(file)
  disk <- importlib(file,db_file=tempfile())
  expect_error(openRI(disk$path),"separate")
  u <- annotateLibraryRI(mem,ri)
  v <- annotateLibraryRI(disk,ri,db_file=tempfile(),batch_size=1)
  expect_identical(spectra(u),spectra(mem))
  expect_equal(retentionIndices(u),retentionIndices(v),ignore_attr=TRUE)
  for (x in list(u,v)) {
    z <- retentionIndices(x)
    expect_equal(z$value,c(690,700,736))
    expect_equal(z$ri_n,c(NA,3,2))
    expect_equal(z$ri_match,c(NA,"inchikey","inchikey"))
    expect_equal(nrow(retentionIndices(x,which=2)),0)
    hits <- librarySearch(matrix(c(100,30),1,dimnames=list(NULL,c(43,57))),x,
                          ri=736,phase="DB5",ri_tolerance=0,ncores=1)$matches
    expect_equal(hits$ri_source,"Standards")
    expect_equal(hits$ri_n,2)
    expect_equal(hits$source,basename(file))
    expect_equal(hits$origin,"unknown")
  }
  expect_equal(nrow(retentionIndices(mem)),1)
  expect_equal(nrow(retentionIndices(disk)),1)
  expect_equal(nrow(retentionIndices(annotateLibraryRI(v,ri,in_place=TRUE))),3)
  expect_equal(nrow(retentionIndices(annotateLibraryRI(u,ri))),3)
  expect_equal(nrow(retentionIndices(annotateLibraryRI(mem,ri,method="all"))),6)
  expect_equal(retentionIndices(annotateLibraryRI(disk,ri,missing_only=TRUE))$value,c(690,736))
  u <- annotateLibraryRI(mem,ri,match="connectivity")
  expect_equal(retentionIndices(u,which=2)$ri_match,rep("connectivity",2))
  expect_equal(nrow(retentionIndices(annotateLibraryRI(mem,ri,program="Isothermal"))),1)
  expect_error(annotateLibraryRI(disk,ri,db_file=disk$path),"new db_file")
  expect_error(annotateLibraryRI(mem,ri,phase="bad"),"phase")
})

test_that("ambiguous connectivity does not assign an isomer's RI to a partial key", {
  skip_if_not_installed("RSQLite")
  skip_if_not_installed("jsonlite")
  f <- ri_example_file()
  lines <- readLines(f)
  writeLines(c(lines, gsub("BBBBBBBBBB","EEEEEEEEEE",lines)),f)
  ri <- importRI(sdf=f,db_file=tempfile())
  x <- importlib(ri_example_msp())
  x$metadata$inchikey[2] <- NA_character_
  x$metadata$inchikey14[2] <- "AAAAAAAAAAAAAA"
  u <- annotateLibraryRI(x,ri,match="connectivity")
  expect_equal(nrow(retentionIndices(u,which=2)),0)
  expect_equal(nrow(retentionIndices(u,which=1)),3)
})
