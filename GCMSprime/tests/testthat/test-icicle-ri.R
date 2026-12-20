icicle_test_pair <- function(part, dest) {
  key <- c("AAAAAAAAAAAAAA","BBBBBBBBBBBBBB","AAAAAAAAAAAAAA","CCCCCCCCCCCCCC")
  f <- file.path(dest,library_resource("icicle",part)$name)
  h <- hdf5r::H5File$new(f,"w")
  h[["inchikey14"]] <- key
  h[["smiles"]] <- c("C/C=C\\C","CC","C/C=C/C","CN")
  h[["mw"]] <- c(56,30,56,31)
  h[["num_fragments"]] <- 1:4
  y <- matrix(0,750,4)
  y[1,] <- 5
  y[cbind(c(41,42,43,44),1:4)] <- 80
  h[["intensities"]] <- y
  h$close_all()
  file <- file.path(dest,library_resource("icicle_ri",part)$name)
  h <- hdf5r::H5File$new(file,"w")
  k <- as.integer(sub("part","",part))
  attrs <- list(format_version=1L,part=k,scale=100000L,missing=0L,
    source_md5=icicle_md5[k+1L],model="GCMSprime-PubChem-v1",
    columns="DB1_pred,DB1_half95,DB5_pred,DB5_half95,DBWAX_pred,DBWAX_half95")
  for (field in names(attrs)) hdf5r::h5attr(h,field) <- attrs[[field]]
  h[["inchikey14"]] <- key
  h[["status"]] <- c("estimated","radical","inspect formal charges","outside prediction range")
  h[["ri"]] <- cbind(c(501,12,510.00001+k,24,602,100),rep(0,6),
                     c(605,12,680+k,28,720,135),c(500,2,0,0,623,101))*100000
  h$close_all()
  c(f,file)
}

test_that("RI downloads track the selected ICICLE parts and can be disabled", {
  cache <- tempfile()
  dir.create(cache)
  local_mocked_bindings(library_cached_file=function(type,part,cache_dir) {
    path <- file.path(cache_dir,library_resource(type,part)$name)
    if (!file.exists(path)) file.create(path)
    path
  })
  paths <- importlib(c("ICICLE","MoNA"),icicle_parts=c(8,0),cache_dir=cache,download_only=TRUE)
  expect_length(paths,3)
  expect_equal(basename(attr(paths,"icicle_ri")),
               c("GCMSprime-ICICLE-RI-v1-part08.h5","GCMSprime-ICICLE-RI-v1-part00.h5",NA))
  plain <- importlib("ICICLE",icicle_parts=4,cache_dir=cache,download_only=TRUE,icicle_ri=FALSE)
  expect_null(attr(plain,"icicle_ri"))
  expect_false(file.exists(file.path(cache,library_resource("icicle_ri","part04")$name)))
  old <- options(GCMSprime.icicle_parts=3)
  on.exit(options(old),add=TRUE)
  default <- importlib("ICICLE",cache_dir=cache,download_only=TRUE)
  expect_equal(basename(attr(default,"icicle_ri")),"GCMSprime-ICICLE-RI-v1-part03.h5")
  override <- importlib("ICICLE",icicle_parts=1,cache_dir=cache,download_only=TRUE)
  expect_equal(basename(attr(override,"icicle_ri")),"GCMSprime-ICICLE-RI-v1-part01.h5")
  expect_null(attr(importlib("MoNA",cache_dir=cache,download_only=TRUE),"icicle_ri"))
  expect_error(importlib("ICICLE",icicle_parts=4,icicle_ri=NA),"icicle_ri")
  for (i in 0:9) {
    item <- library_resource("icicle_ri",sprintf("part%02d",i))
    expect_match(item$md5,"^[0-9a-f]{32}$")
    expect_true(endsWith(item$url,item$name))
  }
})

test_that("paired row positions survive multiple parts, duplicate keys and mixed backends", {
  skip_if_not_installed("hdf5r")
  skip_if_not_installed("RSQLite")
  skip_if_not_installed("jsonlite")
  cache <- tempfile()
  dir.create(cache)
  pair <- icicle_test_pair("part00",cache)
  other <- icicle_test_pair("part03",cache)
  std <- file.path(cache,"mixed.msp")
  writeLines(c("Name: reference","RI DB5: 424","Num peaks: 1","43 100"),std)
  local_mocked_bindings(library_cached_file=function(type,part,cache_dir) {
    file.path(cache_dir,library_resource(type,part)$name)
  })
  for (mode in c("memory","sqlite")) {
    db <- tempfile()
    lib <- importlib(c(ref=std,atlas="ICICLE"),icicle_parts=c(3,0),batch_size=1,
      cache_dir=cache,backend=mode,db_file=if (mode=="sqlite") db)
    if (mode=="sqlite") lib <- openLibrary(db)
    m <- libraryMetadata(lib)
    expect_equal(m$source_record,c(1,1:4,1:4))
    expect_equal(m$ri_status[c(1,3,4)],c(NA,"radical","inspect formal charges"))
    expect_equal(libraryMetadata(lib,c(4,1,4))$ri_status,m$ri_status[c(4,1,4)])
    expect_equal(libraryMetadata(lib,2,raw=TRUE)[[1]]$value[2],"C/C=C\\C")
    ri <- retentionIndices(lib,phase="DB5")
    expect_equal(ri$id,c(1,2,4,6,8))
    expect_equal(ri$value,c(424,513.00001,683,510.00001,680))
    expect_equal(ri$half95,c(NA,24,28,24,28))
    expect_true(all(ri$origin[-1]=="predicted"))
    expect_true(all(ri$source[-1]=="GCMSprime PubChem v1 direct"))
    expect_equal(nrow(retentionIndices(lib,3)),0)
    expect_equal(retentionIndices(lib,5)$phase_class,c("DB1","DBWAX"))
    q <- matrix(c(5,80),1,dimnames=list(NULL,c("1","43")))
    hit <- librarySearch(q,lib,ri=680,ri_tolerance=.1,ncores=1)$matches
    expect_equal(hit$library_id,8)
    expect_equal(hit$ri_origin,"predicted")
    expect_equal(hit$ri_half95,28)
    expect_equal(hit$ri_prediction_status,"inspect formal charges")
    ev <- librarySearchEvidence(q,lib,ri=680,ri_tolerance=.1,ncores=1)
    expect_equal(ev$phase$matches$ri_status,"compatible")
    expect_equal(ev$phase$matches$ri_prediction_status,"inspect formal charges")
    expect_equal(ev$phase$matches$ri_half95,28)
    add <- structure(data.frame(inchikey="AAAAAAAAAAAAAA-BBBBBBBBBB-C",
        DB5_pred=769,DB5_method="direct",DB5_origin="predicted",
        RI_model=ri_model_label),class=c("GCMSriPrediction","data.frame"))
    extra <- annotateLibraryRI(lib,add,match="connectivity",missing_only=FALSE)
    z <- retentionIndices(extra,which=2,phase="DB5")
    expect_equal(z$value,c(513.00001,769))
    expect_equal(z$half95,c(24,NA))
    no_ri <- importlib("ICICLE",icicle_parts=0,icicle_rows=2,cache_dir=cache,backend=mode)
    expect_equal(libraryMetadata(no_ri)$ri_status,"radical")
    expect_equal(nrow(retentionIndices(no_ri)),0)
    expect_true("half95" %in% names(retentionIndices(no_ri)))
    expect_equal(nrow(librarySearch(q,no_ri,ri=680,ncores=1)$matches),0)
    expect_equal(nrow(librarySearch(q,no_ri,ri_tolerance=Inf,ncores=1)$matches),1)
    sub <- importlib(c("ICICLE",std),icicle_parts=0,icicle_rows=c(1,3,4),max_spectra=2,
                     cache_dir=cache,backend=mode)
    expect_equal(libraryMetadata(sub)$source_record,c(1,3,1))
    expect_equal(retentionIndices(sub,phase="DB5")$value,c(510.00001,680,424))
  }
  plain <- importlib("ICICLE",icicle_parts=0,cache_dir=cache,icicle_ri=FALSE)
  expect_equal(nrow(retentionIndices(plain)),0)
  expect_error(importlib(pair[1]),"published ICICLE")
  expect_equal(importlib(pair[1],icicle_ri=FALSE)$n,4)
  h <- hdf5r::H5File$new(pair[2],"r+")
  h[["inchikey14"]][4] <- "DDDDDDDDDDDDDD"
  h$close_all()
  db <- tempfile()
  expect_error(importlib("ICICLE",icicle_parts=0,cache_dir=cache,batch_size=2,db_file=db),
               "key mismatch")
  expect_false(file.exists(db))
  expect_error(icicle_stream(list(file=pair[1],ri_file=other[2],part="part00"),
                             function(...) NULL,1), "Incompatible")
})

test_that("the RI cache refuses truncated downloads and modified local copies", {
  cache <- tempfile()
  original <- library_resource
  local_mocked_bindings(library_resource=function(type,part) {
    out <- original(type,part)
    out$size <- 3
    out$md5 <- "900150983cd24fb0d6963f7d28e17f72"
    out
  })
  get <- function(text) suppressMessages(library_cached_file("icicle_ri","part00",cache,
    function(url,path,large) { expect_true(large); writeBin(charToRaw(text),path) }))
  expect_error(get("no"),"size")
  expect_length(list.files(cache),0)
  p <- get("abc")
  expect_equal(get("unused"),p)
  writeBin(charToRaw("123"),p)
  expect_error(get("abc"),"Checksum")
})

test_that("a missing LZF filter does not prevent reading original-format ICICLE keys", {
  skip_if_not_installed("hdf5r")
  # Synthetic h5py fixture with 14-byte keys. Of the three four-row
  # chunks, the middle one skipped compression and the last is padded.
  src <- test_path("fixtures","icicle-lzf.h5")
  keys <- c(rep("AAAAAAAAAAAAAA",4),"ABCDEFGHIJKLMN","OPQRSTUVWXYZAB",
            "CDACBDEGHJKYTI","NLKHGJPQRYVHWY",rep("ZZZZZZZZZZZZZZ",3))
  for (ids in list(1:11,c(2,4,5,7,9,11),11L)) {
    x <- importlib(src,icicle_rows=ids,batch_size=3,icicle_ri=FALSE)
    m <- libraryMetadata(x)
    expect_identical(m$inchikey14,keys[ids])
    expect_equal(m$source_record,ids)
    expect_true(all(m$npeaks==1))
  }
})

test_that("setup checks HDF5 rows and labels before publishing either index file", {
  skip_if_not_installed("hdf5r")
  cache <- tempfile()
  dir.create(cache)
  input <- icicle_test_pair("part03",cache)
  local_mocked_bindings(library_cached_file=function(type,part,cache_dir)
    file.path(cache_dir,library_resource(type,part)$name))
  build <- function() setupICICLE(3L,cache_dir=cache,quiet=TRUE,ncores=1L)
  expect_error(build(),"zero-based")
  h <- hdf5r::H5File$new(input[1],"r+")
  hdf5r::h5attr(h,"spectrum_binning") <- "min_mz=0, bin_width=1.0"
  h$close_all()
  info <- hdf5r::H5File$new(input[2],"r+")
  key <- info[["inchikey14"]]
  key[2L] <- "XXXXXXXXXXXXXX"
  info$close_all()
  expect_error(build(),"key mismatch")
  expect_length(list.files(file.path(cache,"icicle-index"),all.files=TRUE,no..=TRUE),0)
  info <- hdf5r::H5File$new(input[2],"r+")
  key <- info[["inchikey14"]]
  key[2L] <- "BBBBBBBBBBBBBB"
  info$close_all()
  db <- build()
  expect_equal(db$rows,4L)
  expect_identical(db,openICICLE(file.path(cache,"icicle-index")))
  ans <- searchICICLE(c("40"=1),513.00001,index=db,ncores=1L,preset="simple")
  expect_equal(ans$matches$source_record,1L)
  expect_equal(ans$matches$cosine,1)
  expect_equal(ans$matches$library_RI,513.00001,tolerance=1e-8)
  expect_equal(ans$matches$ri_half95,24)
})

test_that("LZF decoding handles overlapping references and rejects invalid blocks", {
  from <- function(bytes,n) icicle_lzf_cpp(as.raw(bytes),n)
  expect_identical(from(c(0,65,224,4,0),14),charToRaw("AAAAAAAAAAAAAA"))
  expect_equal(icicle_keys_cpp(charToRaw("ABCDEFGHIJKLMNNMLKJIHGFEDCBA"),c(2L,1L)),
               c("NMLKJIHGFEDCBA","ABCDEFGHIJKLMN"))
  expect_error(from(c(3,65),4),"literal")
  expect_error(from(c(32,0),4),"back reference")
  expect_error(from(c(0,65,224),4),"length")
  expect_error(from(c(0,65,32),4),"distance")
  expect_error(from(c(0,65,32,0),3),"back reference")
  expect_error(from(c(0,65),4),"Incomplete")
  expect_error(icicle_keys_cpp(raw(14),0L),"outside")
})
