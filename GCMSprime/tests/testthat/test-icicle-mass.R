test_that("ICICLE uses the declared HDF5 bin origin for both backends", {
  skip_if_not_installed("hdf5r")
  src <- tempfile(fileext=".hdf5")
  h <- hdf5r::H5File$new(src,"w")
  h[["inchikey14"]] <- c("AAAAAAAAAAAAAA","BBBBBBBBBBBBBB","CCCCCCCCCCCCCC")
  h[["smiles"]] <- c("CC","CCC","CCO")
  h[["mw"]] <- c(30,44,46)
  h[["num_fragments"]] <- c(1,1,1)
  y <- matrix(0,750,3)
  y[c(1,2,44,750),1] <- c(20,1,10,2)
  y[42,2] <- 2
  y[74,3] <- 9
  h[["intensities"]] <- y
  hdf5r::h5attr(h,"spectrum_binning") <- "min_mz=0, max_mz=750, bin_width=1.0 Da (750 bins)"
  h$close_all()
  for (mode in c("memory","sqlite")) {
    if (mode=="sqlite") skip_if_not_installed("RSQLite")
    lib <- importlib(src,backend=mode,db_file=if (mode=="sqlite") tempfile(),
                     icicle_ri=FALSE,icicle_rows=c(1,3),batch_size=1)
    z <- spectra(lib)
    expect_equal(rownames(z),c("1","43","73","749"))
    expect_equal(as.numeric(z[,1]),c(1,10,0,2))
    expect_equal(as.numeric(z[,2]),c(0,0,9,0))
    expect_equal(libraryMetadata(lib)$npeaks,c(3,1))
  }
  h <- hdf5r::H5File$new(src,"r+")
  hdf5r::h5attr(h,"spectrum_binning") <- "min_mz=0, bin_width=0.1 Da"
  h$close_all()
  expect_error(importlib(src,icicle_ri=FALSE),"width 1")
})
