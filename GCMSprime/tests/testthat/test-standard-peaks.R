test_that("concentration labels distinguish locants, decimals, units and replicate IDs", {
  f <- c("0.001_C7-C40.cdf", "2,3-dimethylpentane_0,002_rep2.CDF",
         "cis-3-hexenol 0.003 ug_ul.cdf", "Limonene-0,004\u00b5g_\u03bcl.cdf",
         "alkanes1e-3.cdf", "alkanes_10.cdf", "two_0.001_0.1.cdf",
         "mix_1 ug ul-1.cdf", "unknown_0.002 ng_ul.cdf")
  p <- amount_filenames(f)
  expect_equal(p$concentration, c(.001,.002,.003,.004,.001,NA,NA,1,NA))
  expect_equal(p$analyte[2:4], c("2,3-dimethylpentane","cis-3-hexenol","Limonene"))
  expect_true(all(is.na(amount_filenames(c("A_0.005 ug_ml.cdf","B_0,1ppm.cdf",
                                          "C_0.005_ug_per_l.cdf"))$concentration)))
  expect_equal(amount_carbon(c("C9","n-C10","nC12","n-Nonane","Nonadecane","icosane",
                               "2-methyldecane","Tetracontane",NA)),
               c(9,10,12,9,19,20,NA,40,NA))
  expect_error(standardPeaks("this-file-does-not-exist.cdf"),"existing")
})

test_that("volume labels and timestamps are not doses or compound names", {
  f <- c("alkanes_0,1_1ul_241112132415.cdf",
         "ethyl_acetate_0,001_1.0 uL_20231211232236.cdf",
         "ethyl_acetate_0.002 ug_ul_1,5\u00b5l_rep2.CDF",
         "ethyl_acetate_1.0 uL.cdf", "ester_0,5 ml.cdf",
         "1,2-dichloroethane_1,2.cdf", "A_0.01_0.02_0.5 ul.cdf")
  p <- amount_filenames(f)
  expect_equal(p$concentration, c(.1,.001,.002,NA,NA,1.2,NA))
  expect_equal(p$analyte, c("alkanes",rep("ethyl acetate",3),"ester","1,2-dichloroethane",NA))
  greek <- amount_filenames("\u03b1-pinene_0,001_\u00b5g_\u03bcL_1.5uL.cdf")
  expect_equal(greek$analyte,"\u03b1-pinene")
  expect_equal(greek$concentration,.001)
  d <- data.frame(file = f[2:3], area = c(100,200))
  fit <- calibrateAmounts(d, injection_volume = c(1,1.5))
  expect_equal(fit$standards$injected_ug,c(.001,.003))
  expect_equal(fit$curves$standard,"ethyl acetate")
  override <- calibrateAmounts(d, concentration = c(.01,.02))
  expect_equal(override$standards$injected_ug,c(.01,.02))
  expect_equal(override$curves$standard,"ethyl acetate")
  expect_equal(calibrateAmounts(transform(d,concentration=c(.01,.02)))$curves$standard,
               "ethyl acetate")
  expect_error(calibrateAmounts(data.frame(file = f[4:5], area = 1:2)),"concentrations")
})

test_that("reviewed peak tables can retain doses in their original filenames", {
  d <- data.frame(file = c("A_0,001.cdf","A_0.002.cdf","A_0.005.cdf"), area = c(1,2,5))
  cal <- calibrateAmounts(d)
  expect_equal(cal$standards$concentration,c(.001,.002,.005))
  expect_equal(cal$curves$standard,"A")
  expect_equal(quantify(data.frame(analyte="A",area=3),cal,100)$amount_ug,.3)
  a <- data.frame(sample = c("C7-C40_0,001","C7-C40_0.01"),
                  area = c(10,100),carbon=14,retention_time=12)
  expect_equal(calibrateAmounts(a)$standards$concentration,c(.001,.01))
})

amount_fixture <- function(id = "A_0,001") {
  # Two partly overlapping fitted components of A and a late impurity.
  t <- 1:50 / 60
  H <- vapply(c(10,12,40), function(i) dnorm(1:50-i,sd = 2), numeric(50))
  S <- rbind(c(50,10,0),c(100,20,0),c(0,0,500))
  d <- data.frame(sample = id, compound = 1:3, retention_time = t[c(10,12,40)],
                  area = rowSums(S), area_min = rowSums(S) / 60)
  structure(list(compounds = d, sample_name = id, cdf_file = paste0(id,".cdf"),
                 time = t, mass = c(43,57,71), model = list(H = H,S = S)), class = "GCMSdeco")
}

test_that("pure standards require agreement with the proposed identity", {
  file <- tempfile(fileext = ".msp")
  on.exit(unlink(file))
  writeLines(c("Name: A","Num Peaks: 2","43 100;57 20;",
               "Name: B","Num Peaks: 1","71 100;"),file)
  lib <- readMSP(file)
  f <- amount_fixture()
  z <- standardPeaks(f, "pure", library = lib)
  expect_true(z$use)
  expect_equal(z$area,180)
  expect_equal(z$area_min,3)
  expect_equal(z$components,"1,2")
  expect_equal(z$match_name,"A")
  expect_equal(z$concentration,.001)
  writeLines(c("Name: A","Num Peaks: 2","43 100;57 20;",
               "Name: isomer","Num Peaks: 2","43 100;57 20;"),file)
  expect_false(standardPeaks(f, "pure", library = readMSP(file))$use)
  expect_equal(standardPeaks(f, "pure", analyte = "C", library = lib)$status,"unconfirmed")
  expect_false(standardPeaks(f,"pure")$use)
  expect_error(standardPeaks(f, "pure", min_score = 1200),"min_score")
  expect_error(standardPeaks(list(f,f),"pure"),"only once")
  expect_error(standardPeaks(amount_fixture("A_0.1_0.2"), "pure"), "ambiguous")
  expect_error(standardPeaks(amount_fixture("0.001"),"pure"),"analyte")
  expect_equal(standardPeaks(amount_fixture("A"), "pure", concentration=.01,
                             library=lib)$analyte,"A")
  f$model$H[,2] <- f$model$H[,3]
  z <- standardPeaks(f,"pure",library=lib)
  expect_false(z$use)
  expect_equal(z$status,"ambiguous_match")
  f$compounds <- f$compounds[0,]
  expect_equal(standardPeaks(f,"pure",library=lib)$status,"not_detected")
})

test_that("batch inputs preserve sample order, shared compound IDs and original files", {
  paths <- c(tempfile(),tempfile())
  on.exit(unlink(paths))
  samples <- data.frame(sample_id = c("runB","runA"),
                        cdf_file = c("A_0.003.cdf","A_0,001.cdf"))
  for (i in seq_along(paths)) {
    f <- amount_fixture(samples$sample_id[i])
    f$compounds <- f$compounds[1,]
    f$compounds$coupled_compound <- 15L
    f$compounds$area <- c(300,100)[i]
    saveRDS(f,paths[i])
  }
  batch <- structure(list(paths = paths,samples = samples),class = "GCMSbatch")
  before <- tools::md5sum(paths)
  p <- standardPeaks(batch,"pure")
  expect_equal(p$concentration,c(.003,.001))
  expect_equal(p$status,c("single_peak","single_peak"))
  cal <- calibrateAmounts(p,curve="proportional")
  d <- quantify(batch,cal,extraction_volume = c(runA = 100, runB = 20),
                injection_volume = c(1,2),identifications = c("15"="A"))
  expect_equal(d$sample,samples$sample_id)
  expect_equal(d$amount_ug,c(.06,.05))
  expect_equal(tools::md5sum(paths),before)
})

test_that("real CDF import, deconvolution and a small spectral search work together", {
  skip_if_not_installed("ncdf4")
  set.seed(2411)
  dir <- tempfile()
  dir.create(dir)
  on.exit(unlink(dir,recursive=TRUE))
  mass <- sort(unique(c(43,57,71,85,99,113,14*(7:11)+2,61,72,81,91,104)))
  S <- matrix(0,7,length(mass),dimnames=list(c(paste0("C",7:11),"A","B"),mass))
  S[1:5,as.character(c(43,57,71,85,99,113))] <- rep(c(70,100,60,55,40,31),each=5)
  for(i in 1:5) S[i,as.character(14*(6+i)+2)] <- 18
  S[6,c("61","72","81","91")] <- c(42,38,95,24)
  S[7,c("104","43")] <- c(100,50)
  lines <- unlist(lapply(1:7,function(i) {
    v <- S[i,]
    nz <- which(v>0)
    c(paste0("Name: ",rownames(S)[i]),paste("RI_DB5:",100*(6+i)),
      paste("Num Peaks:",length(nz)),paste(mass[nz],v[nz],collapse="; "))
  }))
  msp <- file.path(dir,"targets.msp")
  writeLines(lines,msp)
  lib <- readMSP(msp)
  opts <- list(nwindows=1L,ncores=1L,correlation="none",dispersion=1,precluster=5L,
               psf_control=list(kernel_est=dnorm(-7:7,sd=1.6),maxiter=1L),
               control=list(profile_cycles=0L,original_cleanup=FALSE))
  write_run <- function(name,idx,scan,amount) {
    time <- seq_len(208)/60
    V <- vapply(scan,function(x) dnorm(seq_along(time)-x,sd=1.6),numeric(length(time)))
    y <- V %*% (amount * S[idx,])
    y[] <- rpois(length(y),as.numeric(y)+.5)
    writeGCMSCDF(y,file.path(dir,name),time=time,mass=mass)
  }
  a <- write_run("C7-C11_0,001.cdf",1:5,c(30,66,100,138,178),(7:11)*100)
  b <- write_run("A_0.001.cdf",6:7,c(65,145),c(100,2500))
  c <- write_run("A_0,004_1.0uL_241112132415.cdf",6:7,c(65,145),c(400,2500))
  p <- standardPeaks(a,library=lib,ri_tolerance=10,deco=opts)
  expect_equal(p$carbon,7:11)
  expect_true(all(p$use))
  expect_true(all(p$match_score>990))
  expect_true(all(abs(p$area/((7:11)*100*rowSums(S)[1:5])-1)<.05))
  cal <- calibrateAmounts(c(b,c),"pure",deco=opts,library=lib)
  expect_true(all(cal$standards$match_name=="A"))
  expect_equal(cal$models[[1]]$slopes,1,tolerance=.05)
  expect_equal(length(list.files(dir)),4L)
  expect_error(standardPeaks(a,deco=list(msp_file="existing.msp")),"deco")
  expect_false(any(!is.na(amount_search(S[1:3,],mass,lib,rep(10,3),2)$match_name)))
})
