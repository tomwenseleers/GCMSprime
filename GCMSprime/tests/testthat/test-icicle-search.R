# A small synthetic index exercises the real SQLite and compact retrieval paths.
mini_icicle <- function(dest=tempfile(),k=0L) {
  dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  files <- icicle_paths(dest,k)
  x <- matrix(0,518L,7L)
  x[c(1,11,40),1] <- c(5,10,3)          # m/z 33,43,72
  x[c(1,11,40),2] <- c(5,10,3)          # same connectivity
  x[c(2,15,42),3] <- c(3,8,2)           # high end within two
  x[c(1,10,66),4] <- c(1,8,2)           # strong overlap, missing RI
  x[c(12,21,518),5] <- c(9,8,1)         # bypass only
  x[c(1,11,40),6] <- c(2,4,1)           # both tests in outer band
  keys <- strrep(c("A","A","B","C","D","E","F"),14)
  pred <- rbind(c(1000,1000,1020,0,1001,1240,1000),c(12,12,16,0,25,26,10))*1e5
  icicle_write_cpp(files$files,files$indexes,k,0L,ncol(x),x,pred,keys,
                   c("CC","CC","CN","CCC","C=O","CO","O"),2L)
  openICICLE(dest)
}

test_that("the offline tutorial works without downloading any files", {
  db <- exampleICICLE()
  expect_equal(db$rows,256L)
  q <- c("49"=34,"62"=100,"63"=24,"64"=32,"98"=38,"100"=24)
  z <- searchICICLE(q,ri=637,index=db,ncores=1L)
  expect_equal(z$matches$source_record[1L],9L)
  expect_equal(z$matches$inchikey14[1L],"WSLDOOZREJYCGB")
  expect_equal(z$matches$smiles[1L],"ClCCCl")
})

test_that("a cached part reopens offline with no conversion", {
  db <- mini_icicle()
  expect_equal(db$rows,7L)
  expect_output(print(db),"7 spectra")
  stamp <- file.info(c(db$files,db$indexes))$mtime
  expect_identical(setupICICLE(index_dir=db$index_dir,ncores=1L),db)
  expect_identical(file.info(c(db$files,db$indexes))$mtime,stamp)
  expect_error(openICICLE(db$index_dir,parts=1L),"setupICICLE")
  expect_error(openICICLE(tempfile()),"setupICICLE")
  expect_error(setupICICLE(c(3L,3L)),"unique")
  expect_error(setupICICLE(10L),"0:9")
  expect_error(mini_icicle(db$index_dir),"unused")
  expect_equal(openICICLE(db$index_dir),db)
  expect_true(file.rename(db$indexes,paste0(db$indexes,".tmp")))
  expect_error(openICICLE(db$index_dir),"Incomplete")
})

test_that("retention tiers, missing RI, connectivity and high mass agree", {
  db <- mini_icicle()
  x <- c("33"=5,"43"=10,"72"=3)
  a <- searchICICLE(x,ri=1000,index=db,ncores=1L,audit=TRUE)
  expect_identical(a$matches$library_id[1L],1L)
  expect_equal(a$matches$cosine[1L],1,tolerance=1e-5)
  expect_setequal(a$candidates$library_id,c(1:4,6L))
  expect_equal(nrow(a$matches),4)
  expect_equal(sum(is.na(a$matches$library_RI)),1)
  expect_false(anyDuplicated(a$matches$inchikey14)>0)
  expect_equal(as.data.frame(a),a$matches)
  expect_output(print(a),"ICICLE candidates")
  b <- librarySearch(x,db,ri=1000,ncores=2L,audit=TRUE)
  expect_identical(a$matches,b$matches)
  expect_identical(a$candidates,b$candidates)
  for (p in c("sensitive","extended","balanced")) {
    b <- searchICICLE(x,1000,db,preset=p,audit=TRUE,ncores=2L)
    expect_setequal(b$candidates$library_id,1:6)
  }
  b <- searchICICLE(x,1000,db,preset="simple",audit=TRUE,ncores=1L)
  expect_setequal(b$candidates$library_id,1:3)
  expect_identical(b$matches$rank,1:2)
  expect_equal(b$matches$delta_RI,b$matches$library_RI-1000)
  expect_equal(b$matches$ri_half95,c(12,16))
  expect_error(librarySearch(x,db,ri=1000,phase="DB1"),"DB5")
  expect_error(librarySearch(x,db,ri=1000,ri_tolerance=5),"preset")
  expect_error(searchICICLE(x,1000,db,n_matches=21),"n_matches")
  expect_error(searchICICLE(x,index=db),"DB-5")
  expect_error(searchICICLE(x,-1,db),"positive")
  expect_error(searchICICLE(-x,1000,db),"nonnegative")
  expect_error(searchICICLE(c(100,50),1000,db),"numeric mass")
})

test_that("queries remain in input order and arbitrary part numbers retain source rows", {
  db <- mini_icicle(k=3L)
  x <- c("33"=5,"43"=10,"72"=3)
  a <- searchICICLE(rbind(x,0,x,x),c(1050,1000,NA,1000),db,ncores=1L)
  expect_equal(a$queries$status,c("matched","empty_spectrum","uncalibrated","matched"))
  expect_equal(unique(a$matches$query),c(1L,4L))
  expect_true(all(a$matches$part==3L))
  expect_equal(a$matches$library_id,a$matches$source_record+3e7)
  b <- searchICICLE(x,NA_real_,db,ncores=1L)
  expect_equal(nrow(b$matches),0)
  expect_equal(b$queries$status,"uncalibrated")
  b <- searchICICLE(x,9000,db,preset="simple",audit=TRUE,ncores=1L)
  expect_equal(nrow(b$candidates),0)
  expect_equal(b$queries$status,"no_eligible_reference")
  all <- mini_icicle(db$index_dir,0L)
  expect_equal(all$parts,c(0L,3L))
  c <- searchICICLE(x,1000,all,ncores=1L)
  expect_true(all(c$matches$part==0))
})

test_that("single-sample annotation keeps peak order and predicted provenance", {
  db <- mini_icicle()
  t <- seq(0,5,length.out=501)
  H <- cbind(exp(-.5*((t-3)/.05)^2),exp(-.5*((t-1)/.05)^2))
  S <- rbind(c(50,100,30),c(0,100,0))
  model <- list(H=sweep(H,2,colSums(H),"/"),S=S,spec=list(name="poisson",dispersion=1,theta=1))
  x <- structure(list(model=model,time=t,mass=c(33,43,72),seconds=c(total=1),
    compounds=GCMS_compounds(model,t,"test"),cdf_file="test.cdf",sample_name="test"),class="GCMSdeco")
  msp <- tempfile(fileext=".msp")
  xlsx <- if (requireNamespace("openxlsx",quietly=TRUE)) tempfile(fileext=".xlsx")
  z <- identifyCompounds(x,db,ri=c(NA,1000),ncores=1L,msp_file=msp,xlsx_file=xlsx)
  expect_identical(z$model,x$model)
  expect_equal(z$compounds$match_library_id,c(NA,1L))
  expect_equal(z$compounds$match_inchikey14,c(NA,strrep("A",14)))
  expect_equal(z$compounds$identification_status,c("uncalibrated","matched"))
  expect_true("Match_origin: predicted" %in% readLines(msp))
  expect_true("Match_inchikey14: AAAAAAAAAAAAAA" %in% readLines(msp))
  if (!is.null(xlsx))
    expect_true("inchikey14" %in% names(openxlsx::read.xlsx(xlsx,sheet="Matches")))
  z$compounds$retention_coordinate <- c(1.02,3.01)
  z$ri_calibration <- structure(list(fraction=.01),class="RIcalibration")
  again <- identifyCompounds(z,db,ncores=1L)
  expect_identical(again$compounds$retention_coordinate,z$compounds$retention_coordinate)
  expect_identical(again$identification$calibration,z$ri_calibration)
  expect_identical(again$compounds$match_library_id,z$compounds$match_library_id)
})

test_that("a coupled batch searches a shared component only once", {
  db <- mini_icicle()
  P <- rbind(c(5,10,3),c(9,3,7))
  batch <- structure(list(coupled=list(P=P,coefficients=P,mass=c(33,43,72)),areas=rbind(c(2,3),c(1,0),c(3,0)),
    retentionIndices=data.frame(compound=c(2,1),retention_index=c(1020,1000),ri_phase="DB5")),
    class="GCMSbatch")
  a <- searchICICLE(batch,index=db,ncores=1L)
  expect_equal(a$queries$samples_present,c(3,1))
  expect_equal(a$queries$query_RI,c(1000,1020))
  expect_equal(nrow(a$queries),2)
  batch$retentionIndices$ri_phase <- "DBWAX"
  expect_error(searchICICLE(batch,index=db),"DB-5")
})

test_that("first-hit calibration uses labelled queries and respects the search policy", {
  db <- mini_icicle()
  x <- c("33"=5,"43"=10,"72"=3)
  S <- matrix(x,60L,3L,byrow=TRUE,dimnames=list(NULL,names(x)))
  a <- searchICICLE(S,1000+0:59,db,ncores=1L)
  key <- a$matches$inchikey14[a$matches$rank==1]
  key[seq(1,60,by=2)] <- "absent"
  key[60L] <- NA_character_
  cal <- calibrateICICLE(a,key)
  expect_equal(cal$n,59)
  expect_equal(cal$correct,29)
  expect_equal(cal$absent,30)
  b <- searchICICLE(S,1000+0:59,db,confidence=cal,ncores=1L)
  expect_equal(b$matches[names(a$matches)],a$matches)
  expect_true(all(is.na(b$matches$p_correct[b$matches$rank>1])))
  prob <- b$matches$p_correct[b$matches$rank==1]
  expect_true(all(prob>=0 & prob<=1))
  expect_equal(sum(b$matches$p_correct[b$matches$rank==1][1:59]),29,tolerance=1e-4)
  z <- searchICICLE(x,1000,db,n_matches=1,confidence=cal,ncores=1L)
  expect_equal(z$matches$p_correct,b$matches$p_correct[1])
  expect_error(searchICICLE(x,1000,db,preset="simple",confidence=cal),"same index")
  expect_error(calibrateICICLE(a,rep("absent",60)),"both correct")
  expect_error(calibrateICICLE(a,"absent"),"per query")
  expect_error(calibrateICICLE(a,key,rerank=TRUE),"audit=TRUE")
})

test_that("the conditional objective is invariant to group offsets and has the correct gradient", {
  Z <- matrix(sin(1:24),4L)
  offset <- c(3,0,-1,-1,2,4)
  y <- c(1,0,0,.5,.5,0)
  sizes <- c(2L,4L)
  f <- function(b,z=offset) icicle_loss_cpp(Z,z,y,sizes,b)
  b <- c(.25,-.2,0,1.3)
  expected <- vapply(seq_along(b),function(j) {
    step <- diag(4L)[j,]*1e-6
    (f(b+step)$loss-f(b-step)$loss)/2e-6
  },0.)
  expect_equal(f(b)$gradient,expected,tolerance=1e-6)
  expect_equal(f(b),f(b,offset+rep(c(800,-1000),sizes)),tolerance=1e-8)
  expect_error(icicle_loss_cpp(Z,offset,y,c(1L,4L),b),"Incomplete")
})

test_that("local training cross-fits by compound and keeps candidate retrieval fixed", {
  dest <- tempfile()
  dir.create(dest)
  files <- icicle_paths(dest,0L)
  k <- seq_len(30L)
  spectra <- matrix(0,518L,30L)
  spectra[1:2,] <- c(30,20)
  spectra[cbind(k+5L,k)] <- 95
  spectra[cbind(k+50L,k)] <- 15
  keys <- paste0(strrep("Q",12),LETTERS[1+(k-1)%/%26],LETTERS[1+(k-1)%%26])
  icicle_write_cpp(files$files,files$indexes,0L,0L,30L,spectra,
    rbind(1000+k,rep(20,30))*1e5,keys,rep("C",30),1L)
  db <- openICICLE(dest)
  S <- t(spectra[,rep(k,3L)])
  # Include overlapping peaks in the second replicate. Exact copies
  # alone can leave a zero adjustment at the optimum.
  S[31:60,] <- .45*S[k,] + .55*S[c(2:30,1L),]
  query_ri <- 1000+rep(k,3L)+rep(c(0,1,2),each=30L)
  a <- searchICICLE(S,query_ri,db,ncores=1L,audit=TRUE)
  expect_equal(nrow(a$candidates),nrow(a$evidence))
  expect_equal(a$matches$score,a$matches$spectral_score+a$matches$ri_score)
  expect_error(calibrateICICLE(a,rep(keys[1],90L),rerank=TRUE),"two distinct")
  known <- c(keys,keys,rep("absent",30L))
  model <- calibrateICICLE(a,known,rerank=TRUE)
  expect_equal(model$folds,5L)
  expect_equal(model$distinct,30L)
  expect_equal(model$ranking_n,60L)
  expect_true(all(is.finite(model$adjustment)))
  alt <- searchICICLE(S,query_ri,db,ncores=2L,audit=TRUE,confidence=model)
  expect_identical(alt$candidates$library_id,a$candidates$library_id)
  expect_equal(alt$matches$score,alt$matches$spectral_score+alt$matches$ri_score)
  expect_true(all(is.finite(alt$matches$p_correct[alt$matches$rank==1L])))
  expect_false(identical(alt$matches$score,a$matches$score))
  expect_error(calibrateICICLE(alt,known),"fresh standards")
})
