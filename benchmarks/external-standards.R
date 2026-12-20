# Rscript benchmarks/external-standards.R
# A complete simulated experiment for GCMSprime >= 0.1.0.9026.
# Requires ncdf4 and openxlsx. All files are created in the R session's
# temporary directory. The artificial ion patterns are for testing only.
library(GCMSprime)
set.seed(58203)
root <- tempfile("external-")
ladder <- file.path(root, "standards")
pure <- file.path(ladder, "pure")
dir.create(pure, recursive = TRUE)

# Five alkanes with distinct molecular ions, two targets and a large impurity.
time <- seq_len(208) / 60
mz <- sort(unique(c(43,57,71,85,99,113,14*(7:11)+2,61,72,81,91,104,144,157,175)))
labels <- c(paste0("C", 7:11), "A", "B", "solvent")
S <- matrix(0, 8, length(mz), dimnames = list(labels, mz))
S[1:5, as.character(c(43,57,71,85,99,113))] <- rep(c(70,100,60,55,40,31), each = 5)
for (i in 1:5) S[i, as.character(14*(6+i)+2)] <- 18
S["A", c("61","72","81","91")] <- c(42,38,95,24)
S["B", c("144","157","175","91")] <- c(88,31,43,20)
S["solvent", c("104","43")] <- c(100,50)
msp <- tempfile(fileext = ".msp")
records <- lapply(1:8, function(i) {
  nz <- which(S[i,] > 0)
  c(paste("Name:", labels[i]), paste("RI_DB5:", 100*(6+i)),
    paste("Num Peaks:", length(nz)), paste(mz[nz], S[i,nz], collapse = "; "))
})
writeLines(unlist(records), msp)
lib <- readMSP(msp)
S <- S / rowSums(S)

# A and B have known response ratios to their nearest alkanes, C8 and C10.
rf <- c(A = 1.4, B = .70)
scans <- setNames(c(30,66,100,138,178,70,133,173), labels)
gain <- setNames(c(.85,.95,1,1.1,1.2,.95*rf["A"],1.1*rf["B"],1), labels)
start <- as.POSIXct("2026-04-04 15:00:00", tz = "UTC")
write_run <- function(file, compounds, mass, run) {
  H <- vapply(scans[compounds], function(j) dnorm(seq_along(time)-j, sd = 1.6),
              numeric(length(time)))
  area <- gain[compounds] * 1.2e5 * (mass / .001)^.87
  Y <- H %*% (as.numeric(area) * S[compounds,,drop = FALSE])
  Y[] <- rpois(length(Y), Y + .5)
  writeGCMSCDF(Y, file, time = time, mass = mz, acquired_at = start + run * 3600)
}

conc <- c(.001,.002,.004,.008,.016)
vol <- c(1,1.25,1.5,1,1.25)
injected <- numeric()
for (i in seq_along(conc)) for (tag in c("ladder","A","B")) {
  text <- format(conc[i], decimal.mark = if (i %% 2) "," else ".")
  id <- paste(tag, text, sep = "_")
  injected[id] <- vol[i]
  vial <- paste0(id, ".cdf")
  m <- conc[i] * vol[i]
  if (tag == "ladder")
    write_run(file.path(ladder, vial), labels[1:5], rep(m,5), length(injected))
  else
    write_run(file.path(pure, vial), c(tag,"solvent"), c(m,.025), length(injected))
}

# The acquisition order is the reverse of the alphabetical order.
u <- matrix(c(.005,.007,.003,.004), 2, byrow = TRUE, dimnames = list(c("z","a"),c("A","B")))
for (i in 1:2)
  write_run(file.path(root, paste0(rownames(u)[i], ".cdf")), colnames(u), u[i,], 20+i)
args <- list(nwindows = 1L, ncores = 1L, correlation = "none", dispersion = 1, precluster = 5L,
             psf_control = list(kernel_est = dnorm(-7:7,sd = 1.6), maxiter = 1L),
             control = list(profile_cycles = 0L, original_cleanup = FALSE))
fit <- do.call(gcmsDeco, c(list(cdf_file = root, output_dir = tempfile("results-"),
                    batch = list(coupling = list(cycles = 1L, initial_cycles = 1L, rounds = 1L))), args))
stopifnot(identical(fit$samples$sample_name, c("z","a")), length(fit$standards) == 5,
          length(fit$pure_standards) == 10, all(!grepl("/pure/", fit$samples$alkanes_file)))
h <- librarySearch(coef(fit), lib, ri_tolerance = Inf, method = "cosine", n_matches = 1)$matches
ids <- setNames(h$name, h$compound)
std <- standardPeaks(fit$standards, library = lib, ri_tolerance = 10, deco = args)
pure_std <- standardPeaks(fit$pure_standards, "pure", library = lib, deco = args)
stopifnot(all(std$use), all(pure_std$use), nrow(std) == 25, nrow(pure_std) == 10)
alk <- calibrateAmounts(std, injection_volume = injected)
target <- calibrateAmounts(pure_std, injection_volume = injected)

vi <- c(2,1.5)
ve <- setNames(c(100,60), fit$samples$sample_id)
evaluate <- function(cal, factors = NULL) {
  z <- quantify(fit, cal, extraction_volume = rev(ve), injection_volume = vi,
                response_factors = factors, identifications = ids, rt_tolerance = .2)
  i <- match(z$sample, fit$samples$sample_id)
  j <- match(z$analyte, colnames(u))
  z$truth <- u[cbind(i,j)] * ve[i] / vi[i]
  z <- z[!is.na(z$truth),]
  z$relative_error <- z$amount_ug / z$truth - 1
  z[, c("sample","analyte","standard","status","amount_ug","lower_ug","upper_ug",
        "truth","relative_error")]
}
a <- evaluate(alk)
b <- evaluate(alk, rf)
p <- evaluate(target)
tab <- rbind(cbind(method = "ladder",a), cbind(method = "corrected",b), cbind(method = "pure",p))
print(tab)
# Without response correction the expected mass ratio is R^(1/0.87).
stopifnot(nrow(a) == 4, nrow(b) == 4, nrow(p) == 4, all(tab$status == "ok"),
          max(abs(a$amount_ug / a$truth / rf[a$analyte]^(1/.87) - 1)) < .04,
          max(abs(b$relative_error)) < .04, max(abs(p$relative_error)) < .04)
