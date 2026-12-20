# Input spectra in rows, with nominal mass column names. RI is measured on
# a DB-5-family phase. 'keys' holds one verified connectivity per query.
# Example:
#   library(GCMSprime)
#   db <- openICICLE()
#   run <- benchmarkICICLE(S, ri, keys, db, ncores=16)
#   run$summary
# Use a different panel of standards to fit a local confidence model.
benchmarkICICLE <- function(S, ri, keys, index, preset="fast", ncores=16L,
                            confidence=NULL) {
  key <- toupper(substr(trimws(keys),1,14))
  stopifnot(nrow(S)==length(ri),length(key)==length(ri),!anyDuplicated(key),
            all(is.finite(ri)),all(grepl("^[A-Z]{14}$",key)))
  gc()
  elapsed <- system.time(res <- GCMSprime::searchICICLE(S, ri=ri, index=index,
    preset=preset, ncores=ncores, n_matches=20L, audit=TRUE,
    confidence=confidence))[["elapsed"]]
  hits <- res$matches
  shortlisted <- res$candidates
  same <- hits$inchikey14==key[hits$query]
  in_pool <- shortlisted$inchikey14==key[shortlisted$query]
  stopifnot(!anyDuplicated(hits[c("query","inchikey14")]))
  summary <- data.frame(parts=paste(index$parts,collapse="+"),preset=preset,
    n=length(key),records=sum(index$rows),pairs=res$counts[["kept_pairs"]],
    shortlist=length(unique(shortlisted$query[in_pool])),
    top1=sum(same & hits$rank==1),top5=sum(same & hits$rank<=5),
    top20=sum(same & hits$rank<=20),seconds=elapsed,threads=res$threads)
  if (!is.null(confidence)) {
    first <- hits$rank==1L
    p <- hits$p_correct[first]
    outcome <- same[first]
    summary$brier <- mean((p-outcome)^2)
    summary$mean_probability <- mean(p)
    summary$high_confidence <- sum(p>=.9)
    summary$correct_high <- sum(p>=.9 & outcome)
  }
  list(summary=summary,results=res)
}
