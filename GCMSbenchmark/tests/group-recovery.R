source(system.file("benchmarks", "simulated-16.R", package = "GCMSbenchmark", mustWork = TRUE))
matched <- data.frame(sample = c("a","b","a","b","b"), estimate_id = c(1,1,2,2,3),
  truth_id = c("A","A","B","C","B"), factor_id = c("w","w","x","x","y"))
counts <- c(A=2L, B=2L, C=2L)
out <- benchmarkGroupRecovery("test", 4L, c("w","x","y","z"),
  c(matched$factor_id, "z", NA), matched, counts)
z <- out$summary
stopifnot(z$groups==4, z$groups_with_calls==4, z$represented==3, z$supported==3,
          z$one_to_one==1, z$complete_one_to_one==1, z$mixed==1, z$split==1,
          z$unsupported==1, z$linked_tp==5, identical(out$groups$correct_occurrences,c(2L,2L,1L,0L)))
none <- benchmarkGroupRecovery("test", 2L, c("x","y"), "x", matched[FALSE,], counts)$summary
stopifnot(none$represented==0,none$unsupported==2,none$groups_with_calls==1,none$one_to_one==0)
