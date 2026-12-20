# Rebuild the offline example from the first 256 public ICICLE predictions.
# Run at the checkout root with the new GCMSprime package installed.
library(GCMSprime)
make_example <- function(cache_dir=tools::R_user_dir("GCMSprime","cache"),
                         dest="GCMSprime/inst/icicle/example") {
  path <- importlib("ICICLE",icicle_parts=0,download_only=TRUE,cache_dir=cache_dir)
  if (!dir.exists(dest)) dir.create(dest,recursive=TRUE)
  h <- hdf5r::H5File$new(path[[1]],"r")
  on.exit(h$close_all())
  r <- hdf5r::H5File$new(attr(path,"icicle_ri")[[1]],"r")
  on.exit(r$close_all(),add=TRUE)
  i <- seq_len(256L)
  stopifnot(GCMSprime:::icicle_first_mass(h)==0L)
  keys <- GCMSprime:::icicle_key_reader(h[["inchikey14"]])(i)
  pred <- GCMSprime:::icicle_ri_reader(r,"part00",h[["intensities"]]$dims[2],db5=TRUE)(i,keys)
  smiles <- as.character(h[["smiles"]][i])
  x <- h[["intensities"]][34:551,i,drop=FALSE]
  GCMSprime:::icicle_write_cpp(file.path(dest,"part00.sqlite"),file.path(dest,"part00.idx"),
    0L,0L,length(i),x,pred,keys,smiles,1L)
  print(round(sort(setNames(x[,9],33:550),decreasing=TRUE)[1:15]/max(x[,9])*100,1))
  cat(keys[9],smiles[9],pred[1,9]/1e5,"\n")
}
make_example()
