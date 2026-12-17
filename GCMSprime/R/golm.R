# The Golm export encodes analyte metadata as repeated Synon fields.
# Keep the original text and separate the MDN35 index from DB5 searches.
golm_record <- function(rec, filename) {
  synonyms <- rec$fields$value[tolower(rec$fields$tag)=="synon"]
  field <- function(key) {
    pattern <- paste0("^",key,"\\s*:\\s*")
    value <- grep(pattern,synonyms,value=TRUE,ignore.case=TRUE)
    if (!length(value)) return(NA_character_)
    trimws(sub(pattern,"",value[1L],ignore.case=TRUE))
  }
  name <- field("MST N")
  if (!is.na(name) && nzchar(name)) rec$metadata$name <- name
  if (is.na(rec$metadata$inchikey)) rec$metadata$inchikey <- field("InChIKey")
  raw <- field("RI")
  if (is.null(rec$indices) && !is.na(raw)) {
    value <- if (grepl(",",raw,fixed=TRUE))
      sub(",",".",gsub(".","",raw,fixed=TRUE),fixed=TRUE) else raw
    ri <- suppressWarnings(as.numeric(value))
    column <- if (grepl("VAR5",filename,ignore.case=TRUE)) "VAR5" else
      if (grepl("MDN35",filename,ignore.case=TRUE)) "MDN35" else "unknown"
    if (is.finite(ri) && ri>0)
      rec$indices <- data.frame(id=rec$metadata$id,value=ri,
        phase_class=if (column=="VAR5") "DB5" else "unknown",column=column,
        convention=if (grepl("_ALK_",filename,ignore.case=TRUE)) "alkane" else "unknown",
        origin="unknown",source=rec$metadata$source,raw=raw)
  }
  rec
}
