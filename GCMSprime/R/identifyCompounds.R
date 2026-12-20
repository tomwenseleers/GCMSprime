#' Annotate recovered GC/MS compounds and export library matches
#'
#' Add retention indices and ranked library matches to an existing deconvolution,
#' without refitting its profiles or spectra.
#' @param x A gcmsDeco object.
#' @param library A GCMSlibrary or an ICICLE index returned by \code{\link{setupICICLE}}.
#' @param ... Search options passed to librarySearch(), including calibration,
#'   phase, ri_tolerance, method and n_matches.
#' @param msp_file Optional new annotated MSP output path.
#' @param xlsx_file Optional Excel output path with compound, match and calibration sheets.
#' @return The gcmsDeco object with identification (a GCMSmatches object), retention
#'   indices and best-match columns in compounds. The first requested method supplies
#'   the best-match columns; all requested methods remain in identification$matches.
#' @details The original compound names, factorization and fitted ion totals are
#'   preserved. Library names are tentative annotations. MSP files include the
#'   RI, column class, original fitted ion total and best-match description.
#'   Excel includes every returned match and the accepted alkane calibration anchors.
#'   Explicit assignments of unlabelled reference RI phases are recorded in the
#'   compound table, match table, Run sheet and MSP annotation.
#'   Supply output paths to export companion files from a saved fit.
#' @seealso [calibrateRI()], [librarySearch()], [gcmsDeco()]
#' @examples
#' # Given a saved deconvolution and an imported spectral library:
#' \dontrun{
#' cal <- calibrateRI("alkanes.cdf", carbon=7:23)
#' identified <- identifyCompounds(fit, lib, calibration=cal, phase="DB5",
#'   ri_tolerance=30, n_matches=5, method=c("stein_scott","hellinger"),
#'   msp_file="sample_identified.msp", xlsx_file="sample_identified.xlsx")
#' identified$identification$matches
#' }
#' @export
identifyCompounds <- function(x,library,...,msp_file=NULL,xlsx_file=NULL) {
  if(!inherits(x,"GCMSdeco")) stop("x must be a gcmsDeco fit.")
  begun<-proc.time()[['elapsed']]
  found<-librarySearch(x,library,...)
  q<-found$queries;c<-x$compounds;at<-match(c$compound,q$compound)
  c$retention_coordinate<-q$retention_coordinate[at];c$retention_index<-q$query_RI[at]
  c$ri_phase<-rep(found$settings$phase,nrow(c));c$identification_status<-q$status[at]
  hits<-found$matches
  best<-hits[hits$method==found$settings$method[1L]&hits$rank==1,,drop=FALSE]
  at<-match(c$compound,best$compound)
  for(field in c('name','cas','library_id','score','delta_RI','method','source','source_file','source_id','source_record','format','origin','ri_origin','ri_phase','ri_assumed')) {
    value<-best[[field]]
    c[[paste0('match_',field)]]<-if(is.null(value)) rep(NA,nrow(c)) else value[at]
  }
  # A second annotation must not retain an earlier ranker's confidence.
  c$match_inchikey14 <- c$match_smiles <- c$match_p_correct <- NULL
  if (identical(found$settings$method,"ICICLE")) {
    for (field in intersect(c("inchikey14","smiles","p_correct"),names(best)))
      c[[paste0("match_",field)]] <- best[[field]][at]
  }
  x$compounds<-c;x$identification<-found
  x$seconds['librarySearch']<-found$seconds
  if(!is.null(msp_file)) {
    GCMS_write_msp(x$model,x$time,x$mass,msp_file,c,GCMS_ion_threshold(x))
    x$msp_file<-normalizePath(msp_file,winslash='/')
  }
  if(!is.null(xlsx_file)) {
    GCMS_write_xlsx(x$model,x$time,x$mass,c,xlsx_file,x$cdf_file,x$alkanes_file,x$seconds,
      matches=found$matches,calibration=found$calibration,search_settings=found$settings,
      ion_threshold=GCMS_ion_threshold(x))
    x$xlsx_file<-normalizePath(xlsx_file,winslash='/')
  }
  x$seconds['total']<-x$seconds['total']+proc.time()[['elapsed']]-begun
  x
}
