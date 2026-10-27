#' Prepare quantities for AIC-weighted averaging
#'
#' @param object A fitted negative-binomial DLNM.
#' @param dat.c Required counterfactual data, as in \code{SLdata()}.
#' @param ... Passed to the model preparation method, including \code{verbose}
#'   and \code{nthreads} (default 1).
#' @seealso \code{AICaverage}, \code{SLdata}
#' @export
AICdata <- function(object, dat.c, ...) {
  SLdata(object, dat.c = dat.c, ..., AIC.only = TRUE)
}
