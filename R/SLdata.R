#' Prepare quantities for Super Learner
#'
#' @param object A fitted negative-binomial DLNM.
#' @param dat.c Required counterfactual data, including the full exposure
#'   histories, on the predictor scale expected by \code{predict()}.
#' @param ... Passed to the model-specific method, including \code{verbose}
#'   and \code{nthreads} (default 1).
#' @seealso \code{SuperLearner}
#' @export
SLdata <- function(object, dat.c, ...) {
  # Register the model method when a saved fit is used without library(mDLNM).
  switch(class(object)[1],
         acmeDLNM_fit = loadNamespace("SIaceDLNM"),
         sidDLNM_fit = loadNamespace("SIdrfDLNM"),
         aceDLNMadditive_fit = loadNamespace("aceDLNMadditive"),
         drfDLNMadditive_fit = loadNamespace("drfDLNMadditive"))
  UseMethod("SLdata")
}
