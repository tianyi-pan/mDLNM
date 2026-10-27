#' AIC-weighted averaging with two confidence intervals
#'
#' @param results A named list of at least two outputs from \code{AICdata()},
#'   using the same observations, reference records, and exposure intervention.
#'   Model variances are taken from these prepared results.
#' @param CI Confidence level, default 0.95.
#' @return A list with \code{AIC_conventional} and \code{AIC_cAIC}, each
#'   containing \code{weights}, \code{estimate}, jackknife \code{se} and
#'   \code{ci}, \code{se.conventional}, \code{ci.conventional},
#'   \code{weights.loo}, \code{estimate.loo}, and \code{aic}.
#'   Shared \code{model.estimates}, \code{model.variances}, the candidates'
#'   fixed \code{theta} values, and \code{estimand = "ratio"} are returned
#'   at the top level.
#' @seealso \code{AICdata}
#' @export
AICaverage <- function(results, CI = 0.95) {
  K <- length(results)
  if(K < 2) stop("At least two models are required.")
  n <- length(results[[1]]$delta.loo)
  model.names <- names(results)
  if(is.null(model.names)) model.names <- paste0("model", seq_len(K))

  delta <- stats::setNames(vapply(results, "[[", numeric(1), "delta"), model.names)
  variances <- stats::setNames(vapply(results, "[[", numeric(1), "variance"), model.names)
  delta.loo <- vapply(results, "[[", numeric(n), "delta.loo")
  z <- stats::qnorm((1 + CI) / 2)

  out <- list()
  for(criterion in c("AIC_conventional", "AIC_cAIC")) {
    aic <- stats::setNames(vapply(results, function(result) result$aic[[criterion]], numeric(1)), model.names)
    aic.loo <- vapply(results, function(result) result$aic.loo[, criterion], numeric(n))
    weights <- exp(-0.5 * (aic - min(aic)))
    weights <- weights / sum(weights)
    estimate <- sum(weights * delta)
    weights.loo <- matrix(NA_real_, n, K, dimnames = list(results[[1]]$row.id, model.names))
    estimate.loo <- numeric(n)
    for(i in seq_len(n)) {
      w <- exp(-0.5 * (aic.loo[i, ] - min(aic.loo[i, ])))
      weights.loo[i, ] <- w / sum(w)
      estimate.loo[i] <- sum(weights.loo[i, ] * delta.loo[i, ])
    }
    se <- sqrt((n - 1) / n * sum((estimate.loo - mean(estimate.loo))^2))
    se.conventional <- sqrt(sum(weights * (variances + (delta - estimate)^2)))
    ci <- stats::setNames(estimate + c(-1, 1) * z * se, c("lower", "upper"))
    ci.conventional <- stats::setNames(estimate + c(-1, 1) * z * se.conventional, c("lower", "upper"))

    out[[criterion]] <- list(weights = weights, estimate = estimate, se = se, ci = ci,
                            se.conventional = se.conventional, ci.conventional = ci.conventional,
                            weights.loo = weights.loo, estimate.loo = estimate.loo, aic = aic)
  }
  out$model.estimates <- delta
  out$model.variances <- variances
  out$estimand <- "ratio"
  out$theta <- stats::setNames(vapply(results, "[[", numeric(1), "theta"), model.names)
  return(out)
}
