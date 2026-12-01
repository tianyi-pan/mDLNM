#' Combine DLNMs using Super Learner
#'
#' @param results A named list of outputs from \code{SLdata()}, fitted to the same
#'   observations and evaluated under the same exposure intervention.
#' @param CI Confidence level, default 0.95.
#' @param K Number of cross-validation folds. Default \code{10} uses 10-fold cross-validation. 
#'   \code{K = NULL} uses leave-one-out cross-validation.
#' @param seed Seed for the shared random folds when \code{K} is supplied, default 123. 
#' @param nthreads Number of OpenMP threads for Super Learner preparation and
#'   K-fold prediction, default 1.
#' @param verbose Whether to print progress, default \code{FALSE}.
#' @param nworkers Alias for \code{nthreads}. 
#' @return A list with \code{least.squares} and \code{poisson}, each containing
#'   \code{estimate} and \code{ci} for the weighted average of model-specific
#'   ratios, \code{estimate.mean} and \code{ci.mean}
#'   for the ratio after combining predicted means, and the named full-data SL
#'   \code{weights}. Both calculations use the same weights and delete-one
#'   jackknife, evaluating predictions on all original reference records.
#' @export
SuperLearner <- function(results, CI = 0.95, K = 10, seed = 123,
                         nthreads = 1, verbose = FALSE, nworkers = NULL) {
  if(!is.null(nworkers)) nthreads <- nworkers
  M <- length(results)
  y <- results[[1]]$y
  n <- length(y)
  nthreads <- min(nthreads, n)
  model.names <- names(results)
  if(is.null(model.names)) model.names <- paste0("model", seq_len(M))

  fold <- integer(0)
  if(!is.null(K)) {
    set.seed(seed)
    fold <- sample(rep(seq_len(K), length.out = n))
  }

  prepared <- NULL
  on.exit({
    prepared <- NULL
    gc()
  }, add = TRUE)
  prepared <- lapply(results, function(result) {
    if(verbose) cat("Preparing Super Learner CV:", result$package, "\n")
    utils::getFromNamespace("SLinit", result$package)(result$data, fold, nthreads, verbose)
  })
  mu <- do.call(cbind, lapply(prepared, "[[", "mu"))
  colnames(mu) <- model.names
  delta <- vapply(prepared, "[[", numeric(1), "delta")
  log.total <- vapply(prepared, "[[", numeric(2), "log.total")
  methods <- c("least.squares", "poisson")
  weights <- lapply(methods, function(method) SLweights(y, mu, method == "least.squares")$weights)
  estimate <- vapply(weights, function(w) {
    sum(w[w > 0] * delta[w > 0])
  }, numeric(1))
  estimate.mean <- vapply(weights, function(w) {
    total <- sweep(log.total[, w > 0, drop = FALSE], 2, log(w[w > 0]), "+")
    shift <- apply(total, 1, max)
    total <- shift + log(rowSums(exp(total - shift)))
    exp(total[2] - total[1])
  }, numeric(1))
  delete <- lapply(results, function(result) utils::getFromNamespace("SLdelete", result$package))

  estimate.loo <- matrix(NA_real_, n, 2)
  estimate.mean.loo <- matrix(NA_real_, n, 2)
  for(i in seq_len(n)) {
    value <- lapply(seq_along(prepared), function(k) delete[[k]](prepared[[k]]$ptr, i, nthreads))
    mu.i <- do.call(cbind, lapply(value, "[[", "mu"))
    colnames(mu.i) <- model.names
    delta.i <- vapply(value, "[[", numeric(1), "delta")
    log.total.i <- vapply(value, "[[", numeric(2), "log.total")
    estimate.i <- vapply(c(TRUE, FALSE), function(least.squares) {
      weights <- SLweights(y[-i], mu.i, least.squares)$weights
      keep <- weights > 0
      total <- sweep(log.total.i[, keep, drop = FALSE], 2, log(weights[keep]), "+")
      shift <- apply(total, 1, max)
      total <- shift + log(rowSums(exp(total - shift)))
      c(sum(weights[keep] * delta.i[keep]), exp(total[2] - total[1]))
    }, numeric(2))
    estimate.loo[i, ] <- estimate.i[1, ]
    estimate.mean.loo[i, ] <- estimate.i[2, ]
    if(verbose && (i %% 100 == 0 || i == n)) {
      cat("Super Learner deletion", i, "/", n, "\n")
    }
  }
  out <- list()
  for(j in seq_along(methods)) {
    se <- (n - 1) / sqrt(n) * stats::sd(estimate.loo[, j])
    ci <- stats::setNames(estimate[j] + c(-1, 1) * stats::qnorm((1 + CI) / 2) * se,
                         c("lower", "upper"))
    se.mean <- (n - 1) / sqrt(n) * stats::sd(estimate.mean.loo[, j])
    ci.mean <- stats::setNames(estimate.mean[j] + c(-1, 1) * stats::qnorm((1 + CI) / 2) * se.mean,
                              c("lower", "upper"))
    out[[methods[j]]] <- list(estimate = unname(estimate[j]), ci = ci, weights = weights[[j]],
                              estimate.mean = unname(estimate.mean[j]), ci.mean = ci.mean)
  }
  return(out)
}

SLweights <- function(y, mu, least.squares) {
  weights <- stats::setNames(numeric(ncol(mu)), colnames(mu))
  keep <- is.finite(y)
  y <- y[keep]
  mu <- mu[keep, , drop = FALSE]
  # excludes failed candidate models following superlearner package
  limit <- 100 * max(y)
  valid <- colSums(!is.finite(mu) | mu > limit) == 0
  if(!any(valid)) stop("No models pass the validation prediction check.")
  mu <- mu[, valid, drop = FALSE]
  M <- ncol(mu)
  positive <- y > 0
  loss <- function(w) {
    fitted <- as.vector(mu %*% w)
    if(least.squares) return(sum((y - fitted)^2))
    sum(fitted) - sum(y[positive] * log(fitted[positive]))
  }
  if(M == 1) {
    weights[valid] <- 1
    return(list(weights = weights, cv.loss = loss(1)))
  }
  D <- sweep(mu[, seq_len(M - 1), drop = FALSE], 1, mu[, M], "-")
  # C = 1: optimize a = scale * w.
  scale <- pmax(1, apply(abs(D), 2, max))
  D <- sweep(D, 2, scale, "/")
  gradient <- function(a) {
    w <- a / scale
    fitted <- as.vector(mu %*% c(w, 1 - sum(w)))
    if(least.squares) return(as.vector(2 * crossprod(D, fitted - y)))
    residual <- rep(1, length(y))
    residual[positive] <- 1 - y[positive] / fitted[positive]
    as.vector(crossprod(D, residual))
  }
  ui <- rbind(-1 / scale, diag(M - 1))
  ci <- c(-1, rep(0, M - 1))
  a <- stats::constrOptim(theta = scale / M,
                          f = function(a) {
                            w <- a / scale
                            loss(c(w, 1 - sum(w)))
                          },
                          grad = gradient, ui = ui, ci = ci, mu = 1e-5, method = "BFGS")$par
  w <- a / scale
  w <- pmax(c(w, 1 - sum(w)), 0)
  w <- w / sum(w)
  cv.loss <- loss(w)
  weights[valid] <- w
  return(list(weights = weights, cv.loss = cv.loss))
}
