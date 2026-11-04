#' Combine DLNMs using Super Learner
#'
#' @param results A named list of outputs from \code{SLdata()}, fitted to the same
#'   observations and evaluated under the same exposure intervention.
#' @param CI Confidence level, default 0.95.
#' @param K Number of cross-validation folds. Default \code{10} uses 10-fold cross-validation. 
#'   \code{K = NULL} uses leave-one-out cross-validation.
#' @param seed Seed for the shared random folds when \code{K} is supplied, default 123. 
#' @param nworkers Number of R processes for the delete-one jackknife, default 1.
#' @param verbose Whether to print progress, default \code{FALSE}.
#' @return A list with \code{least.squares} and \code{poisson}, each containing
#'   \code{estimate} and \code{ci}.
#' @export
SuperLearner <- function(results, CI = 0.95, K = 10, seed = 123,
                         nworkers = 1, verbose = FALSE) {
  M <- length(results)
  if(any(vapply(results, function(result) is.null(result$data) ||
                !identical(result$estimand, "ratio"), logical(1)))) {
    stop("Regenerate results with SLdata() for streaming Super Learner.")
  }
  y <- results[[1]]$y
  n <- length(y)
  nworkers <- min(nworkers, n)
  model.names <- names(results)
  if(is.null(model.names)) model.names <- paste0("model", seq_len(M))

  fold <- integer(0)
  if(!is.null(K)) {
    set.seed(seed)
    if(K < n) fold <- sample(rep(seq_len(K), length.out = n))
  }

  prepared <- lapply(results, function(result) {
    if(verbose) cat("Preparing Super Learner CV:", result$package, "\n")
    utils::getFromNamespace("SLinit", result$package)(result$data, fold)
  })
  mu <- do.call(cbind, lapply(prepared, "[[", "mu"))
  colnames(mu) <- model.names
  delta <- vapply(prepared, "[[", numeric(1), "delta")
  methods <- c("least.squares", "poisson")
  estimate <- vapply(methods, function(method) {
    weights <- SLweights(y, mu, method == "least.squares")$weights
    sum(weights[weights > 0] * delta[weights > 0])
  }, numeric(1))
  state <- list(ptr = lapply(prepared, "[[", "ptr"),
                delete = lapply(results, function(result) utils::getFromNamespace("SLdelete", result$package)),
                y = y, model.names = model.names)

  if(nworkers > 1) {
    # parallel
    thread.names <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                      "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS")
    thread.env <- Sys.getenv(thread.names, unset = NA_character_)
    on.exit({
      Sys.unsetenv(names(thread.env)[is.na(thread.env)])
      if(any(!is.na(thread.env))) do.call(Sys.setenv, as.list(thread.env[!is.na(thread.env)]))
    }, add = TRUE)
    do.call(Sys.setenv, as.list(stats::setNames(rep("1", length(thread.names)), thread.names)))
    cl <- parallel::makePSOCKcluster(nworkers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    init.worker <- function(results, fold, cache, libpaths, model.names) {
      .libPaths(libpaths)
      loadNamespace("mDLNM")
      prepared <- lapply(seq_along(results), function(k) {
        utils::getFromNamespace("SLinit", results[[k]]$package)(results[[k]]$data, fold, cache[[k]])
      })
      assign(".mDLNM.SL", list(ptr = lapply(prepared, "[[", "ptr"),
             delete = lapply(results, function(result) utils::getFromNamespace("SLdelete", result$package)),
             y = results[[1]]$y, model.names = model.names), envir = .GlobalEnv)
      NULL
    }
    environment(init.worker) <- baseenv()
    parallel::clusterCall(cl, init.worker, results, fold,
                          lapply(prepared, "[[", "cache"), .libPaths(), model.names)
    state <- prepared <- NULL
  }

  estimate.loo <- matrix(NA_real_, n, 2)
  batch <- max(100L, 2L * nworkers)
  for(start in seq.int(1L, n, by = batch)) {
    index <- seq.int(start, min(start + batch - 1L, n))
    if(nworkers > 1) {
      value <- parallel::parLapplyLB(cl, index, SLjackknife)
    } else {
      value <- lapply(index, SLjackknife, state = state)
    }
    estimate.loo[index, ] <- do.call(rbind, value)
    if(verbose) cat("Super Learner deletion", tail(index, 1), "/", n, "\n")
  }
  out <- list()
  for(j in seq_along(methods)) {
    se <- (n - 1) / sqrt(n) * stats::sd(estimate.loo[, j])
    ci <- stats::setNames(estimate[j] + c(-1, 1) * stats::qnorm((1 + CI) / 2) * se,
                         c("lower", "upper"))
    out[[methods[j]]] <- list(estimate = unname(estimate[j]), ci = ci)
  }
  return(out)
}

SLjackknife <- function(i, state = NULL) {
  if(is.null(state)) state <- get(".mDLNM.SL", envir = .GlobalEnv)
  value <- lapply(seq_along(state$ptr), function(k) state$delete[[k]](state$ptr[[k]], i))
  mu <- do.call(cbind, lapply(value, "[[", "mu"))
  colnames(mu) <- state$model.names
  delta <- vapply(value, "[[", numeric(1), "delta")
  estimate <- vapply(c(TRUE, FALSE), function(least.squares) {
    weights <- SLweights(state$y[-i], mu, least.squares)$weights
    sum(weights[weights > 0] * delta[weights > 0])
  }, numeric(1))
  estimate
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
