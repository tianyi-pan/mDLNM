#' Combine DLNMs using Super Learner
#'
#' @param results A named list of outputs from \code{SLdata()}, fitted to the same
#'   observations and evaluated under the same exposure intervention.
#' @param CI Confidence level, default 0.95.
#' @seealso \code{SLdata}
#' @export
SuperLearner <- function(results, CI = 0.95) {
  K <- length(results)
  if(K < 2) stop("At least two models are required.")
  if(any(vapply(results, function(result) !identical(result$estimand, "ratio"), logical(1)))) {
    stop("Regenerate results with SLdata() to obtain mortality ratios.")
  }
  y <- results[[1]]$y
  n <- length(y)
  model.names <- names(results)
  if(is.null(model.names)) model.names <- paste0("model", seq_len(K))

  mu <- do.call(cbind, lapply(results, "[[", "mu.loo"))
  delta <- stats::setNames(vapply(results, "[[", numeric(1), "delta"), model.names)
  delta.loo <- do.call(cbind, lapply(results, "[[", "delta.loo"))

  fit.weights <- function(y, mu, least.squares) {
    keep <- is.finite(y) & rowSums(!is.finite(mu)) == 0
    y <- y[keep]
    mu <- mu[keep, , drop = FALSE]
    if(!length(y)) stop("No finite validation observations remain.")
    if(any(y < 0) || any(mu < 0) || any(y > 0 & rowSums(mu) == 0)) {
      stop("Count outcomes and means must be nonnegative, with a positive candidate mean for each positive outcome.")
    }
    positive <- y > 0
    if(!least.squares && !any(positive)) {
      totals <- colSums(mu)
      w <- as.numeric(totals == min(totals))
      return(list(weights = stats::setNames(w / sum(w), model.names), cv.loss = min(totals)))
    }
    # Scale the free weights so extreme deletion means can receive tiny weights.
    baseline <- which.min(apply(mu, 2, max))
    model.order <- c(setdiff(seq_len(K), baseline), baseline)
    mu <- mu[, model.order, drop = FALSE]
    D <- sweep(mu[, seq_len(K - 1), drop = FALSE], 1, mu[, K], "-")
    scale <- pmax(1, apply(abs(D), 2, max) / max(1, y, mu[, K]))
    D <- sweep(D, 2, scale, "/")
    loss <- function(w) {
      fitted <- as.vector(mu %*% w)
      if(least.squares) return(sum((y - fitted)^2))
      sum(fitted) - sum(y[positive] * log(fitted[positive]))
    }
    gradient <- function(a) {
      w <- a / scale
      fitted <- as.vector(mu %*% c(w, 1 - sum(w)))
      if(least.squares) return(as.vector(2 * crossprod(D, fitted - y)))
      residual <- rep(1, length(y))
      residual[positive] <- 1 - y[positive] / fitted[positive]
      as.vector(crossprod(D, residual))
    }
    a <- rep(1 / K, K - 1)
    ui <- rbind(-1 / scale, diag(K - 1))
    ci <- c(-1, rep(0, K - 1))
    value <- loss(c(a / scale, 1 - sum(a / scale)))
    # Stop before restarting the barrier optimizer on a rounded boundary.
    for(iter in seq_len(100)) {
      a <- stats::constrOptim(theta = a,
                             f = function(a) loss(c(a / scale, 1 - sum(a / scale))),
                             grad = gradient, ui = ui, ci = ci, mu = 1e-5, method = "BFGS",
                             control = list(reltol = 1e-12, maxit = 1000),
                             outer.iterations = 1)$par
      if(any(ui %*% a - ci <= 0)) break
      next.value <- loss(c(a / scale, 1 - sum(a / scale)))
      if(abs(next.value - value) < 1e-10 * (1 + abs(next.value))) break
      value <- next.value
    }
    w <- pmax(c(a / scale, 1 - sum(a / scale)), 0)
    w <- w / sum(w)
    cv.loss <- loss(w)
    # Include exact vertices when a single learner minimizes the loss.
    vertices <- diag(K)
    vertex.loss <- apply(vertices, 1, loss)
    if(min(vertex.loss) < cv.loss) {
      w <- vertices[which.min(vertex.loss), ]
      cv.loss <- min(vertex.loss)
    }
    return(list(weights = stats::setNames(w[order(model.order)], model.names), cv.loss = cv.loss))
  }

  out <- list()
  for(method in c("least.squares", "poisson")) {
    least.squares <- method == "least.squares"
    fitted <- fit.weights(y, mu, least.squares)
    estimate <- sum(fitted$weights * delta)
    weights.loo <- matrix(NA_real_, n, K, dimnames = list(results[[1]]$row.id, model.names))
    estimate.loo <- numeric(n)
    for(i in seq_len(n)) {
      mu.i <- do.call(cbind, lapply(results, function(result) result$mu.lto[i, -i]))
      weights.loo[i, ] <- fit.weights(y[-i], mu.i, least.squares)$weights
      estimate.loo[i] <- sum(weights.loo[i, ] * delta.loo[i, ])
    }
    se <- sqrt((n - 1) / n * sum((estimate.loo - mean(estimate.loo))^2))
    ci <- stats::setNames(estimate + c(-1, 1) * stats::qnorm((1 + CI) / 2) * se, c("lower", "upper"))
    out[[method]] <- list(weights = fitted$weights, estimate = estimate, se = se, ci = ci,
                          weights.loo = weights.loo, estimate.loo = estimate.loo,
                          cv.loss = fitted$cv.loss)
  }
  out$model.estimates <- delta
  out$estimand <- "ratio"
  out$theta <- stats::setNames(vapply(results, "[[", numeric(1), "theta"), model.names)
  return(out)
}
