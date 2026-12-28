# Independent computation of factor scores for ordered and numeric items. No
# function of lavaan is used.
#
# A model is a list: loadings (items x factors), nu, theta (unique variances),
# common (a list of vectors c: the residual covariance matrix is diag(theta) +
# sum of c c'; two vectors may not concern the same item), tau (a list with the
# thresholds of each item, NULL for a numeric item), mean and cov (moments of
# the factors).

# log(1 - exp(x)) for x < 0
log1mexp <- function(x) ifelse(x > -0.693, log(-expm1(x)), log1p(-exp(x)))

# log(pnorm(b) - pnorm(a)) for a < b, accurate in the tails
log_interval <- function(a, b) {
  positive <- a > 0
  old <- a
  a[positive] <- -b[positive]
  b[positive] <- -old[positive]
  out <- numeric(length(a))
  cross <- b > 0
  out[cross] <- log1p(-(pnorm(a[cross]) + pnorm(-b[cross])))
  upper <- pnorm(b[!cross], log.p = TRUE)
  lower <- pnorm(a[!cross], log.p = TRUE)
  out[!cross] <- upper + log1mexp(lower - upper)
  # very narrow intervals: the density in the middle
  width <- b - a
  middle <- (a + b) / 2
  narrow <- which(is.finite(width) & width * pmax(1, abs(middle)) < 1e-4)
  out[narrow] <- log(width[narrow]) + dnorm(middle[narrow], log = TRUE) +
    width[narrow]^2 * (middle[narrow]^2 - 1) / 24
  out
}

# log density of one item, with the first derivative and the information, for
# a vector of linear predictors x
item_terms <- function(x, y, lower, upper, sd, ordered) {
  if (!ordered) {
    return(list(l = dnorm(y, x, sd, log = TRUE), s = (y - x) / sd^2,
                w = rep(1 / sd^2, length(x))))
  }
  a <- (lower - x) / sd
  b <- (upper - x) / sd
  l <- log_interval(a, b)
  ratio <- function(z) {
    if (is.finite(z[1])) exp(dnorm(z, log = TRUE) - l) else 0 * x
  }
  pa <- ratio(a)
  pb <- ratio(b)
  a <- if (is.finite(lower)) a else 0
  b <- if (is.finite(upper)) b else 0
  list(l = l, s = -(pb - pa) / sd,
       w = pmax((pb - pa)^2 + b * pb - a * pa, 0) / sd^2)
}

reference_model <- function(loadings, nu, theta, common, tau, mean, cov) {
  block <- integer(nrow(loadings))
  for (k in seq_along(common)) block[common[[k]] != 0] <- k
  list(loadings = loadings, nu = nu, theta = theta, common = common,
       tau = tau, mean = as.numeric(mean), cov = cov, block = block)
}

# log-likelihood of one case, with gradient and Hessian
case_loglik <- function(m, y, eta) {
  d <- length(eta)
  x <- as.numeric(m$nu + m$loadings %*% eta)
  sd <- sqrt(m$theta)
  ordered <- !vapply(m$tau, is.null, NA)
  bound <- vapply(seq_along(y), function(j) {
    if (!ordered[j] || is.na(y[j])) c(0, 0) else
      c(-Inf, m$tau[[j]], Inf)[y[j] + 0:1]
  }, c(0, 0))
  term <- function(j, shift = 0) {
    item_terms(x[j] + shift, y[j], bound[1, j], bound[2, j], sd[j],
               ordered[j])
  }
  observed <- which(!is.na(y))
  out <- list(l = 0, g = numeric(d), h = matrix(0, d, d))
  for (j in observed[m$block[observed] == 0]) {
    t <- term(j)
    out$l <- out$l + t$l
    out$g <- out$g + t$s * m$loadings[j, ]
    out$h <- out$h + t$w * tcrossprod(m$loadings[j, ])
  }
  # items with a common residual: integrate over the common part
  for (k in setdiff(unique(m$block[observed]), 0)) {
    js <- observed[m$block[observed] == k]
    far <- max(0, vapply(js, function(j) {
      v <- if (ordered[j]) bound[is.finite(bound[, j]), j] else y[j]
      max(0, abs(v - x[j]) / max(abs(m$common[[k]][j]), sd[j]))
    }, 0))
    evaluate <- function(u) {
      lp <- dnorm(u, log = TRUE)
      s <- matrix(0, length(u), d)
      w <- list()
      for (j in js) {
        t <- term(j, m$common[[k]][j] * u)
        lp <- lp + t$l
        s <- s + outer(t$s, m$loadings[j, ])
        w[[length(w) + 1]] <- t$w
      }
      list(lp = lp, s = s, w = w)
    }
    u <- seq(-14 - far, 14 + far, length.out = 2001)
    for (r in 1:6) { # zoom in on the relevant part
      lp <- evaluate(u)$lp
      range <- range(which(lp > max(lp) - 45))
      if (diff(range) > 600) break
      step <- u[2] - u[1]
      u <- seq(u[range[1]] - step, u[range[2]] + step, length.out = 2001)
    }
    e <- evaluate(u)
    p <- exp(e$lp - max(e$lp))
    out$l <- out$l + max(e$lp) + log(sum(p) * (u[2] - u[1]))
    p <- p / sum(p)
    score <- colSums(p * e$s)
    out$g <- out$g + score
    out$h <- out$h - crossprod(sqrt(p) * e$s) + tcrossprod(score)
    for (i in seq_along(js)) {
      out$h <- out$h + sum(p * e$w[[i]]) * tcrossprod(m$loadings[js[i], ])
    }
  }
  out
}

# the mode of the posterior (EBM scores): Newton-Raphson with step halving
posterior_mode <- function(m, y, precision = solve(m$cov), maxit = 500) {
  objective <- function(eta) {
    r <- case_loglik(m, y, eta)
    dev <- as.numeric(precision %*% (eta - m$mean))
    list(f = -r$l + sum(dev * (eta - m$mean)) / 2, g = dev - r$g,
         h = r$h + precision)
  }
  eta <- m$mean
  now <- objective(eta)
  converged <- FALSE
  for (i in seq_len(maxit)) {
    step <- tryCatch(solve(now$h, now$g), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step))) break
    decrease <- sum(step * now$g)
    if (decrease < 1e-22 ||
          sqrt(sum(step^2)) < 1e-12 * (1 + sqrt(sum(eta^2)))) {
      eta <- eta - step
      converged <- TRUE
      break
    }
    a <- 1
    repeat {
      new <- objective(eta - a * step)
      if (is.finite(new$f) && new$f <= now$f - 1e-4 * a * decrease +
            1e-13 * (1 + abs(now$f))) break
      a <- a / 2
      if (a < 1e-12) break
    }
    if (a < 1e-12) {
      converged <- sqrt(sum(step^2)) < 1e-7
      break
    }
    eta <- eta - a * step
    now <- new
  }
  acov <- tryCatch(solve(objective(eta)$h), error = function(e) NA * m$cov)
  list(eta = eta, se = sqrt(pmax(diag(acov), 0)), converged = converged)
}
