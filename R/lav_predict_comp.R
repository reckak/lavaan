# ordered (or mixed) data: the scores of composites (c <~ x1 + x2 + x3)
#
# a composite is a deterministic function of the latent responses x* of its
# indicators: c = w'x*, with x* ~ N(mu, T). The likelihood of the observed
# indicators, given the composite, is based on the conditional distribution of
# x* given c: normal, with mean mu + b (c - w'mu), where b = T w / (w'T w), and
# covariance matrix S = T - T w w'T / (w'T w). (Given c, x* does not depend on
# the other latent variables, or on the other observed variables.)
#
# For every composite, there are three possibilities (for each missing data
# pattern, see lav_predict_comp_pattern()):
# 1. one or more indicators are missing. The covariance matrix of the observed
#    indicators given c is not singular: they are items with loadings b, and
#    residual covariance matrix S, just like the indicators of a factor
# 2. all the indicators are observed, and numeric: c is known
# 3. all the indicators are observed, and some of them are ordered: S is
#    singular (S w = 0), and the values of c are restricted: x* must be in a
#    region between the thresholds. We need the probability of this region,
#    given c: see lav_predict_comp_prob()
#
# In the last case, the log-likelihood is a concave function of c, but not
# always smooth:
# - one ordered indicator: it is constant between two thresholds (if there are
#   no numeric indicators), and -Inf elsewhere
# - two ordered indicators: the first derivative is not continuous
# so that the usual functions (Newton-Raphson, Gauss-Hermite quadrature) can
# not be used: see lav_predict_comp_newton() and lav_predict_comp_eap()

# the composites of a single block: a list with (for each composite) the column
# in LAMBDA, the indicators, their weights and covariance matrix, the variance
# of the composite, and the slopes of the indicators on the composite. NULL if
# there are no composites
lav_predict_comp_setup <- function(mlist = NULL) {
  mm_wmat <- mlist$wmat
  if (is.null(mm_wmat)) {
    return(NULL)
  }
  lapply(which(colSums(mm_wmat != 0) > 0), function(k) {
    idx <- which(mm_wmat[, k] != 0)
    if (any(mlist$theta[idx, -idx] != 0)) {
      lav_msg_stop(gettext(
        "factor scores are not available (yet) for ordered data, if there are
        covariances between the indicators of a composite and other
        variables."))
    }
    w <- unname(mm_wmat[idx, k])
    cov_x <- unname(mlist$theta[idx, idx, drop = FALSE])
    tw <- drop(cov_x %*% w)
    var_c <- sum(w * tw)
    list(col = unname(k), idx = unname(idx), w = w, cov = cov_x, var = var_c,
         slopes = tw / var_c)
  })
}

# the loadings of all the items, including the indicators of the composites
# (their loadings in dat$lambda are zero): which latent variables are related to
# which items?
lav_predict_comp_lambda <- function(dat = NULL) {
  lambda <- dat$lambda
  for (comp in dat$comp) {
    lambda[comp$idx, comp$col] <- comp$slopes
  }
  lambda
}

# ML scores without a finite solution, see lav_predict_batch_extreme(). For the
# indicators of the composites, the same conditions apply: the probability of
# the region goes to one if all the categories are the lowest or the highest
# ones, in the right direction.
# If there is only a single ordered indicator, and no other item, all the values
# between the thresholds have the same likelihood: undetermined
lav_predict_comp_extreme <- function(dat = NULL) {
  if (length(dat$comp) == 0L) {
    return(lav_predict_batch_extreme(dat))
  }
  dat1 <- dat
  dat1$lambda <- lav_predict_comp_lambda(dat)
  dat1$ord_idx <- c(dat$ord_idx, dat$ord_idx_comp)
  dat1 <- lav_predict_batch_extreme(dat1)
  items <- c(dat$ord_idx, dat$num_idx)
  for (comp in dat$comp) {
    if (length(comp$idx) > 1L || !comp$idx %in% dat$ord_idx_comp) next
    nonzero <- dat$lambda[items, comp$col] != 0
    other <- !is.na(dat$y[, items, drop = FALSE]) %*% nonzero > 0
    left <- !is.na(dat1$y[, items, drop = FALSE]) %*% nonzero > 0
    flat <- which(!other | (!left & dat1$infinite[, comp$col] == 0))
    dat1$infinite[flat, comp$col] <- 0
    dat1$undetermined[flat, comp$col] <- TRUE
  }
  for (nm in c("y", "na_idx", "infinite", "undetermined")) {
    dat[[nm]] <- dat1[[nm]]
  }
  dat
}

# the indicators of the composites as usual items: with loadings, but the
# residual covariance matrix ('theta') is singular
lav_predict_comp_items <- function(dat = NULL) {
  dat$ord_idx <- c(dat$ord_idx, dat$ord_idx_comp)
  dat$num_idx <- setdiff(seq_along(dat$theta_sd), dat$ord_idx)
  dat$theta <- diag(dat$theta_sd^2, nrow = length(dat$theta_sd))
  for (block in dat$blocks) {
    dat$theta[block$idx, block$idx] <- block$theta
  }
  for (comp in dat$comp) {
    idx <- comp$idx
    mean_c <- drop(dat$offset[, idx, drop = FALSE] %*% comp$w)
    dat$offset[, idx] <- dat$offset[, idx, drop = FALSE] -
      tcrossprod(mean_c, comp$slopes)
    dat$theta[idx, idx] <- comp$cov - tcrossprod(comp$slopes) * comp$var
  }
  dat$lambda <- lav_predict_comp_lambda(dat)
  dat$comp <- NULL
  dat
}

# as lav_predict_batch_scores(), if there are composites (dat$comp)
lav_predict_comp_scores <- function(dat = NULL, acov = FALSE, eap = FALSE,
                                    eap_args = list()) {
  ncase <- nrow(dat$y)
  d <- ncol(dat$lambda)
  out <- list(eta = matrix(as.numeric(NA), ncase, d), done = logical(ncase),
              acov = matrix(as.numeric(NA), ncase, d * d),
              no_curvature = logical(ncase))
  items <- unlist(lapply(dat$comp, "[[", "idx"))
  id <- lav_predict_row_id(is.na(dat$y[, items, drop = FALSE]) + 0)
  for (rows in split(seq_len(ncase), id)) {
    dat_p <- lav_predict_comp_pattern(lav_predict_batch_subset(dat, rows))
    res <- lav_predict_comp_known(dat_p, acov = acov, eap = eap,
                                  eap_args = eap_args)
    out$eta[rows, ] <- res$eta
    out$done[rows] <- res$done
    if (acov || eap) {
      out$acov[rows, ] <- res$acov
      out$no_curvature[rows] <- res$done & rowSums(is.na(res$acov)) > 0
    }
  }
  if (!acov && !eap) {
    out$acov <- NULL
  }
  out
}

# all the cases have the same missing data pattern (for the indicators of the
# composites): divide the composites over the three possibilities (see the top
# of this file). Returns dat, with
# - the indicators of the composites with missing indicators as usual items
# - known: the columns of the composites that are known, and their values
#   (known_eta)
# - sing: a list, for the other composites (if any indicators are observed)
lav_predict_comp_pattern <- function(dat = NULL) {
  ncase <- nrow(dat$y)
  known <- integer(0L)
  known_eta <- matrix(0, ncase, 0L)
  sing <- list()
  for (comp in dat$comp) {
    obs <- which(!is.na(dat$y[1L, comp$idx]))
    idx <- comp$idx[obs]
    ord <- idx %in% dat$ord_idx_comp
    # the means of the indicators
    mu <- dat$offset[, comp$idx, drop = FALSE]
    mean_c <- drop(mu %*% comp$w)
    if (length(obs) == 0L) next

    if (length(obs) < length(comp$idx)) {
      b <- comp$slopes[obs]
      resid <- comp$cov[obs, obs, drop = FALSE] - tcrossprod(b) * comp$var
      dat$lambda[idx, comp$col] <- b
      dat$offset[, idx] <- dat$offset[, idx, drop = FALSE] -
        tcrossprod(mean_c, b)
      dat$theta_sd[idx] <- sqrt(diag(resid))
      dat$ord_idx <- c(dat$ord_idx, idx[ord])
      dat$num_idx <- c(dat$num_idx, idx[!ord])
      if (length(obs) > 1L) {
        dat$blocks <- c(dat$blocks, list(
          lav_predict_theta_block_prep(theta = resid, idx = idx, ord = ord)
        ))
      }
      next
    }

    y_num <- dat$y[, idx[!ord], drop = FALSE]
    shift <- drop(y_num %*% comp$w[!ord])
    if (!any(ord)) {
      known <- c(known, comp$col)
      known_eta <- cbind(known_eta, shift)
      next
    }

    # the ordered indicators, given the numeric ones
    v <- comp$cov[ord, ord, drop = FALSE]
    m <- mu[, ord, drop = FALSE]
    if (!all(ord)) {
      reg <- comp$cov[ord, !ord, drop = FALSE] %*%
        solve(comp$cov[!ord, !ord, drop = FALSE])
      v <- v - reg %*% comp$cov[!ord, ord, drop = FALSE]
      v <- (v + t(v)) / 2
      m <- m + tcrossprod(y_num - mu[, !ord, drop = FALSE], reg)
    }
    w <- comp$w[ord]
    lower <- dat$lower[, idx[ord], drop = FALSE]
    upper <- dat$upper[, idx[ord], drop = FALSE]
    item <- list(
      col = comp$col, lower = lower, upper = upper, m = m, shift = shift,
      region = lav_predict_comp_region(v = v, w = w), mixed = !all(ord),
      # p(numeric indicators | c) = p(c | numeric) p(numeric) / p(c)
      mean1 = shift + drop(m %*% w), var1 = sum(w * (v %*% w)),
      mean0 = mean_c, var0 = comp$var
    )
    # the possible values: min and max, and the values where the derivative is
    # not continuous (two ordered indicators)
    w_l <- rep(w, each = ncase) * lower
    w_u <- rep(w, each = ncase) * upper
    a <- pmin(w_l, w_u)
    b <- pmax(w_l, w_u)
    cuts <- cbind(rowSums(a), rowSums(b))
    if (length(w) == 2L) {
      kinks <- cbind(a[, 1L] + b[, 2L], b[, 1L] + a[, 2L])
      kinks[!is.finite(kinks)] <- -Inf
      kinks <- pmax(kinks, cuts[, 1L])
      cuts <- cbind(cuts[, 1L], pmin(kinks[, 1L], kinks[, 2L]),
                    pmax(kinks[, 1L], kinks[, 2L]), cuts[, 2L])
    }
    item$cuts <- cuts + shift
    # somewhere between these limits
    sd_m <- rep(sqrt(diag(v)), each = ncase)
    start <- pmin(pmax(m, lower), upper)
    margin <- 0.5 * pmin(sd_m, upper - lower)
    start <- pmin(pmax(start, lower + margin), upper - margin)
    item$start <- shift + drop(start %*% w)
    sing <- c(sing, list(item))
  }
  dat$comp <- NULL
  dat$known <- known
  dat$known_eta <- unname(known_eta)
  dat$sing <- sing
  d <- ncol(dat$lambda)
  dat$lambda2 <- dat$lambda[, rep(seq_len(d), d), drop = FALSE] *
    dat$lambda[, rep(seq_len(d), each = d), drop = FALSE]
  dat$cache <- new.env(parent = emptyenv()) # depends on the blocks
  dat$units <- lav_predict_batch_units(dat)
  dat
}

# rows of the elements of dat, including dat$sing
lav_predict_comp_subset <- function(dat = NULL, idx = NULL) {
  dat <- lav_predict_batch_subset(dat, idx)
  dat$sing <- lapply(dat$sing, lav_predict_comp_item, idx = idx)
  dat
}

# rows of a single element of dat$sing
lav_predict_comp_item <- function(item = NULL, idx = NULL) {
  for (nm in c("lower", "upper", "m", "cuts")) {
    item[[nm]] <- item[[nm]][idx, , drop = FALSE]
  }
  for (nm in c("shift", "mean1", "mean0", "start")) {
    item[[nm]] <- item[[nm]][idx]
  }
  item
}

# keep the latent variables 'keep' only, for given values of the other ones
# ('eta_rest'), or, if eta_rest = NULL, by integrating over the other ones
# (which do not have any items)
lav_predict_comp_keep <- function(dat = NULL, keep = NULL, eta_rest = NULL) {
  d <- ncol(dat$lambda)
  rest <- setdiff(seq_len(d), keep)
  mu <- dat$mu[, keep, drop = FALSE]
  if (is.null(eta_rest)) {
    v_inv <- solve(solve(dat$v_inv)[keep, keep, drop = FALSE])
  } else {
    v_inv <- dat$v_inv[keep, keep, drop = FALSE]
    mu <- mu - (eta_rest - dat$mu[, rest, drop = FALSE]) %*%
      dat$v_inv[rest, keep, drop = FALSE] %*% solve(v_inv)
    dat$offset <- dat$offset +
      tcrossprod(eta_rest, dat$lambda[, rest, drop = FALSE])
  }
  pos <- matrix(seq_len(d * d), d, d)
  dat$mu <- mu
  dat$v_inv <- v_inv
  dat$lambda <- dat$lambda[, keep, drop = FALSE]
  dat$lambda2 <- dat$lambda2[, as.numeric(pos[keep, keep]), drop = FALSE]
  dat$scale <- dat$scale[keep]
  dat$sing <- lapply(dat$sing, function(item) {
    item$col <- match(item$col, keep)
    item
  })
  dat
}

# the scores, for the output of lav_predict_comp_pattern(): first, condition on
# the composites that are known
lav_predict_comp_known <- function(dat = NULL, acov = FALSE, eap = FALSE,
                                   eap_args = list()) {
  known <- dat$known
  if (length(known) == 0L) {
    return(lav_predict_comp_sing(dat, acov = acov, eap = eap,
                                 eap_args = eap_args))
  }
  ncase <- nrow(dat$y)
  d <- ncol(dat$lambda)
  keep <- setdiff(seq_len(d), known)
  out <- list(eta = matrix(0, ncase, d), done = rep(TRUE, ncase),
              acov = matrix(0, ncase, d * d))
  out$eta[, known] <- dat$known_eta
  if (length(keep) > 0L) {
    res <- lav_predict_comp_sing(
      lav_predict_comp_keep(dat, keep = keep, eta_rest = dat$known_eta),
      acov = acov, eap = eap, eap_args = eap_args
    )
    pos <- matrix(seq_len(d * d), d, d)
    out$eta[, keep] <- res$eta
    out$done <- res$done
    if (acov || eap) {
      out$acov[, as.numeric(pos[keep, keep])] <- res$acov
    }
  }
  out
}

# the scores, if there are no known composites
lav_predict_comp_sing <- function(dat = NULL, acov = FALSE, eap = FALSE,
                                  eap_args = list()) {
  if (length(dat$sing) == 0L) {
    return(lav_predict_batch_scores(dat, acov = acov, eap = eap,
                                    eap_args = eap_args))
  }
  out <- lav_predict_comp_newton(dat, acov = acov && !eap)
  out$done <- out$converged & as.logical(dat$observed)
  idx <- which(out$done)
  if (eap && length(idx) > 0L) {
    post <- lav_predict_comp_eap(
      dat = lav_predict_comp_subset(dat, idx),
      mode = out$eta[idx, , drop = FALSE], eap_args = eap_args
    )
    out$eta[idx, ] <- post$eta
    out$acov <- matrix(as.numeric(NA), nrow(dat$y), ncol(dat$lambda)^2)
    out$acov[idx, ] <- post$acov
  }
  out
}

# the parts of lav_predict_comp_prob() and lav_predict_comp_loglik() that do not
# depend on the case: x ~ N(m, v), and c = w'x
# - slopes, sd: the slopes and standard deviations of the conditional
#   distribution of x given c
# - ord, chol: the order of the variables (the last one is a function of c and
#   the other ones), and the Cholesky factor of the conditional covariance
#   matrix of all the variables but the last one
# - faces: the same, for the other variables given one of the variables
lav_predict_comp_region <- function(v = NULL, w = NULL, faces = TRUE) {
  p <- length(w)
  out <- list(w = w, v = v)
  if (p == 1L) {
    return(out)
  }
  vw <- drop(v %*% w)
  var_c <- sum(w * vw)
  s <- v - tcrossprod(vw) / var_c
  last <- which.max(abs(w) * sqrt(diag(v)))
  out$ord <- c(seq_len(p)[-last], last)
  out$chol <- t(chol(s[-last, -last, drop = FALSE]))
  out$slopes <- vw / var_c
  out$sd <- sqrt(diag(s))
  if (faces) {
    out$faces <- lapply(seq_len(p), function(j) {
      reg <- v[-j, j] / v[j, j]
      face <- lav_predict_comp_region(
        v = v[-j, -j, drop = FALSE] - tcrossprod(reg) * v[j, j], w = w[-j],
        faces = FALSE
      )
      face$reg <- reg
      face
    })
  }
  out
}

# the (fixed) points in (0, 1)^ndim to integrate over 'ndim' variables. If
# there are several variables: quasi-random points, 'folded' so that the
# integrand is a periodic function (which is more accurate)
lav_predict_comp_points <- function(ndim = 0L, coarse = FALSE,
                                    npoints = 300L) {
  if (ndim == 0L) {
    return(matrix(0.5, 1L, 1L))
  }
  if (ndim == 1L) {
    n <- if (coarse) 40L else 100L
    return(matrix((seq_len(n) - 0.5) / n))
  }
  if (coarse) {
    npoints <- min(npoints, 200L)
  }
  u <- lav_predict_ghk_points(ndim = ndim, npoints = npoints)
  1 - abs(2 * u - 1)
}

# the log of P(lower < x < upper | w'x = c), where x ~ N(m, v), and optionally
# its first derivative with respect to c, for every element of c (with the
# corresponding rows of lower, upper, and m)
#
# as in the GHK simulator, the variables are drawn one by one from truncated
# normal distributions, given the previous ones. The bounds of a variable are
# its own thresholds, and the values for which it is still possible that
# w'x = c, given the thresholds of the remaining variables. The last variable
# is known if c and the other variables are known, and the variable before the
# last one does not need to be drawn. Therefore, the result is exact if there
# are two variables, and three variables only need a one-dimensional integral
lav_predict_comp_prob <- function(c = NULL, lower = NULL, upper = NULL,
                                  m = NULL, region = NULL, coarse = FALSE,
                                  npoints = 300L, deriv = FALSE) {
  n <- length(c)
  w <- region$w
  p <- length(w)
  if (p == 1L) {
    x <- c / w
    tol <- 1e-10 * sqrt(region$v[1L]) # rounding errors
    out <- x < lower[, 1L] - tol | x > upper[, 1L] + tol
    return(list(logp = ifelse(out, -Inf, 0), d1 = numeric(n)))
  }
  u <- lav_predict_comp_points(p - 2L, coarse = coarse, npoints = npoints)
  npoints <- nrow(u)
  chunk_size <- max(1L, 100000L %/% npoints)
  if (n > chunk_size) {
    out <- lapply(split(seq_len(n), (seq_len(n) - 1L) %/% chunk_size),
      function(i) {
        lav_predict_comp_prob(
          c = c[i], lower = lower[i, , drop = FALSE],
          upper = upper[i, , drop = FALSE], m = m[i, , drop = FALSE],
          region = region, coarse = coarse, npoints = npoints, deriv = deriv
        )
      }
    )
    return(list(
      logp = unlist(lapply(out, "[[", "logp"), use.names = FALSE),
      d1 = unlist(lapply(out, "[[", "d1"), use.names = FALSE)
    ))
  }

  ord <- region$ord
  w <- w[ord]
  slopes <- region$slopes[ord]
  dev <- c - drop(m %*% region$w)
  lower <- lower[, ord, drop = FALSE]
  upper <- upper[, ord, drop = FALSE]
  m <- m[, ord, drop = FALSE] + outer(dev, slopes)
  # the range of w'x for the remaining variables
  w_l <- rep(w, each = n) * lower
  w_u <- rep(w, each = n) * upper
  rest_min <- pmin(w_l, w_u)
  rest_max <- pmax(w_l, w_u)
  for (j in rev(seq_len(p - 1L))) {
    rest_min[, j] <- rest_min[, j] + rest_min[, j + 1L]
    rest_max[, j] <- rest_max[, j] + rest_max[, j + 1L]
  }

  e <- de <- vector("list", p - 1L) # draws, and their derivatives
  rest <- matrix(c, n, npoints) # c, minus the part of the previous variables
  drest <- 1
  logw <- matrix(0, n, npoints)
  dlogw <- matrix(0, n, npoints)
  for (j in seq_len(p - 1L)) {
    l_jj <- region$chol[j, j]
    mean_j <- matrix(m[, j], n, npoints)
    dmean_j <- slopes[j]
    for (i in seq_len(j - 1L)) {
      mean_j <- mean_j + region$chol[j, i] * e[[i]]
      if (deriv) {
        dmean_j <- dmean_j + region$chol[j, i] * de[[i]]
      }
    }
    lo <- (rest - (if (w[j] > 0) rest_max else rest_min)[, j + 1L]) / w[j]
    up <- (rest - (if (w[j] > 0) rest_min else rest_max)[, j + 1L]) / w[j]
    za <- (pmax(lo, lower[, j]) - mean_j) / l_jj
    zb <- (pmin(up, upper[, j]) - mean_j) / l_jj
    zb <- pmax(za, zb) # rounding errors
    logp <- lav_predict_batch_interval(za, zb)$logp
    logp[za == zb] <- -Inf
    logw <- logw + logp
    if (deriv) {
      # (the thresholds do not depend on c)
      dza <- ((lo > lower[, j]) * drest / w[j] - dmean_j) / l_jj
      dzb <- ((up < upper[, j]) * drest / w[j] - dmean_j) / l_jj
      dza[is.infinite(za)] <- 0
      dzb[is.infinite(zb)] <- 0
      tmp <- exp(dnorm(zb, log = TRUE) - logp) * dzb -
        exp(dnorm(za, log = TRUE) - logp) * dza
      dlogw <- dlogw + tmp
    }
    if (j < p - 1L) {
      u_j <- matrix(u[, j], n, npoints, byrow = TRUE)
      e[[j]] <- lav_predict_comp_quantile(za, zb, u_j)
      if (deriv) {
        tmp <- 0.5 * e[[j]] * e[[j]]
        de[[j]] <- (1 - u_j) * exp(tmp - 0.5 * za * za) * dza +
          u_j * exp(tmp - 0.5 * zb * zb) * dzb
        drest <- drest - w[j] * (dmean_j + l_jj * de[[j]])
      }
      rest <- rest - w[j] * (mean_j + l_jj * e[[j]])
    }
  }
  logw[is.na(logw)] <- -Inf
  top <- logw[cbind(seq_len(n), max.col(logw, ties.method = "first"))]
  weight <- exp(logw - top)
  weight[top == -Inf, ] <- 0
  sum_w <- rowSums(weight)
  out <- list(logp = top + log(sum_w / npoints), d1 = numeric(n))
  out$logp[top == -Inf] <- -Inf
  if (deriv) {
    dlogw[weight == 0] <- 0
    out$d1 <- rowSums(weight * dlogw) / pmax(sum_w, .Machine$double.xmin)
  }
  out
}

# the quantiles 'u' of the standard normal distribution, truncated to (za, zb)
lav_predict_comp_quantile <- function(za = NULL, zb = NULL, u = NULL) {
  # use the lower tail (more accurate if both bounds are large)
  flip <- za > 0
  a <- za
  b <- zb
  a[flip] <- -zb[flip]
  b[flip] <- -za[flip]
  pa <- pnorm(a)
  pb <- pnorm(b)
  u_a <- u + flip * (1 - 2 * u)
  out <- (1 - 2 * flip) * qnorm(pa + u_a * (pb - pa))
  small <- which(!(pb - pa >= 1e-200))
  if (length(small) > 0L) {
    out[small] <- lav_predict_mdist_tail(
      zl = za[small], zu = zb[small], u = u[small]
    )$z
  }
  out[] <- pmin(pmax(out, za), zb)
  out
}

# the log-likelihood of the indicators of a composite, given the composite, with
# its first and second derivatives (deriv = TRUE), for one of the elements of
# dat$sing (see lav_predict_comp_pattern()), and a value 'x' for each case
#
# if x moves, the region {x* - b x} moves in a direction with a known speed: the
# derivative of the probability is the sum over the faces of the region (one of
# the variables is equal to one of its thresholds) of the density of this
# variable, times the conditional probability for the other variables. This is
# the same problem, with one variable less
#
# 'inside': a value close to x, inside the interval between two cuts (at a cut,
# the derivatives on both sides are different)
#
# coarse = TRUE: fast, but not very accurate
lav_predict_comp_loglik <- function(x = NULL, item = NULL, inside = x,
                                    coarse = FALSE, deriv = TRUE) {
  region <- item$region
  p <- length(region$w)
  n <- length(x)
  c <- x - item$shift
  prob <- function(c, ...) {
    lav_predict_comp_prob(c = c, lower = item$lower, upper = item$upper,
                          m = item$m, region = region, coarse = coarse, ...)
  }
  d1 <- d2 <- numeric(n)
  if (deriv && coarse && p > 4L) {
    # many faces: use a finite difference (in the direction of the start values,
    # which are inside the region) for the second derivative
    out <- prob(c, deriv = TRUE)
    size <- 0.05 * sqrt(item$var1)
    h <- item$start - x
    h[abs(h) < 0.1 * size] <- 0.1 * size
    h <- sign(h) * pmin(abs(h), size)
    d1 <- out$d1
    d2 <- (prob(c + h, deriv = TRUE)$d1 - d1) / h
  } else {
    out <- prob(if (p == 1L) inside - item$shift else c,
                npoints = if (deriv) 1000L else if (p > 4L) 600L else 300L)
  }
  if (deriv && p > 1L && !(coarse && p > 4L)) {
    dev <- c - drop(item$m %*% region$w)
    for (j in seq_len(p)) {
      b <- region$slopes[j]
      face <- region$faces[[j]]
      mean_j <- item$m[, j] + b * dev
      for (side in c(-1, 1)) {
        tau <- (if (side < 0) item$lower else item$upper)[, j]
        i <- which(is.finite(tau))
        if (length(i) == 0L) next
        z <- (tau[i] - mean_j[i]) / region$sd[j]
        tmp <- lav_predict_comp_prob(
          c = (if (p == 2L) inside[i] - item$shift[i] else c[i]) -
            region$w[j] * tau[i],
          lower = item$lower[i, -j, drop = FALSE],
          upper = item$upper[i, -j, drop = FALSE],
          m = item$m[i, -j, drop = FALSE] +
            outer(tau[i] - item$m[i, j], face$reg),
          region = face, coarse = coarse, deriv = TRUE
        )
        f <- exp(dnorm(z, log = TRUE) - log(region$sd[j]) + tmp$logp -
                   out$logp[i])
        d1[i] <- d1[i] - side * b * f
        d2[i] <- d2[i] - side * b * f * (z * b / region$sd[j] + tmp$d1)
      }
    }
    d2 <- d2 - d1 * d1
  }
  logp <- out$logp
  if (item$mixed) {
    logp <- logp - 0.5 * (x - item$mean1)^2 / item$var1 +
      0.5 * (x - item$mean0)^2 / item$var0
    d1 <- d1 - (x - item$mean1) / item$var1 + (x - item$mean0) / item$var0
    d2 <- d2 - 1 / item$var1 + 1 / item$var0
  }
  list(logp = logp, d1 = d1, d2 = d2)
}

# the objective function (minus the log-posterior), with its gradient and
# Hessian, for a value of the latent variables for each case. 'seg': for each
# element of dat$sing (the columns), the interval between two cuts
lav_predict_comp_obj <- function(eta = NULL, dat = NULL, seg = NULL,
                                 coarse = FALSE) {
  d <- ncol(eta)
  out <- lav_predict_batch_obj(eta, dat, deriv = TRUE)
  for (k in seq_along(dat$sing)) {
    item <- dat$sing[[k]]
    j <- item$col
    tmp <- lav_predict_comp_loglik(
      x = eta[, j], item = item, coarse = coarse,
      inside = lav_predict_comp_inside(eta[, j], item, seg[, k])
    )
    out$obj <- out$obj - tmp$logp
    out$grad[, j] <- out$grad[, j] - tmp$d1
    out$hess[, (j - 1L) * d + j] <- out$hess[, (j - 1L) * d + j] - tmp$d2
  }
  out
}

# the limits of the intervals between two cuts, and are these limits part of
# the possible values, with a finite derivative? (If not, the log-likelihood
# goes to -Inf)
lav_predict_comp_limits <- function(item = NULL, seg = NULL) {
  i <- seq_along(seg)
  p <- length(item$region$w)
  lower <- item$cuts[cbind(i, seg)]
  upper <- item$cuts[cbind(i, seg + 1L)]
  list(
    lower = lower, upper = upper,
    lower_closed = p == 1L | lower > item$cuts[, 1L],
    upper_closed = p == 1L | upper < item$cuts[, ncol(item$cuts)]
  )
}

# the interval (between two cuts) that contains x
lav_predict_comp_seg <- function(x = NULL, item = NULL) {
  ncut <- ncol(item$cuts)
  1L + as.integer(rowSums(x >= item$cuts[, -c(1L, ncut), drop = FALSE]))
}

# a value inside the interval 'seg'
lav_predict_comp_inside <- function(x = NULL, item = NULL, seg = NULL) {
  lim <- lav_predict_comp_limits(item, seg)
  size <- sqrt(item$var1)
  lo <- ifelse(is.finite(lim$lower), lim$lower, pmin(x, lim$upper) - size)
  up <- ifelse(is.finite(lim$upper), lim$upper, pmax(x, lim$lower) + size)
  (lo + up) / 2
}

# Newton-Raphson for all the cases at once, as lav_predict_batch_newton(), if
# there are composites with ordered indicators. The objective function is
# convex, but it is only smooth between the cuts, and the values of a composite
# are limited:
# - a step ends at the first cut. There, the derivatives on both sides tell us
#   if we should go on to the next interval; if not, the composite is fixed at
#   this value (as long as this is the case)
# - the line search only uses the derivative in the direction of the step: the
#   probabilities are simulated, and are not as accurate as the derivatives
# First, use less accurate (and much faster) probabilities
#
# returns eta, converged, and optionally acov: NA if the solution is at a cut,
# as the curvature does not exist
lav_predict_comp_newton <- function(dat = NULL, acov = FALSE, max_iter = 100L,
                                    max_step = 5) {
  ncase <- nrow(dat$y)
  d <- ncol(dat$lambda)
  nsing <- length(dat$sing)
  cols <- vapply(dat$sing, "[[", integer(1L), "col")

  # start: the composites, and the expected values of the other latent variables
  eta <- dat$mu
  seg <- matrix(1L, ncase, nsing)
  for (k in seq_len(nsing)) {
    eta[, cols[k]] <- dat$sing[[k]]$start
    seg[, k] <- lav_predict_comp_seg(dat$sing[[k]]$start, dat$sing[[k]])
  }
  rest <- setdiff(seq_len(d), cols)
  if (length(rest) > 0L) {
    dev <- eta[, cols, drop = FALSE] - dat$mu[, cols, drop = FALSE]
    eta[, rest] <- dat$mu[, rest, drop = FALSE] -
      dev %*% dat$v_inv[cols, rest, drop = FALSE] %*%
        solve(dat$v_inv[rest, rest, drop = FALSE])
  }

  acov_1 <- matrix(as.numeric(NA), ncase, d * d)
  for (coarse in c(TRUE, FALSE)) {
    tol <- if (coarse) 1e-02 else 1e-04
    converged <- logical(ncase)
    active <- seq_len(ncase)
    x <- eta
    sg <- seg
    dat_a <- dat
    cur <- lav_predict_comp_obj(x, dat_a, seg = sg, coarse = coarse)
    for (iter in seq_len(max_iter)) {
      tmp <- lav_predict_comp_cross(x, dat_a, sg, cur, coarse = coarse)
      sg <- tmp$seg
      cur <- tmp$cur
      lower <- tmp$lower
      upper <- tmp$upper
      fixed <- tmp$fixed
      # a step from a limit should go in the right direction
      wait <- logical(nrow(x))
      for (h in seq_len(d + 1L)) {
        step <- lav_predict_comp_step(cur, fixed)
        out <- !fixed & ((x == lower & step > 0) | (x == upper & step < 0))
        out[is.na(out)] <- FALSE
        if (!any(out)) break
        fixed <- fixed | out
        wait <- wait | rowSums(out) > 0
      }

      size <- sqrt(rowSums((step / rep(dat$scale, each = nrow(step)))^2))
      bad <- !is.finite(size)
      done <- !bad & !wait & size <= tol
      # limit the size of the steps
      limit <- max_step * 2^max(0, iter - 20)
      alpha <- pmin(1, limit / pmax(size, .Machine$double.xmin))
      room_lo <- (x - lower) * ifelse(tmp$lower_closed, 1, 0.9)
      room_up <- (upper - x) * ifelse(tmp$upper_closed, 1, 0.9)
      ratio <- ifelse(step > 0, room_lo / step,
                      ifelse(step < 0, -room_up / step, Inf))
      ratio[is.na(ratio) | fixed] <- Inf
      alpha <- pmin(alpha, ratio[cbind(seq_len(nrow(x)), max.col(-ratio))])
      x_new <- x - alpha * step
      # exactly at the limit
      hit <- ratio <= alpha
      idx <- which(hit & step > 0 & tmp$lower_closed)
      x_new[idx] <- lower[idx]
      idx <- which(hit & step < 0 & tmp$upper_closed)
      x_new[idx] <- upper[idx]

      if (any(done)) {
        eta[active[done], ] <- x_new[done, , drop = FALSE]
        seg[active[done], ] <- sg[done, , drop = FALSE]
        converged[active[done]] <- !cur$flat[done]
        if (acov && !coarse) {
          at_cut <- fixed | (hit & (tmp$lower_closed | tmp$upper_closed))
          acov_1[active[done], ] <- lav_predict_comp_acov(
            hess = cur$hess[done, , drop = FALSE],
            fixed = at_cut[done, , drop = FALSE]
          )
        }
      }
      keep <- which(!bad & !done)
      if (length(keep) == 0L) break
      if (length(keep) < length(active)) {
        active <- active[keep]
        dat_a <- lav_predict_comp_subset(dat_a, keep)
      }
      x <- x[keep, , drop = FALSE]
      sg <- sg[keep, , drop = FALSE]
      step <- step[keep, , drop = FALSE]
      alpha <- alpha[keep]
      x_new <- x_new[keep, , drop = FALSE]
      slope <- rowSums(cur$grad[keep, , drop = FALSE] * step) # > 0

      cur <- lav_predict_comp_obj(x_new, dat_a, seg = sg, coarse = coarse)
      for (h in seq_len(30L)) {
        # (minus) the derivative in the direction of the step
        new_slope <- rowSums(cur$grad * step)
        far <- which(!(new_slope >= -0.5 * slope))
        if (length(far) == 0L) break
        alpha[far] <- alpha[far] / 2
        x_new[far, ] <- x[far, , drop = FALSE] -
          alpha[far] * step[far, , drop = FALSE]
        tmp <- lav_predict_comp_obj(
          x_new[far, , drop = FALSE], lav_predict_comp_subset(dat_a, far),
          seg = sg[far, , drop = FALSE], coarse = coarse
        )
        for (nm in c("grad", "hess")) {
          cur[[nm]][far, ] <- tmp[[nm]]
        }
        cur$flat[far] <- tmp$flat
      }
      x <- x_new
    }
    # not (yet) converged: use the last value to start the next round
    if (coarse && length(keep) > 0L) {
      eta[active, ] <- x
      seg[active, ] <- sg
    }
  }

  eta[!converged, ] <- as.numeric(NA)
  list(eta = eta, converged = converged, acov = if (acov) acov_1)
}

# the Newton-Raphson step, where the elements in 'fixed' do not change
lav_predict_comp_step <- function(cur = NULL, fixed = NULL) {
  d <- ncol(fixed)
  pos <- matrix(seq_len(d * d), d, d)
  hess <- cur$hess
  grad <- cur$grad
  for (j in which(colSums(fixed) > 0L)) {
    i <- which(fixed[, j])
    grad[i, j] <- 0
    hess[i, c(pos[j, ], pos[, j])] <- 0
    hess[i, pos[j, j]] <- 1
  }
  lav_predict_batch_solve(lav_predict_batch_chol(hess, d), grad)
}

# the current limits of the latent variables (infinite, if they are not a
# composite with ordered indicators). If the value of a composite is equal to
# one of its limits, and the objective function decreases outside of the
# current interval: go to the next interval, or if this is not possible (or if
# the objective function increases in that interval), the value is fixed
lav_predict_comp_cross <- function(x = NULL, dat = NULL, seg = NULL,
                                   cur = NULL, coarse = FALSE) {
  d <- ncol(x)
  lower <- upper <- matrix(Inf, nrow(x), d)
  lower[] <- -Inf
  lower_closed <- upper_closed <- fixed <- matrix(FALSE, nrow(x), d)
  for (k in seq_along(dat$sing)) {
    item <- dat$sing[[k]]
    j <- item$col
    lim <- lav_predict_comp_limits(item, seg[, k])
    for (side in c(-1, 1)) {
      at <- if (side < 0) {
        lim$lower_closed & x[, j] == lim$lower
      } else {
        lim$upper_closed & x[, j] == lim$upper
      }
      idx <- which(at & side * cur$grad[, j] < 0)
      if (length(idx) == 0L) next
      fixed[idx, j] <- TRUE
      if (length(item$region$w) == 1L) next
      # the next interval (with a width that is not zero)
      new_seg <- seg[idx, k] + side
      for (h in 1:2) {
        i <- new_seg >= 1L & new_seg <= 3L
        i[i] <- item$cuts[cbind(idx, new_seg)[i, , drop = FALSE]] ==
          item$cuts[cbind(idx, new_seg + 1L)[i, , drop = FALSE]]
        new_seg[i] <- new_seg[i] + side
      }
      ok <- new_seg >= 1L & new_seg <= 3L
      idx <- idx[ok]
      new_seg <- new_seg[ok]
      if (length(idx) == 0L) next
      item_i <- lav_predict_comp_item(item, idx)
      tmp <- lav_predict_comp_loglik(
        x = x[idx, j], item = item_i, coarse = coarse,
        inside = lav_predict_comp_inside(x[idx, j], item_i, new_seg)
      )
      old <- lav_predict_comp_loglik(
        x = x[idx, j], item = item_i, coarse = coarse,
        inside = lav_predict_comp_inside(x[idx, j], item_i, seg[idx, k])
      )
      grad <- cur$grad[idx, j] + old$d1 - tmp$d1
      go <- which(side * grad < 0)
      if (length(go) == 0L) next
      idx <- idx[go]
      fixed[idx, j] <- FALSE
      seg[idx, k] <- as.integer(new_seg[go])
      cur$grad[idx, j] <- grad[go]
      jj <- (j - 1L) * d + j
      cur$hess[idx, jj] <- cur$hess[idx, jj] + old$d2[go] - tmp$d2[go]
    }
    lim <- lav_predict_comp_limits(item, seg[, k])
    lower[, j] <- lim$lower
    upper[, j] <- lim$upper
    lower_closed[, j] <- lim$lower_closed
    upper_closed[, j] <- lim$upper_closed
  }
  list(seg = seg, cur = cur, lower = lower, upper = upper, fixed = fixed,
       lower_closed = lower_closed, upper_closed = upper_closed)
}

# the inverse of the Hessians. If the value of a latent variable is fixed (the
# objective function is not smooth), the curvature does not tell us how accurate
# this value is, and neither the values of the latent variables that depend on
# it: use NA
lav_predict_comp_acov <- function(hess = NULL, fixed = NULL) {
  d <- ncol(fixed)
  out <- hess
  for (i in seq_len(nrow(hess))) {
    h <- matrix(hess[i, ], d, d)
    v <- matrix(as.numeric(NA), d, d)
    fix <- which(fixed[i, ])
    free <- which(!fixed[i, ])
    if (length(free) > 0L) {
      v_free <- try(solve(h[free, free, drop = FALSE]), silent = TRUE)
      if (!inherits(v_free, "try-error")) {
        v[free, free] <- v_free
        if (length(fix) > 0L) {
          sd1 <- sqrt(pmax(diag(v_free), 0))
          reg <- (v_free %*% h[free, fix, drop = FALSE]) / sd1 *
            rep(sqrt(1 / pmax(diag(h)[fix], 1e-300)), each = length(free))
          bad <- free[rowSums(abs(reg) > 1e-08) > 0]
          v[bad, ] <- as.numeric(NA)
          v[, bad] <- as.numeric(NA)
        }
      }
    }
    out[i, ] <- as.numeric(v)
  }
  out
}

# EAP for all the cases, as lav_predict_batch_eap(), if there are composites
# with ordered indicators. There is no need to integrate over latent variables
# without any observed indicator
lav_predict_comp_eap <- function(dat = NULL, mode = NULL, eap_args = list()) {
  d <- ncol(mode)
  items <- c(dat$ord_idx, dat$num_idx)
  active <- (!is.na(dat$y[, items, drop = FALSE])) %*%
    (dat$lambda[items, , drop = FALSE] != 0) > 0
  active[, vapply(dat$sing, "[[", integer(1L), "col")] <- TRUE
  eta <- mode
  acov <- matrix(0, nrow(mode), d * d)
  v <- solve(dat$v_inv)
  id <- lav_predict_row_id(+active)
  for (idx in split(seq_along(id), id)) {
    a <- which(active[idx[1L], ])
    dat_a <- lav_predict_comp_subset(dat, idx)
    if (length(a) < d) {
      dat_a <- lav_predict_comp_keep(dat_a, keep = a)
    }
    tmp <- lav_predict_comp_eap_active(
      dat_a, mode = mode[idx, a, drop = FALSE], eap_args = eap_args
    )
    # E(eta) = mu + b (E(eta_a) - mu_a), V(eta) = b V(eta_a) b' + rest
    b <- v[, a, drop = FALSE] %*% dat_a$v_inv
    b[a, ] <- diag(length(a))
    eta[idx, ] <- dat$mu[idx, , drop = FALSE] +
      tcrossprod(tmp$eta - dat_a$mu, b)
    rest <- v - b %*% v[a, , drop = FALSE]
    rest[a, ] <- rest[, a] <- 0
    acov[idx, ] <- tcrossprod(tmp$acov, b %x% b) +
      rep(as.numeric(rest), each = length(idx))
  }
  list(eta = eta, acov = acov)
}

# all the latent variables have observed indicators
#
# - a single composite: Gauss-Legendre quadrature
# - otherwise, a product rule. For the composites, the nodes are those of the
#   Gauss quadrature rule for the (approximate) posterior distribution of the
#   composite: this way, it does not matter that this is not a smooth function.
#   For the other latent variables, use Gauss-Hermite nodes, given the
#   composites. The number of nodes is increased until the results do not change
# - if this takes too many nodes: quasi-random points
lav_predict_comp_eap_active <- function(dat = NULL, mode = NULL,
                                        eap_args = list()) {
  d <- ncol(mode)
  ncase <- nrow(mode)
  nsing <- length(dat$sing)
  prep <- lav_predict_comp_eap_prep(dat, mode = mode)
  if (d == 1L) {
    return(lav_predict_comp_eap_rule(dat, prep = prep, rule = list(
      comp = prep$comp, idx = matrix(seq_len(ncol(prep$comp[[1L]]$x))),
      z = NULL, log_w = numeric(ncol(prep$comp[[1L]]$x))
    )))
  }

  sizes <- c(7L, 11L, 16L, 23L)
  max_nodes <- eap_args$max_nodes
  npoints <- max_nodes
  if (!eap_args$adaptive) { # chosen by the user
    sizes <- eap_args$nodes
    if (is.na(sizes)) {
      sizes <- if (d == 2L) 11L else 7L
    }
    max_nodes <- eap_args$max_grid
    npoints <- eap_args$draws
  }
  sizes <- sizes[sizes^d <= max_nodes]

  # the change, relative to the standard deviations
  change <- function(x, y) {
    diag_idx <- seq.int(1L, d * d, by = d + 1L)
    sd_x <- sqrt(x$acov[, diag_idx, drop = FALSE])
    sd_y <- sqrt(y$acov[, diag_idx, drop = FALSE])
    out <- pmax(abs(x$eta - y$eta), abs(sd_x - sd_y)) / sd_x
    out[cbind(seq_len(nrow(out)), max.col(out))]
  }

  out <- list(eta = matrix(0, ncase, d), acov = matrix(0, ncase, d * d))
  todo <- seq_len(ncase)
  for (size in sizes) {
    rule <- list(comp = lapply(prep$comp, function(x) {
      lav_predict_comp_gauss(x$x[todo, , drop = FALSE],
                             x$log_w[todo, , drop = FALSE], n = size)
    }))
    if (d > nsing) {
      gh <- lav_predict_batch_nodes(
        d = d - nsing, eap_args = list(nodes = size, max_grid = Inf)
      )
    } else {
      gh <- list(z = matrix(0, 1L, 0L), log_w = 0)
    }
    n_gh <- nrow(gh$z)
    idx <- as.matrix(expand.grid(rep(list(seq_len(size)), nsing)))
    gh_idx <- rep(seq_len(n_gh), each = nrow(idx))
    rule$idx <- idx[rep(seq_len(nrow(idx)), n_gh), , drop = FALSE]
    rule$z <- gh$z[gh_idx, , drop = FALSE]
    rule$log_w <- gh$log_w[gh_idx]
    tmp <- lav_predict_comp_eap_rule(
      lav_predict_comp_subset(dat, todo), rule = rule,
      prep = lav_predict_comp_eap_subset(prep, todo)
    )
    ok <- if (size == sizes[1L]) {
      rep(!eap_args$adaptive, length(todo))
    } else {
      change(tmp, list(eta = out$eta[todo, , drop = FALSE],
                       acov = out$acov[todo, , drop = FALSE])) < 2e-03
    }
    out$eta[todo, ] <- tmp$eta
    out$acov[todo, ] <- tmp$acov
    todo <- todo[!(ok & !is.na(ok))]
    if (length(todo) == 0L) {
      return(out)
    }
  }

  # quasi-random points: two halves, to check the accuracy
  u <- lav_predict_ghk_points(ndim = d, npoints = npoints)
  half <- lapply(1:2, function(h) {
    u_h <- u[seq.int(h, npoints, by = 2L), , drop = FALSE]
    z <- qnorm(u_h[, -seq_len(nsing), drop = FALSE])
    lav_predict_comp_eap_rule(
      lav_predict_comp_subset(dat, todo),
      prep = lav_predict_comp_eap_subset(prep, todo),
      rule = list(u = u_h[, seq_len(nsing), drop = FALSE], z = z,
                  log_w = 0.5 * rowSums(z * z))
    )
  })
  if (eap_args$adaptive) {
    bad <- sum(!(change(half[[1L]], half[[2L]]) < 0.05))
    if (bad > 0L) {
      lav_msg_warn(gettextf(
        "the EAP scores of %s case(s) may not be accurate: there are many latent
        variables, or some of the loadings are very high. Increase %s for more
        accurate scores.", bad, "eap_args$max_grid"))
    }
  }
  out$eta[todo, ] <- (half[[1L]]$eta + half[[2L]]$eta) / 2
  out$acov[todo, ] <- (half[[1L]]$acov + half[[2L]]$acov) / 2
  out
}

# the ingredients of lav_predict_comp_eap_rule(), based on the derivatives at
# the posterior mode:
# - comp: for each composite c, an approximation of its log-posterior: the
#   log-likelihood of its indicators, plus a quadratic function of c (with
#   coefficients 'lin' and 'quad') for the prior and the other items, maximized
#   over the other latent variables. x, log_w: nodes and log(weights) to
#   integrate over this function (one row per case)
# - rest: the columns of the other latent variables, with their conditional
#   modes (slopes: on the composites) and scale (chol), given the composites
lav_predict_comp_eap_prep <- function(dat = NULL, mode = NULL) {
  d <- ncol(mode)
  ncase <- nrow(mode)
  pos <- matrix(seq_len(d * d), d, d)
  cols <- vapply(dat$sing, "[[", integer(1L), "col")
  rest <- setdiff(seq_len(d), cols)
  seg <- vapply(dat$sing, function(item) {
    lav_predict_comp_seg(mode[, item$col], item)
  }, integer(ncase))
  seg <- matrix(seg, ncase)
  cur <- lav_predict_comp_obj(mode, dat, seg = seg)

  slopes <- matrix(0, ncase, length(rest) * length(cols))
  l_rest <- matrix(0, ncase, length(rest)^2)
  if (length(rest) > 0L) {
    for (i in seq_len(ncase)) {
      h <- matrix(cur$hess[i, ], d, d)
      v <- solve(h[rest, rest, drop = FALSE])
      slopes[i, ] <- -v %*% h[rest, cols, drop = FALSE]
      l_rest[i, ] <- t(chol((v + t(v)) / 2))
    }
  }

  comp <- lapply(seq_along(cols), function(k) {
    item <- dat$sing[[k]]
    # (the density is less smooth, but fast, for three indicators)
    gl <- lav_predict_gauss_legendre(if (length(item$region$w) > 3L) 24L
                                     else 48L)
    j <- item$col
    centre <- mode[, j]
    own <- lav_predict_comp_loglik(
      x = centre, item = item,
      inside = lav_predict_comp_inside(centre, item, seg[, k])
    )
    lin <- cur$grad[, j] + own$d1
    quad <- cur$hess[, pos[j, j]] + own$d2
    if (d > 1L) {
      quad <- vapply(seq_len(ncase), function(i) {
        h <- matrix(cur$hess[i, ], d, d)
        quad[i] - sum(h[j, -j] * solve(h[-j, -j, drop = FALSE], h[-j, j]))
      }, numeric(1L))
    }
    log_f <- function(x, coarse = FALSE) {
      rows <- rep(seq_len(ncase), ncol(x))
      item_x <- lav_predict_comp_item(item, rows)
      x <- as.numeric(x)
      dev <- x - centre[rows]
      out <- lav_predict_comp_loglik(x, item = item_x, coarse = coarse,
                                     deriv = FALSE)$logp
      matrix(out - lin[rows] * dev - 0.5 * quad[rows] * dev * dev, ncase)
    }

    # the range of the nodes: this function is concave, and its second
    # derivative is at most -quad
    ncut <- ncol(item$cuts)
    top <- log_f(matrix(centre), coarse = TRUE)[, 1L]
    size <- 7 / sqrt(quad)
    range <- vapply(c(-1, 1), function(side) {
      room <- if (side < 0) {
        pmin(size, centre - item$cuts[, 1L])
      } else {
        pmin(size, item$cuts[, ncut] - centre)
      }
      room <- pmax(room, 0)
      for (share in list(2^(-(0:5)), c(1, 0.85, 0.7, 0.6))) {
        drop <- top - log_f(centre + side * outer(room, share), coarse = TRUE)
        # (the first value is used if it is still inside)
        nr <- rowSums(!(drop < 20) | is.na(drop))
        room <- room * share[pmax(nr, 1L)]
      }
      centre + side * room
    }, numeric(ncase))
    range <- matrix(range, ncase)

    # the intervals between the cuts
    x <- log_w <- NULL
    for (s in seq_len(ncut - 1L)) {
      lo <- pmax(range[, 1L], if (s > 1L) item$cuts[, s] else -Inf)
      up <- pmin(range[, 2L], if (s < ncut - 1L) item$cuts[, s + 1L] else Inf)
      width <- pmax(up - lo, 0)
      lo <- pmin(lo, range[, 2L])
      x_s <- lo + outer(width, gl$x)
      x <- cbind(x, x_s)
      log_w <- cbind(log_w, log(outer(width, gl$w)))
    }
    log_w <- log_w + log_f(x)
    log_w[is.na(log_w)] <- -Inf
    log_w <- log_w - log_w[cbind(seq_len(ncase), max.col(log_w))]
    log_w <- log_w - log(rowSums(exp(log_w)))
    list(x = x, log_w = log_w, lin = lin, quad = quad)
  })

  list(cols = cols, rest = rest, mode = mode, slopes = slopes, chol = l_rest,
       comp = comp)
}

lav_predict_comp_eap_subset <- function(prep = NULL, idx = NULL) {
  for (nm in c("mode", "slopes", "chol")) {
    prep[[nm]] <- prep[[nm]][idx, , drop = FALSE]
  }
  prep$comp <- lapply(prep$comp, function(x) {
    list(x = x$x[idx, , drop = FALSE], log_w = x$log_w[idx, , drop = FALSE],
         lin = x$lin[idx], quad = x$quad[idx])
  })
  prep
}

# the Gauss quadrature rules with n nodes for ncase discrete distributions (the
# rows of x and log_w), by the Stieltjes procedure
lav_predict_comp_gauss <- function(x = NULL, log_w = NULL, n = 7L) {
  ncase <- nrow(x)
  w <- exp(log_w)
  # standardize first
  m <- rowSums(w * x)
  s <- sqrt(rowSums(w * (x - m)^2))
  s[!(s > 0)] <- 1
  x <- (x - m) / s
  a <- b <- matrix(0, ncase, n)
  p_old <- 0
  p <- matrix(1, ncase, ncol(x)) # orthonormal polynomials
  for (j in seq_len(n)) {
    a[, j] <- rowSums(w * x * p * p)
    p_new <- (x - a[, j]) * p - (if (j > 1L) b[, j - 1L] else 0) * p_old
    b[, j] <- sqrt(rowSums(w * p_new * p_new))
    p_old <- p
    p <- p_new / b[, j]
  }
  nodes <- logw <- matrix(0, ncase, n)
  for (i in seq_len(ncase)) {
    jacobi <- diag(a[i, ], n)
    k <- seq_len(n - 1L)
    jacobi[cbind(k, k + 1L)] <- jacobi[cbind(k + 1L, k)] <- b[i, k]
    tmp <- eigen(jacobi, symmetric = TRUE)
    nodes[i, ] <- m[i] + s[i] * tmp$values
    logw[i, ] <- 2 * log(abs(tmp$vectors[1L, ]))
  }
  list(x = nodes, log_w = logw)
}

# the posterior means and covariance matrices of all the cases, for a given set
# of nodes: rule contains the nodes of the other latent variables (z), log_w,
# and for the composites either
# - comp: nodes and log(weights) for each composite (one row per case), and idx:
#   the columns of comp to combine, or
# - u: numbers in (0, 1), to draw from the nodes of prep$comp
lav_predict_comp_eap_rule <- function(dat = NULL, prep = NULL, rule = NULL) {
  ncase <- nrow(prep$mode)
  d <- ncol(prep$mode)
  nrest <- length(prep$rest)
  nnodes <- length(rule$log_w)
  eta <- matrix(0, ncase, d)
  acov <- matrix(0, ncase, d * d)
  dat$sing <- NULL
  size <- max(1L, min(ncase, 1000000L %/% nnodes))
  for (rows in split(seq_len(ncase), (seq_len(ncase) - 1L) %/% size)) {
    n <- length(rows)
    prep_c <- lav_predict_comp_eap_subset(prep, rows)
    dat_c <- lav_predict_batch_subset(dat, rows)
    lw <- matrix(rule$log_w, n, nnodes, byrow = TRUE)
    x <- vector("list", d)
    dev <- vector("list", length(prep$cols))
    for (k in seq_along(prep$cols)) {
      item <- prep_c$comp[[k]]
      if (is.null(rule$u)) {
        nodes <- rule$comp[[k]]
        x_k <- nodes$x[rows, rule$idx[, k], drop = FALSE]
        lw <- lw + nodes$log_w[rows, rule$idx[, k], drop = FALSE]
      } else {
        x_k <- t(vapply(seq_len(n), function(i) {
          cdf <- cumsum(exp(item$log_w[i, ]))
          item$x[i, pmin(findInterval(rule$u[, k], cdf) + 1L, length(cdf))]
        }, numeric(nnodes)))
      }
      dev[[k]] <- x_k - prep_c$mode[, prep$cols[k]]
      lw <- lw + item$lin * dev[[k]] + 0.5 * item$quad * dev[[k]]^2
      x[[prep$cols[k]]] <- x_k
    }
    for (i in seq_len(nrest)) {
      x_i <- matrix(prep_c$mode[, prep$rest[i]], n, nnodes)
      for (k in seq_along(prep$cols)) {
        x_i <- x_i + prep_c$slopes[, (k - 1L) * nrest + i] * dev[[k]]
      }
      for (j in seq_len(i)) {
        x_i <- x_i + outer(prep_c$chol[, (j - 1L) * nrest + i], rule$z[, j])
      }
      x[[prep$rest[i]]] <- x_i
    }

    # the prior, and the other items
    dat_q <- NULL
    size_q <- max(1L, 20000L %/% n)
    for (q in split(seq_len(nnodes), (seq_len(nnodes) - 1L) %/% size_q)) {
      if (is.null(dat_q) || nrow(dat_q$y) != n * length(q)) {
        dat_q <- lav_predict_batch_subset(dat_c, rep(seq_len(n), length(q)))
      }
      x_q <- vapply(x, function(v) as.numeric(v[, q]), numeric(n * length(q)))
      lw[, q] <- lw[, q] -
        lav_predict_batch_obj(matrix(x_q, ncol = d), dat_q)$obj
    }

    lw[!is.finite(lw)] <- -Inf
    p <- exp(lw - lw[cbind(seq_len(n), max.col(lw, ties.method = "first"))])
    p <- p / rowSums(p)
    for (i in seq_len(d)) {
      eta[rows, i] <- rowSums(p * x[[i]])
      x[[i]] <- x[[i]] - eta[rows, i]
    }
    for (i in seq_len(d)) {
      for (j in seq_len(d)) {
        acov[rows, (j - 1L) * d + i] <- rowSums(p * x[[i]] * x[[j]])
      }
    }
  }
  list(eta = eta, acov = acov)
}
