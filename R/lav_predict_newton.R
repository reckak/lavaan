# factor scores for categorical data (EBM, ML, EAP) with
# optim_method = "newton": Newton-Raphson with analytic derivatives, for all the
# (unique) response patterns at once
#
# called from lav_predict_eta_ebm_ml() in lav_predict.R; the scalar versions of
# these computations (optim_method = "bfgs" or "nlminb") are in that file

# the (raw) thresholds below and above the observed categories (ncase x nvar)
lav_predict_batch_bounds <- function(y = NULL, ord_idx = NULL, th = NULL,
                                     th_idx = NULL) {
  lower <- upper <- matrix(0, nrow(y), ncol(y))
  for (v in ord_idx) {
    tau <- c(-Inf, th[th_idx == v], Inf)
    lower[, v] <- tau[y[, v]]
    upper[, v] <- tau[y[, v] + 1L]
  }
  list(lower = lower, upper = upper)
}

# objective (and optionally the first and minus the second derivatives of the
# item log-densities with respect to the linear predictor)
lav_predict_batch_obj <- function(eta = NULL, dat = NULL, deriv = FALSE) {
  if (!is.null(dat$parts)) {
    return(lav_predict_batch_obj_layer(eta, dat))
  }
  yhat <- dat$offset + tcrossprod(eta, dat$lambda)
  logp <- s1 <- w2 <- matrix(0, nrow(yhat), ncol(yhat))

  if (length(dat$ord_idx) > 0L) {
    o <- dat$ord_idx
    sd_o <- rep(dat$theta_sd[o], each = nrow(yhat))
    tmp <- lav_predict_batch_interval(
      zl = (dat$lower[, o, drop = FALSE] - yhat[, o, drop = FALSE]) / sd_o,
      zu = (dat$upper[, o, drop = FALSE] - yhat[, o, drop = FALSE]) / sd_o,
      deriv = deriv
    )
    logp[, o] <- tmp$logp
    if (deriv) {
      s1[, o] <- -tmp$d1 / sd_o
      w2[, o] <- tmp$w / (sd_o * sd_o)
    }
  }
  if (length(dat$num_idx) > 0L) {
    o <- dat$num_idx
    sd_o <- rep(dat$theta_sd[o], each = nrow(yhat))
    res <- dat$y[, o, drop = FALSE] - yhat[, o, drop = FALSE]
    logp[, o] <- dnorm(res, sd = sd_o, log = TRUE)
    if (deriv) {
      s1[, o] <- res / (sd_o * sd_o)
      w2[, o] <- 1 / (sd_o * sd_o)
    }
  }
  if (length(dat$na_idx) > 0L) {
    logp[dat$na_idx] <- 0
    s1[dat$na_idx] <- 0
    w2[dat$na_idx] <- 0
  }

  # blocks of items with residual covariances: the joint density of the block
  # replaces the univariate densities of its items
  extra <- vector("list", length(dat$units))
  for (b in seq_along(dat$units)) {
    unit <- dat$units[[b]]
    v <- unit$block$idx
    extra[[b]] <- lav_predict_batch_block(
      block = unit$block,
      y = dat$y[unit$rows, v, drop = FALSE],
      yhat = yhat[unit$rows, v, drop = FALSE],
      lower = dat$lower[unit$rows, v, drop = FALSE],
      upper = dat$upper[unit$rows, v, drop = FALSE],
      npoints = dat$npoints, deriv = deriv
    )
    logp[unit$rows, v] <- 0
    logp[unit$rows, v[1L]] <- extra[[b]]$logp
    s1[unit$rows, v] <- extra[[b]]$s1
    w2[unit$rows, v] <- 0
  }

  dev <- eta - dat$mu
  dev_v <- dev %*% dat$v_inv
  out <- list(obj = 0.5 * rowSums(dev_v * dev) - rowSums(logp))
  if (deriv) {
    out$grad <- dev_v - s1 %*% dat$lambda
    out$hess <- w2 %*% dat$lambda2 +
      rep(as.numeric(dat$v_inv), each = nrow(eta))
    for (b in seq_along(dat$units)) {
      unit <- dat$units[[b]]
      lambda_b <- dat$lambda[unit$block$idx, , drop = FALSE]
      # row (i, j) of w: lambda_i' lambda_j
      out$hess[unit$rows, ] <- out$hess[unit$rows, , drop = FALSE] +
        extra[[b]]$w %*% (lambda_b %x% lambda_b)
    }
  }
  out
}

# rows of 'x' subsetted for all case-specific elements
lav_predict_batch_subset <- function(dat = NULL, idx = NULL) {
  for (nm in c("y", "offset", "lower", "upper", "mu", "observed")) {
    dat[[nm]] <- dat[[nm]][idx, , drop = FALSE]
  }
  dat$na_idx <- which(is.na(dat$y))
  dat$units <- lav_predict_batch_units(dat)
  for (k in seq_along(dat$parts)) { # see lav_predict_batch_layer()
    part <- dat$parts[[k]]
    part$dat <- lav_predict_batch_subset(part$dat, idx)
    part$mode <- part$mode[idx, , drop = FALSE]
    part$chol <- part$chol[idx, , drop = FALSE]
    dat$parts[[k]] <- part
  }
  dat
}

# ML scores of the latent variables of a single layer (see
# lav_predict_ml_empty()): the likelihood of the observed data given these
# latent variables, where the residuals of the lower-order factors are
# integrated out. The items fall apart in independent parts (usually: the
# indicators of the same lower-order factor), and for every part, the residuals
# of the latent variables are written as a linear function of a few standard
# normal variables:
# 'parts' is a list with elements 'items', and 'loadings' [nitem x r]
#
# For every case and every part, the integration nodes are centred at the mode
# of the conditional distribution (given the current scores) of these
# variables, and scaled by its covariance matrix (if there are several). If the nodes are fixed, the
# result is a smooth function with exact first and second derivatives: use
# lav_predict_batch_newton(), move the nodes, and repeat
lav_predict_batch_layer <- function(dat = NULL, parts = NULL, acov = FALSE,
                                    tol = 1e-06, max_iter = 20L) {
  ncase <- nrow(dat$y)
  # start: as if the residuals are independent
  dat0 <- dat
  dat0$blocks <- NULL
  start <- matrix(0, ncase, ncol(dat$lambda))
  eta <- lav_predict_batch_newton(dat0, start = start, tol = 1e-03)$eta

  parts <- lapply(parts, function(part) {
    items <- part$items
    dat_p <- dat
    for (nm in c("y", "offset", "lower", "upper")) {
      dat_p[[nm]] <- dat[[nm]][, items, drop = FALSE]
    }
    dat_p$lambda <- dat$lambda[items, , drop = FALSE]
    dat_p$lambda2 <- dat$lambda2[items, , drop = FALSE]
    dat_p$v_inv <- matrix(0, ncol(dat$lambda), ncol(dat$lambda))
    dat_p$theta_sd <- part$theta_sd
    dat_p$ord_idx <- which(items %in% dat$ord_idx)
    dat_p$num_idx <- which(items %in% dat$num_idx)
    dat_p$blocks <- lapply(part$blocks, function(block) {
      block$idx <- match(block$idx, items)
      block
    })
    dat_p$cache <- new.env(parent = emptyenv())
    r <- ncol(part$loadings)
    part$dat <- lav_predict_batch_subset(dat_p, seq_len(ncase))
    part$mode <- matrix(0, ncase, r)
    if (r == 1L) {
      # equally spaced nodes. The conditional distribution has lighter tails
      # than the standard normal distribution (around its mode), and its
      # sharpest details depend on the item with the largest loading,
      # relative to its residual standard deviation
      sharp <- max((part$loadings[, 1L] / part$theta_sd)^2)
      step <- max(0.7 / sqrt(1 + sharp), 0.02)
      z <- seq_len(ceiling(6 / step)) * step
      z <- matrix(c(-rev(z), 0, z))
      part$nodes <- list(z = z, log_w = numeric(nrow(z)))
    } else if (r > 1L) {
      sharp <- max(rowSums(part$loadings^2) / part$theta_sd^2)
      eap_args <- lav_predict_eap_args()
      if (r < 4L && sharp > 4) {
        eap_args$nodes <- if (r == 2L) 21L else 11L
      }
      part$nodes <- lav_predict_batch_nodes(d = r, eap_args = eap_args)
    }
    part
  })

  converged <- logical(ncase)
  for (iter in seq_len(max_iter)) {
    todo <- which(!converged)
    # (re)place the nodes
    for (k in seq_along(parts)) {
      part <- parts[[k]]
      r <- ncol(part$loadings)
      if (r == 0L) next
      dat_z <- part$dat
      dat_z$offset <- dat_z$offset + tcrossprod(eta, dat_z$lambda)
      dat_z$lambda <- part$loadings
      dat_z$lambda2 <- part$loadings[, rep(seq_len(r), r), drop = FALSE] *
        part$loadings[, rep(seq_len(r), each = r), drop = FALSE]
      dat_z$v_inv <- diag(r)
      dat_z$mu <- matrix(0, ncase, r)
      dat_z$scale <- NULL
      tmp <- lav_predict_batch_newton(dat_z, start = part$mode, acov = TRUE,
                                      tol = 1e-03)
      l <- lav_predict_batch_chol(tmp$acov, r)
      bad <- which(!is.finite(rowSums(tmp$eta) + rowSums(l)))
      tmp$eta[bad, ] <- 0
      l[bad, ] <- rep(as.numeric(diag(r)), each = length(bad))
      if (r == 1L) {
        l[] <- 1 # the spacing of these nodes is fixed
      }
      part$mode[todo, ] <- tmp$eta[todo, ]
      if (is.null(part$chol)) {
        part$chol <- l
      } else {
        part$chol[todo, ] <- l[todo, ]
      }
      parts[[k]] <- part
    }
    dat$parts <- parts
    dat$blocks <- NULL
    dat_t <- lav_predict_batch_subset(dat, todo)
    out <- lav_predict_batch_newton(dat_t, start = eta[todo, , drop = FALSE],
                                    tol = tol)
    change <- abs(out$eta - eta[todo, , drop = FALSE]) /
      rep(dat$scale, each = length(todo))
    eta[todo, ] <- out$eta
    converged[todo] <- out$converged & rowSums(!(change < 10 * tol)) == 0L
    if (all(converged)) break
  }

  out <- list(eta = eta, done = converged & as.logical(dat$observed))
  if (acov) {
    out$acov <- lav_predict_batch_newton(
      dat, start = eta, acov = TRUE, tol = Inf
    )$acov
  }
  out
}

# the objective function (and its derivatives) for lav_predict_batch_layer()
lav_predict_batch_obj_layer <- function(eta = NULL, dat = NULL) {
  ncase <- nrow(eta)
  d <- ncol(eta)
  dev <- eta - dat$mu
  dev_v <- dev %*% dat$v_inv
  out <- list(
    obj = 0.5 * rowSums(dev_v * dev), grad = dev_v,
    hess = matrix(as.numeric(dat$v_inv), ncase, d * d, byrow = TRUE)
  )
  row_i <- rep(seq_len(d), d)
  col_j <- rep(seq_len(d), each = d)
  for (part in dat$parts) {
    r <- ncol(part$loadings)
    if (r == 0L) {
      tmp <- lav_predict_batch_obj(eta, part$dat, deriv = TRUE)
      for (nm in c("obj", "grad", "hess")) {
        out[[nm]] <- out[[nm]] + tmp[[nm]]
      }
      next
    }
    pos <- matrix(seq_len(r * r), r, r)
    nnodes <- nrow(part$nodes$z)
    dat_k <- part$dat
    # -log(sum(exp(lw))), with a running maximum
    top <- rep(-Inf, ncase)
    sum_w <- numeric(ncase)
    sum_g <- matrix(0, ncase, d)
    sum_h <- matrix(0, ncase, d * d)
    for (k in seq_len(nnodes)) {
      z <- part$mode
      for (i in seq_len(r)) {
        for (j in seq_len(i)) {
          z[, i] <- z[, i] + part$chol[, pos[i, j]] * part$nodes$z[k, j]
        }
      }
      dat_k$offset <- part$dat$offset + tcrossprod(z, part$loadings)
      tmp <- lav_predict_batch_obj(eta, dat_k, deriv = TRUE)
      lw <- part$nodes$log_w[k] - 0.5 * rowSums(z * z) - tmp$obj
      lw[!is.finite(lw)] <- -Inf
      tmp$grad[!is.finite(tmp$grad)] <- 0
      tmp$hess[!is.finite(tmp$hess)] <- 0
      new_top <- pmax(top, lw)
      old <- ifelse(top == -Inf, 0, exp(top - new_top))
      w <- ifelse(lw == -Inf, 0, exp(lw - new_top))
      sum_w <- sum_w * old + w
      sum_g <- sum_g * old + w * tmp$grad
      sum_h <- sum_h * old + w * (tmp$hess -
        tmp$grad[, row_i, drop = FALSE] * tmp$grad[, col_j, drop = FALSE])
      top <- new_top
    }
    grad <- sum_g / sum_w
    out$obj <- out$obj - top - log(sum_w)
    out$grad <- out$grad + grad
    out$hess <- out$hess + sum_h / sum_w +
      grad[, row_i, drop = FALSE] * grad[, col_j, drop = FALSE]
  }
  out
}

# the cases for which (the observed part of) each block of items with residual
# covariances is needed: one unit per block, and per pattern of missing values
# within the block. If fewer than two items are observed, the univariate
# density is exact, and no unit is needed. The blocks are kept in the
# environment dat$cache, to avoid setting them up more than once.
lav_predict_batch_units <- function(dat = NULL) {
  units <- list()
  for (b in seq_along(dat$blocks)) {
    block <- dat$blocks[[b]]
    obs <- !is.na(dat$y[, block$idx, drop = FALSE])
    key <- do.call(paste0, lapply(seq_len(ncol(obs)), function(j) +obs[, j]))
    for (k in unique(key[rowSums(obs) > 1L])) {
      rows <- which(key == k)
      nm <- paste(b, k)
      if (is.null(dat$cache[[nm]])) {
        o <- obs[rows[1L], ]
        dat$cache[[nm]] <- if (all(o)) {
          block
        } else {
          lav_predict_theta_block_prep(
            theta = block$theta[o, o, drop = FALSE],
            idx = block$idx[o], ord = block$ord[o]
          )
        }
      }
      units <- c(units, list(list(rows = rows, block = dat$cache[[nm]])))
    }
  }
  units
}

# log of the joint density of the items of a block (see
# lav_predict_theta_block_logp()) for all cases at once, with its first
# derivatives (s1: ncase x nitem) and minus its second derivatives
# (w: ncase x nitem^2) with respect to the linear predictor
lav_predict_batch_block <- function(block = NULL, y = NULL, yhat = NULL,
                                    lower = NULL, upper = NULL,
                                    npoints = NULL, deriv = FALSE) {
  c_idx <- block$c_idx
  o_idx <- block$o_idx
  nitem <- length(block$idx)
  n <- nrow(y)
  logp <- numeric(n)
  s1 <- matrix(0, n, nitem)
  w <- matrix(0, n, nitem * nitem)
  pos <- matrix(seq_len(nitem * nitem), nitem, nitem)

  # numeric items: multivariate normal density
  jac <- matrix(0, length(o_idx), nitem) # d m_o / d yhat
  jac[, o_idx] <- diag(length(o_idx))
  m_o <- yhat[, o_idx, drop = FALSE]
  if (length(c_idx) > 0L) {
    theta_cc_inv <- chol2inv(block$chol_cc)
    res_c <- y[, c_idx, drop = FALSE] - yhat[, c_idx, drop = FALSE]
    tmp <- res_c %*% theta_cc_inv
    logp <- -0.5 * rowSums(tmp * res_c) - sum(log(diag(block$chol_cc))) -
      0.5 * length(c_idx) * log(2 * pi)
    s1[, c_idx] <- tmp
    w[, pos[c_idx, c_idx]] <- rep(as.numeric(theta_cc_inv), each = n)
    if (length(o_idx) > 0L) {
      m_o <- m_o + tcrossprod(res_c, block$b_oc)
      jac[, c_idx] <- -block$b_oc
    }
  }

  # ordered items: probability of a rectangle
  if (length(o_idx) > 0L) {
    lo <- lower[, o_idx, drop = FALSE] - m_o
    up <- upper[, o_idx, drop = FALSE] - m_o
    rect <- if (length(o_idx) == 1L) {
      lav_predict_batch_rect1(lo, up, sd = block$sd_oo, deriv = deriv)
    } else if (length(o_idx) == 2L) {
      lav_predict_batch_rect2(lo, up, sd = block$sd_oo, rho = block$rho,
                              deriv = deriv)
    } else {
      u <- block$ghk_u
      if (!is.null(npoints)) {
        u <- u[seq_len(min(npoints, nrow(u))), , drop = FALSE]
      }
      lav_predict_batch_ghk(lo, up, l_chol = block$l_oo, u = u, deriv = deriv)
    }
    logp <- logp + rect$logp
    if (deriv) {
      s1 <- s1 + rect$s1 %*% jac
      w <- w + rect$w %*% (jac %x% jac)
    }
  }

  list(logp = logp, s1 = s1, w = w)
}

# log(pnorm(zu) - pnorm(zl)), elementwise, for zl < zu. If deriv = TRUE, also
# d1 = (dnorm(zu) - dnorm(zl)) / prob, and w = d1^2 + (zu dnorm(zu) -
# zl dnorm(zl)) / prob: minus the first, and minus the second derivative of the
# log-probability with respect to a common shift of -zl and -zu. Very small
# probabilities are handled on the log scale, so that the result is never
# constant, no matter how far in the tails (see also
# lav_predict_log_prob_interval())
lav_predict_batch_interval <- function(zl = NULL, zu = NULL, deriv = FALSE) {
  # use the lower tail (more accurate if both bounds are large)
  flip <- which(zl > 0)
  a <- zl
  b <- zu
  a[flip] <- -zu[flip]
  b[flip] <- -zl[flip]
  prob <- pnorm(b) - pnorm(a)
  logp <- log(prob)
  small <- which(!(prob >= 1e-200) & !is.na(prob))
  if (length(small) > 0L) {
    log_b <- pnorm(b[small], log.p = TRUE)
    log_a <- pnorm(a[small], log.p = TRUE)
    tmp <- log_b + log(-expm1(log_a - log_b))
    tmp[!is.finite(tmp)] <- log(.Machine$double.xmin) # zl == zu
    logp[small] <- tmp
  }
  out <- list(logp = logp)
  if (deriv) {
    du <- dnorm(zu) / prob
    dl <- dnorm(zl) / prob
    if (length(small) > 0L) {
      du[small] <- exp(dnorm(zu[small], log = TRUE) - logp[small])
      dl[small] <- exp(dnorm(zl[small], log = TRUE) - logp[small])
    }
    hu <- zu * du
    hl <- zl * dl
    hu[is.infinite(zu)] <- 0
    hl[is.infinite(zl)] <- 0
    out$d1 <- du - dl
    out$w <- out$d1 * out$d1 + (hu - hl)
    out$w[small] <- pmax(out$w[small], 0) # rounding errors
  }
  out
}

# log P(lo < z < up), z ~ N(0, sd^2), and its derivatives with respect to the
# mean (s1), and minus the second derivatives (w), if deriv = TRUE
lav_predict_batch_rect1 <- function(lo = NULL, up = NULL, sd = 1,
                                    deriv = FALSE) {
  tmp <- lav_predict_batch_interval(lo / sd, up / sd, deriv = deriv)
  out <- list(logp = as.numeric(tmp$logp))
  if (deriv) {
    out$s1 <- -tmp$d1 / sd
    out$w <- tmp$w / (sd * sd)
  }
  out
}

# same, for two correlated variables
lav_predict_batch_rect2 <- function(lo = NULL, up = NULL, sd = c(1, 1),
                                    rho = 0, deriv = FALSE) {
  n <- nrow(lo)
  zl <- lo / rep(sd, each = n)
  zu <- up / rep(sd, each = n)
  # reflect the variables with two large bounds: more accurate probabilities
  flip <- zl > 0
  sgn <- 1 - 2 * flip
  a <- ifelse(flip, -zu, zl)
  b <- ifelse(flip, -zl, zu)
  r <- rho * sgn[, 1L] * sgn[, 2L]
  s <- sqrt(1 - rho * rho)
  prob <- pbinorm(
    upper_x = b[, 1L], upper_y = b[, 2L],
    lower_x = a[, 1L], lower_y = a[, 2L], rho = r
  )
  # small probabilities: the difference of the four cdf values is not accurate;
  # pbinorm() may also return NaN if rho < -0.925 and a bound is infinite
  small <- which(is.na(prob) | prob < sqrt(.Machine$double.eps))
  prob[small] <- 1
  logp <- log(prob)
  if (length(small) > 0L) {
    logp[small] <- lav_predict_batch_rect2_tail(
      a = a[small, , drop = FALSE], b = b[small, , drop = FALSE],
      r = r[small], s = s
    )
  }

  if (!deriv) {
    return(list(logp = logp))
  }

  # everything relative to prob, and on the log scale
  # d/dz of phi(z) * A(z), with A(z) the conditional probability
  part <- function(z, a2, b2) {
    fin <- is.finite(z)
    z0 <- ifelse(fin, z, 0)
    phi <- ifelse(fin, dnorm(z0, log = TRUE), -Inf) - logp
    cb <- (b2 - r * z0) / s # conditional on the other variable
    ca <- (a2 - r * z0) / s
    g <- exp(phi + lav_predict_batch_interval(ca, cb)$logp)
    list(
      g = g,
      h = -z0 * g - (r / s) *
        (exp(phi + dnorm(cb, log = TRUE)) - exp(phi + dnorm(ca, log = TRUE)))
    )
  }
  phi2 <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    out <- numeric(n)
    out[ok] <- exp(dnorm(x[ok], log = TRUE) - logp[ok] +
                     dnorm((y[ok] - r[ok] * x[ok]) / s, log = TRUE)) / s
    out
  }
  u1 <- part(b[, 1L], a[, 2L], b[, 2L])
  l1 <- part(a[, 1L], a[, 2L], b[, 2L])
  u2 <- part(b[, 2L], a[, 1L], b[, 1L])
  l2 <- part(a[, 2L], a[, 1L], b[, 1L])
  # derivatives of prob with respect to the (reflected) means
  c1 <- sgn[, 1L] / sd[1L]
  c2 <- sgn[, 2L] / sd[2L]
  g1 <- -c1 * (u1$g - l1$g)
  g2 <- -c2 * (u2$g - l2$g)
  h11 <- c1 * c1 * (u1$h - l1$h)
  h22 <- c2 * c2 * (u2$h - l2$h)
  h12 <- c1 * c2 * (phi2(b[, 1L], b[, 2L]) - phi2(b[, 1L], a[, 2L]) -
    phi2(a[, 1L], b[, 2L]) + phi2(a[, 1L], a[, 2L]))
  w12 <- g1 * g2 - h12
  list(
    logp = logp,
    s1 = cbind(g1, g2, deparse.level = 0),
    w = cbind(g1 * g1 - h11, w12, w12, g2 * g2 - h22, deparse.level = 0)
  )
}

# the log-probability of a rectangle (a, b), for two standard normal variables
# with correlation r (s = sqrt(1 - r^2)), if this probability is small: the log
# of the integral of phi(x) P(a2 < z2 < b2 | x) over x in (a1, b1). The log of
# the integrand is concave: find the mode, and the points (on both sides) where
# the integrand is negligible, by bisection, and use Gauss-Legendre quadrature
# on both sides of the mode
lav_predict_batch_rect2_tail <- function(a = NULL, b = NULL, r = 0, s = 1) {
  n <- nrow(a)
  cond <- function(x, deriv = FALSE) {
    lav_predict_batch_interval(
      (a[, 2L] - r * x) / s, (b[, 2L] - r * x) / s, deriv = deriv
    )
  }
  log_f <- function(x) dnorm(x, log = TRUE) + cond(x)$logp

  bounds <- abs(cbind(a, b))
  bounds[is.infinite(bounds)] <- 0
  large <- 10 + bounds[cbind(seq_len(n), max.col(bounds, "first"))]
  x_lo <- lo <- pmax(a[, 1L], -large)
  x_up <- up <- pmin(b[, 1L], large)
  for (iter in seq_len(50L)) {
    x <- (lo + up) / 2
    increasing <- -x - (r / s) * cond(x, deriv = TRUE)$d1 > 0
    lo <- ifelse(increasing, x, lo)
    up <- ifelse(increasing, up, x)
  }
  mode <- (lo + up) / 2
  f_mode <- log_f(mode)

  gl <- lav_predict_gauss_legendre(40L)
  total <- 0
  for (side in c(-1, 1)) {
    # the second derivative of log_f is at most -1: 9 is always sufficient
    width <- pmin(if (side < 0) mode - x_lo else x_up - mode, 9)
    lo <- numeric(n)
    up <- width
    for (iter in seq_len(30L)) {
      x <- (lo + up) / 2
      inside <- log_f(mode + side * x) > f_mode - 37
      lo <- ifelse(inside, x, lo)
      up <- ifelse(inside, up, x)
    }
    for (k in seq_along(gl$x)) {
      total <- total +
        gl$w[k] * up * exp(log_f(mode + side * up * gl$x[k]) - f_mode)
    }
  }
  f_mode + log(total)
}

# nodes and weights for Gauss-Legendre quadrature on (0, 1)
lav_predict_gauss_legendre <- function(n = 40L) {
  i <- seq_len(n - 1L)
  jacobi <- matrix(0, n, n)
  jacobi[cbind(i, i + 1L)] <- jacobi[cbind(i + 1L, i)] <- i / sqrt(4 * i^2 - 1)
  tmp <- eigen(jacobi, symmetric = TRUE)
  list(x = (tmp$values + 1) / 2, w = tmp$vectors[1L, ]^2)
}

# same, for three or more variables: the GHK simulator with fixed points
# (see lav_predict_ghk_prob()). The simulated probability is the mean of the
# weights of the points; everything is computed relative to the largest weight,
# and on the log scale, so that very small probabilities are not a problem.
# The first derivatives (s1) are the exact derivatives of the simulated
# probability (for fixed points). The second derivatives are approximate: with
# z = L e, minus the second derivatives are L^{-T} (I - Cov(e)) L^{-1}, where
# the moments of e are those of the truncated distribution, estimated from the
# same (weighted) draws
lav_predict_batch_ghk <- function(lo = NULL, up = NULL, l_chol = NULL,
                                  u = NULL, deriv = FALSE) {
  n <- nrow(lo)
  d <- ncol(lo)
  # in chunks: small ncase x npoints matrices are faster (and need less memory)
  if (n > 50L) {
    out <- lapply(
      split(seq_len(n), (seq_len(n) - 1L) %/% 50L),
      function(i) {
        lav_predict_batch_ghk(lo[i, , drop = FALSE], up[i, , drop = FALSE],
                              l_chol = l_chol, u = u, deriv = deriv)
      }
    )
    return(list(
      logp = unlist(lapply(out, "[[", "logp"), use.names = FALSE),
      s1 = do.call(rbind, lapply(out, "[[", "s1")),
      w = do.call(rbind, lapply(out, "[[", "w"))
    ))
  }

  e <- vector("list", d)     # draws; for the last variable: conditional mean
  e2_last <- NULL            # last variable: conditional second moment
  log_w <- 0                 # log of the weights (ncase x npoints)
  de <- vector("list", d)    # de[[k]][[l]]: d e_k / d mean_l
  dlog_w <- vector("list", d) # dlog_w[[l]]: d log_w / d mean_l
  for (k in seq_len(d)) {
    # (for the first variable, the bounds are the same for all points)
    shift <- 0
    for (j in seq_len(k - 1L)) {
      shift <- shift + e[[j]] * l_chol[k, j]
    }
    za <- (lo[, k] - shift) / l_chol[k, k]
    zb <- (up[, k] - shift) / l_chol[k, k]
    if (k < d) {
      u_k <- matrix(u[, k], n, nrow(u), byrow = TRUE)
      tmp <- lav_predict_batch_draw(za, zb, u_k, deriv = deriv)
      e[[k]] <- tmp$e
    } else {
      tmp <- lav_predict_batch_interval(za, zb, deriv = deriv)
    }
    log_w <- log_w + tmp$logp
    if (deriv) {
      if (k < d) {
        de[[k]] <- vector("list", k)
      } else {
        e[[k]] <- -tmp$d1
        e2_last <- 1 + tmp$d1 * tmp$d1 - tmp$w
      }
      for (l in seq_len(k)) {
        # derivative of the bounds
        dz <- if (l == k) 1 else 0
        for (j in seq_len(k - l) + l - 1L) {
          dz <- dz + l_chol[k, j] * de[[j]][[l]]
        }
        dz <- -dz / l_chol[k, k]
        if (k < d) {
          de[[k]][[l]] <- tmp$slope * dz
        }
        dlog_w[[l]] <- (if (l == k) 0 else dlog_w[[l]]) + tmp$d1 * dz
      }
    }
  }
  log_max <- log_w[cbind(seq_len(n), max.col(log_w, "first"))]
  w <- exp(log_w - log_max)
  w_sum <- rowSums(w)
  out <- list(logp = log_max + log(w_sum / nrow(u)), s1 = matrix(0, n, d),
              w = matrix(0, n, d * d))
  if (!deriv) {
    return(out)
  }
  w <- w / w_sum
  for (l in seq_len(d)) {
    out$s1[, l] <- rowSums(w * dlog_w[[l]])
  }

  m1 <- vapply(e, function(x) rowSums(w * x), numeric(n))
  m1 <- matrix(m1, n, d)
  cov_e <- array(0, c(n, d, d))
  for (i in seq_len(d)) {
    for (j in seq_len(i)) {
      e_ij <- if (j < d) e[[i]] * e[[j]] else e2_last
      cov_e[, i, j] <- cov_e[, j, i] <-
        rowSums(w * e_ij) - m1[, i] * m1[, j]
    }
  }
  l_inv <- forwardsolve(l_chol, diag(d))
  eye <- rep(as.numeric(diag(d)), each = n)
  out$w <- (eye - matrix(cov_e, n, d * d)) %*% (l_inv %x% l_inv)
  out
}

# draws (e) from the standard normal distribution, truncated to (za, zb): the
# quantiles 'u' (ncase x npoints) of this distribution. Also returns logp and d1
# (see lav_predict_batch_interval()), and the derivatives of the draws with
# respect to a shift of both bounds (slope), if deriv = TRUE
# za and zb: one value for each case, or for each point
lav_predict_batch_draw <- function(za = NULL, zb = NULL, u = NULL,
                                   deriv = FALSE) {
  # use the lower tail
  flip <- which(za > 0)
  a <- za
  b <- zb
  a[flip] <- -zb[flip]
  b[flip] <- -za[flip]
  sign_e <- za
  sign_e[] <- 1
  sign_e[flip] <- -1
  v <- (sign_e < 0) + sign_e * u # u, or 1 - u
  pa <- pnorm(a)
  prob <- pnorm(b) - pa
  e <- qnorm(pa + prob * v)
  out <- list(logp = log(prob))
  if (deriv) {
    fa <- dnorm(za)
    fb <- dnorm(zb)
    out$d1 <- (fb - fa) / prob
    out$slope <- (fa + (fb - fa) * u) / dnorm(e)
  }

  # small probabilities: on the log scale
  small <- which(!(prob >= sqrt(.Machine$double.eps)))
  if (length(small) > 0L) {
    tmp <- lav_predict_batch_interval(za[small], zb[small], deriv = deriv)
    out$logp[small] <- tmp$logp
    if (deriv) {
      out$d1[small] <- tmp$d1
    }
    if (length(prob) < length(u)) {
      small <- which(rep_len(seq_along(prob) %in% small, length(u)))
      za <- rep_len(za, length(u))
      zb <- rep_len(zb, length(u))
      a <- rep_len(a, length(u))
      b <- rep_len(b, length(u))
    }
    v <- v[small]
    log_a <- pnorm(a[small], log.p = TRUE)
    log_b <- pnorm(b[small], log.p = TRUE)
    e_s <- qnorm(log_b + log(v + (1 - v) * exp(log_a - log_b)), log.p = TRUE)
    e[small] <- e_s
    if (deriv) {
      u_s <- u[small]
      out$slope[small] <- (1 - u_s) * exp((e_s^2 - za[small]^2) / 2) +
        u_s * exp((e_s^2 - zb[small]^2) / 2)
    }
  }
  out$e <- sign_e * e
  out
}

# ML scores without a finite solution. Let d be a direction in the space of the
# latent variables, and lambda_i the loadings of (observed) item i. The
# likelihood never decreases in this direction if
#
#   lambda_i' d  = 0  for a numeric item, or a category in the middle
#   lambda_i' d >= 0  for the highest category
#   lambda_i' d <= 0  for the lowest category
#
# If this is the case, and if lambda_i' d is not zero for at least one item, the
# likelihood has no (finite) maximum (as for separation in logistic regression).
# In the limit, the probability of the items with lambda_i' d != 0 is one (also
# given items with correlated residuals), so that these items are treated as
# missing, and the remaining items are checked again.
#
# First, use the directions that only involve a single latent variable: these
# are found for all cases at once (for example, all the scores are Inf if all
# the items are in the highest category, and all the loadings are positive).
# If there are cross-loadings, a direction may also involve several latent
# variables: see lav_predict_batch_direction().
#
# Returns dat, with
#   infinite:     ncase x nfac matrix, with -1, 0 or 1
#   undetermined: ncase x nfac matrix: the score may go to both minus and plus
#                 infinity, or no items are left for this latent variable
lav_predict_batch_extreme <- function(dat = NULL) {
  y <- dat$y
  lambda <- dat$lambda
  nonzero <- lambda != 0
  # 1: highest category, -1: lowest category, 0: otherwise
  extreme <- matrix(0, nrow(y), ncol(y))
  for (v in dat$ord_idx) {
    extreme[, v] <- (dat$upper[, v] == Inf) - (dat$lower[, v] == -Inf)
  }
  obs <- !is.na(y)
  extreme[!obs] <- 0
  infinite <- matrix(0, nrow(y), ncol(lambda))
  both <- infinite != 0
  nitem_all <- obs %*% nonzero

  # directions with a single latent variable
  nup <- (extreme == 1) %*% (lambda > 0) + (extreme == -1) %*% (lambda < 0)
  ndown <- (extreme == -1) %*% (lambda > 0) + (extreme == 1) %*% (lambda < 0)
  found <- nitem_all > 0 & (nup == nitem_all | ndown == nitem_all)
  infinite[found] <- ifelse(nup[found] == nitem_all[found], 1, -1)
  drop <- tcrossprod(found, nonzero) > 0
  obs[drop] <- FALSE
  extreme[drop] <- 0

  # directions with several latent variables
  while (any(rowSums(nonzero) > 1L)) {
    nitem <- obs %*% nonzero
    todo <- lav_predict_batch_undecided(obs, extreme, lambda)
    if (length(todo) == 0L) break
    # cases with the same pattern share the computations
    id <- lav_predict_row_id(cbind(
      extreme[todo, , drop = FALSE], obs[todo, , drop = FALSE],
      infinite[todo, , drop = FALSE], both[todo, , drop = FALSE]
    ))
    changed <- FALSE
    for (rows in split(todo, match(id, unique(id)))) {
      i <- rows[1L]
      items <- which(obs[i, ])
      tmp <- lav_predict_batch_direction(
        lambda = lambda[items, , drop = FALSE], extreme = extreme[i, items],
        test = which(infinite[i, ] == 0 & !both[i, ] & nitem[i, ] > 0)
      )
      if (!any(tmp$drop)) next
      changed <- TRUE
      for (j in which(tmp$sign != 0)) {
        infinite[rows, j] <- tmp$sign[j]
      }
      both[rows, tmp$both] <- TRUE
      obs[rows, items[tmp$drop]] <- FALSE
      extreme[rows, items[tmp$drop]] <- 0
    }
    if (!changed) break
  }

  dat$y[!obs] <- NA
  dat$na_idx <- which(is.na(dat$y))
  dat$infinite <- infinite
  dat$undetermined <- both |
    (nitem_all > 0 & obs %*% nonzero == 0 & infinite == 0)
  dat
}

# the cases for which lav_predict_batch_extreme() needs a closer look. For all
# other cases, d = 0 is the only possible direction: d_j must be zero if there
# is an item in the middle, or two items that need a different sign, where j is
# the only latent variable (with d_j not yet known to be zero) for these items
lav_predict_batch_undecided <- function(obs = NULL, extreme = NULL,
                                        lambda = NULL) {
  nonzero <- lambda != 0
  open <- obs %*% nonzero > 0 # d_j may be different from zero
  repeat {
    single <- obs & tcrossprod(open, nonzero) == 1
    middle <- (single & extreme == 0) %*% nonzero > 0
    up <- (single & extreme == 1) %*% (lambda > 0) +
      (single & extreme == -1) %*% (lambda < 0) > 0
    down <- (single & extreme == -1) %*% (lambda > 0) +
      (single & extreme == 1) %*% (lambda < 0) > 0
    zero <- open & (middle | (up & down))
    if (!any(zero)) break
    open[zero] <- FALSE
  }
  which(rowSums(open) > 0L & rowSums(extreme != 0) > 0L)
}

# for a single case: find the directions d as defined above; for the latent
# variables in 'test': can d_j be positive, or negative (sign), or both?
# drop: the items with lambda_i' d != 0 for (at least) one of the directions
lav_predict_batch_direction <- function(lambda = NULL, extreme = NULL,
                                        test = integer(0L)) {
  out <- list(sign = numeric(ncol(lambda)), both = integer(0L),
              drop = logical(nrow(lambda)))
  a <- lambda * ifelse(extreme < 0, -1, 1) # now a_i' d = 0, or a_i' d >= 0
  a <- a / pmax(sqrt(rowSums(a * a)), .Machine$double.xmin)
  equal <- extreme == 0

  # d = basis z, where a_i' d = 0 for all equality constraints
  basis <- diag(ncol(lambda))
  repeat {
    g <- a %*% basis
    size <- sqrt(rowSums(g * g))
    used <- size > 1e-08
    g[used, ] <- g[used, , drop = FALSE] / size[used]
    g[!used, ] <- 0
    if (!any(used)) {
      return(out)
    }
    # a_i' d >= 0 and -a_i' d >= 0: also an equality constraint
    equal <- equal | (used & rowSums(tcrossprod(g) < -1 + 1e-12) > 0L)
    new <- which(equal & used)
    if (length(new) == 0L) break
    qr_g <- qr(t(g[new, , drop = FALSE]))
    if (qr_g$rank == ncol(basis)) {
      return(out)
    }
    basis <- basis %*%
      qr.Q(qr_g, complete = TRUE)[, -seq_len(qr_g$rank), drop = FALSE]
  }

  # find z, with g z >= 0 and target' z > 0 (or return NULL): the projection of
  # target on the cone g z >= 0, which is only zero if there is no such z
  g_used <- g[used, , drop = FALSE]
  find_z <- function(target) {
    size <- sqrt(sum(target * target))
    if (size < 1e-08) {
      return(NULL)
    }
    z <- lav_predict_cone_projection(g_used, target / size)
    size <- sqrt(sum(z * z))
    if (size < 1e-07) NULL else z / size
  }

  z <- find_z(colSums(g_used))
  if (is.null(z)) {
    return(out)
  }
  out$drop <- as.numeric(g %*% z) > 1e-07
  for (j in test) {
    z_up <- find_z(basis[j, ])
    z_down <- find_z(-basis[j, ])
    if (!is.null(z_up) && !is.null(z_down)) {
      out$both <- c(out$both, j)
    } else {
      out$sign[j] <- (!is.null(z_up)) - (!is.null(z_down))
    }
    for (z in list(z_up, z_down)) {
      if (!is.null(z)) {
        out$drop <- out$drop | as.numeric(g %*% z) > 1e-07
      }
    }
  }
  out
}

# projection of x on the cone g z >= 0: z = x + g' u, where u >= 0 minimizes the
# length of z (non-negative least squares; the active set algorithm of Lawson &
# Hanson, 1974). For narrow cones, this is more reliable than solve.QP(), which
# may not find a solution due to rounding errors
lav_predict_cone_projection <- function(g = NULL, x = NULL) {
  u <- numeric(nrow(g))
  active <- logical(nrow(g))
  z <- x
  for (iter in seq_len(10L * nrow(g))) {
    violation <- -as.numeric(g %*% z)
    violation[active] <- 0
    if (max(violation) < 1e-12) break
    active[which.max(violation)] <- TRUE
    while (any(active)) {
      u_new <- numeric(length(u))
      u_new[active] <- qr.coef(qr(t(g[active, , drop = FALSE])), -x)
      u_new[is.na(u_new)] <- 0
      neg <- which(active & u_new <= 0)
      if (length(neg) == 0L) break
      # go to the boundary, and drop (at least) one element
      alpha <- u[neg] / pmax(u[neg] - u_new[neg], .Machine$double.xmin)
      u <- u + min(alpha) * (u_new - u)
      active[neg[which.min(alpha)]] <- FALSE
      active[active & u <= 0] <- FALSE
      u[!active] <- 0
      u_new <- u
    }
    u <- u_new
    z <- x + as.numeric(crossprod(g, u))
  }
  z
}

# cholesky factors L (A = L L') of ncase symmetric matrices, stored as rows
lav_predict_batch_chol <- function(a = NULL, d = 1L) {
  l <- matrix(0, nrow(a), d * d)
  pos <- matrix(seq_len(d * d), d, d)
  for (j in seq_len(d)) {
    for (i in j:d) {
      tmp <- a[, pos[i, j]]
      for (k in seq_len(j - 1L)) {
        tmp <- tmp - l[, pos[i, k]] * l[, pos[j, k]]
      }
      if (i == j) {
        tmp[!is.na(tmp) & tmp <= 0] <- NA # not positive definite
        l[, pos[j, j]] <- sqrt(tmp)
      } else {
        l[, pos[i, j]] <- tmp / l[, pos[j, j]]
      }
    }
  }
  l
}

# solve L L' x = b, for ncase systems
lav_predict_batch_solve <- function(l = NULL, b = NULL) {
  d <- ncol(b)
  pos <- matrix(seq_len(d * d), d, d)
  for (i in seq_len(d)) {
    for (k in seq_len(i - 1L)) {
      b[, i] <- b[, i] - l[, pos[i, k]] * b[, k]
    }
    b[, i] <- b[, i] / l[, pos[i, i]]
  }
  for (i in rev(seq_len(d))) {
    for (k in seq_len(d - i) + i) {
      b[, i] <- b[, i] - l[, pos[k, i]] * b[, k]
    }
    b[, i] <- b[, i] / l[, pos[i, i]]
  }
  b
}

# the cases with a simulated block probability: see lav_predict_batch_ghk()
lav_predict_batch_ghk_rows <- function(dat = NULL) {
  unique(unlist(lapply(dat$units, function(x) {
    if (length(x$block$o_idx) > 2L) x$rows
  })))
}

# numerical derivatives of the (exact) gradient, for some of the cases
lav_predict_batch_hessian <- function(eta = NULL, dat = NULL, grad = NULL,
                                      rows = integer(0L)) {
  d <- ncol(eta)
  dat <- lav_predict_batch_subset(dat, rows)
  pos <- matrix(seq_len(d * d), d, d)
  hess <- matrix(0, length(rows), d * d)
  for (j in seq_len(d)) {
    h <- 1e-06 * dat$scale[j]
    eta_h <- eta[rows, , drop = FALSE]
    eta_h[, j] <- eta_h[, j] + h
    grad_h <- lav_predict_batch_obj(eta_h, dat, deriv = TRUE)$grad
    hess[, pos[, j]] <- (grad_h - grad[rows, , drop = FALSE]) / h
  }
  (hess + hess[, as.numeric(t(pos)), drop = FALSE]) / 2
}

# batched Newton-Raphson for the latent scores (EBM or ML) of all the (unique)
# cases of a group at once, using the analytic gradient and Hessian of the
# objective of f_eta_i() in lav_predict_eta_ebm_ml(). Given eta, the linear
# predictor is offset_i + Lambda eta_i, and the log-density of each item is
# concave in the linear predictor; hence the objective is strictly convex, and
# has a unique minimum. Blocks of items with residual covariances (see
# lav_predict_theta_blocks()) are handled by lav_predict_batch_block().
#
# in dat: y, offset, lower, upper: ncase x nvar; mu: ncase x nfac;
# v_inv: nfac x nfac; scale: the (model-implied) standard deviations of the
# latent variables, only used to limit the steps, and for the size of numerical
# derivatives (if NULL: one)
# returns eta (ncase x nfac), converged, and optionally acov (ncase x nfac^2)
#
# the size of a step is the Newton decrement sqrt(g' H^{-1} g): the length of
# the step in units of the standard errors. It does not depend on the scale of
# the latent variables. The last step is always taken, and the convergence is
# quadratic: a step smaller than 'tol' leaves an error of (roughly) tol^2
lav_predict_batch_newton <- function(dat = NULL, start = NULL, acov = FALSE,
                                     tol = 1e-05, max_iter = 100L,
                                     max_step = 5) {
  ncase <- nrow(dat$y)
  d <- ncol(dat$lambda)
  if (is.null(dat$scale)) {
    dat$scale <- rep(1, d)
  }

  # with simulated (GHK) block probabilities: get good starting values first,
  # by ignoring the residual covariances, and by using fewer points. The
  # gradient is exact, but the Hessian is not: the convergence is (fast, but)
  # linear, so use a smaller tolerance
  dat$units <- lav_predict_batch_units(dat)
  if (length(lav_predict_batch_ghk_rows(dat)) > 0L && is.null(dat$npoints)) {
    dat0 <- dat
    dat0$blocks <- NULL
    start <- lav_predict_batch_newton(dat0, start = start, tol = 1e-03)$eta
    dat0 <- dat
    dat0$npoints <- 200L
    start <- lav_predict_batch_newton(dat0, start = start, tol = 1e-03)$eta
    tol <- min(tol, 1e-06)
  }

  eta <- start
  converged <- logical(ncase)
  active <- seq_len(ncase)
  x <- start
  dat_a <- dat
  cur <- lav_predict_batch_obj(x, dat_a, deriv = TRUE)
  for (iter in seq_len(max_iter)) {
    l <- lav_predict_batch_chol(cur$hess, d)
    # the approximate Hessian of the simulated probabilities is not good enough
    # if it is not positive definite, or if the convergence is slow
    rows <- lav_predict_batch_ghk_rows(dat_a)
    if (iter <= 10L) {
      rows <- rows[rowSums(!is.finite(l[rows, , drop = FALSE])) > 0L]
    }
    if (length(rows) > 0L) {
      l[rows, ] <- lav_predict_batch_chol(
        lav_predict_batch_hessian(x, dat_a, grad = cur$grad, rows = rows), d
      )
    }
    step <- lav_predict_batch_solve(l, cur$grad)
    size <- sqrt(pmax(rowSums(step * cur$grad), 0))
    bad <- !is.finite(size)
    # (after the last iteration: the limit of the numerical precision, but close
    # enough to the solution)
    done <- !bad & size <= (if (iter < max_iter) tol else 1e-03)
    eta[active[done], ] <- x[done, , drop = FALSE] - step[done, , drop = FALSE]
    converged[active[done]] <- TRUE

    keep <- which(!bad & !done)
    if (length(keep) == 0L) break
    active <- active[keep]
    x <- x[keep, , drop = FALSE]
    step <- step[keep, , drop = FALSE]
    # if there is no convergence after 20 iterations, the solution may be far
    # away (for example, an outlier): allow larger and larger steps
    limit <- max_step * 2^max(0, iter - 20)
    sd_step <- step / rep(dat$scale, each = nrow(step))
    step <- step * pmin(1, limit / sqrt(rowSums(sd_step * sd_step)))
    obj <- cur$obj[keep]
    if (length(keep) < nrow(dat_a$y)) {
      dat_a <- lav_predict_batch_subset(dat_a, keep)
    }

    x_new <- x - step
    cur <- lav_predict_batch_obj(x_new, dat_a, deriv = TRUE)
    # step halving, only for the cases where the objective increases
    alpha <- 1
    for (h in seq_len(30L)) {
      up <- which(!(cur$obj <= obj + 1e-10 * (1 + abs(obj))))
      if (length(up) == 0L) break
      alpha <- alpha / 2
      x_new[up, ] <- x[up, , drop = FALSE] - alpha * step[up, , drop = FALSE]
      tmp <- lav_predict_batch_obj(
        x_new[up, , drop = FALSE], lav_predict_batch_subset(dat_a, up),
        deriv = TRUE
      )
      cur$obj[up] <- tmp$obj
      cur$grad[up, ] <- tmp$grad
      cur$hess[up, ] <- tmp$hess
    }
    x <- x_new
  }

  out <- list(eta = eta, converged = converged)
  if (acov) {
    cur <- lav_predict_batch_obj(eta, dat, deriv = TRUE)
    l <- lav_predict_batch_chol(cur$hess, d)
    rows <- lav_predict_batch_ghk_rows(dat)
    rows <- rows[converged[rows]]
    if (length(rows) > 0L) {
      l_g <- lav_predict_batch_chol(
        lav_predict_batch_hessian(eta, dat, grad = cur$grad, rows = rows), d
      )
      ok <- which(rowSums(!is.finite(l_g)) == 0L)
      l[rows[ok], ] <- l_g[ok, ]
    }
    out$acov <- do.call(cbind, lapply(seq_len(d), function(j) {
      e <- matrix(0, ncase, d)
      e[, j] <- 1
      lav_predict_batch_solve(l, e)
    }))
  }
  out
}

# nodes 'z' and log(weights) for the integration over d dimensions, relative to
# a standard normal density: product Gauss-Hermite rule, or importance sampling
lav_predict_batch_nodes <- function(d = 1L,
                                    eap_args = lav_predict_eap_args()) {
  nodes <- eap_args$nodes
  if (is.na(nodes)) {
    nodes <- if (d == 1L) 21L else if (d == 2L) 11L else 7L
  }
  if (nodes^d <= eap_args$max_grid) {
    gh <- lav_integration_gauss_hermite(n = nodes, ndim = d, revert = TRUE)
    z <- as.matrix(gh$x)
    log_w <- log(gh$w) + rowSums(z * z)
    z <- sqrt(2) * z
  } else {
    seed_old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    set.seed(20261029L)
    z <- matrix(rnorm(eap_args$draws * d), ncol = d)
    if (!is.null(seed_old)) {
      assign(".Random.seed", seed_old, envir = globalenv())
    } else {
      rm(".Random.seed", envir = globalenv())
    }
    log_w <- 0.5 * rowSums(z * z)
  }
  list(z = z, log_w = log_w)
}

# EAP for all cases at once: see lav_predict_eap_i()
#
# If the number of nodes (or draws) is given by the user, use this rule for all
# the cases. Otherwise, the nodes depend on the case (that is, on the response
# pattern):
# 1. There is no need to integrate over latent variables without any observed
#    indicator (for example, higher-order factors). Given the other latent
#    variables, their mean is a linear function, and their covariance matrix is
#    constant
# 2. The product Gauss-Hermite rule of lav_predict_batch_eap_first()
# 3. If this rule may not be accurate: lav_predict_batch_eap_refine()
lav_predict_batch_eap <- function(dat = NULL, mode = NULL, acov = NULL,
                                  eap_args = list()) {
  d <- ncol(mode)
  if (!eap_args$adaptive) {
    return(lav_predict_batch_eap_rule(
      dat = dat, centre = mode, l = lav_predict_batch_chol(acov, d),
      nodes = lav_predict_batch_nodes(d = d, eap_args = eap_args)
    ))
  }

  items <- c(dat$ord_idx, dat$num_idx)
  active <- (!is.na(dat$y[, items, drop = FALSE])) %*%
    (dat$lambda[items, , drop = FALSE] != 0) > 0
  id <- lav_predict_row_id(+active)
  pos <- matrix(seq_len(d * d), d, d)
  eta <- matrix(0, nrow(mode), d)
  post <- matrix(0, nrow(mode), d * d)
  for (idx in split(seq_along(id), id)) {
    dat_a <- lav_predict_batch_subset(dat, idx)
    a <- which(active[idx[1L], ])
    pos_a <- as.numeric(pos[a, a])
    if (length(a) == d) {
      tmp <- lav_predict_batch_eap_first(
        dat_a, mode = mode[idx, , drop = FALSE],
        acov = acov[idx, , drop = FALSE], max_nodes = eap_args$max_nodes
      )
      eta[idx, ] <- tmp$eta
      post[idx, ] <- tmp$acov
      next
    }

    # E(eta) = mu + b (E(eta_a) - mu_a), V(eta) = b V(eta_a) b' + rest
    v <- solve(dat$v_inv)
    b <- matrix(0, d, d)
    mu <- dat_a$mu
    eta[idx, ] <- mu
    if (length(a) > 0L) {
      dat_a$mu <- mu[, a, drop = FALSE]
      dat_a$v_inv <- solve(v[a, a, drop = FALSE])
      dat_a$lambda <- dat$lambda[, a, drop = FALSE]
      dat_a$lambda2 <- dat$lambda2[, pos_a, drop = FALSE]
      tmp <- lav_predict_batch_eap_first(
        dat_a, mode = mode[idx, a, drop = FALSE],
        acov = acov[idx, pos_a, drop = FALSE], max_nodes = eap_args$max_nodes
      )
      b[, a] <- v[, a, drop = FALSE] %*% dat_a$v_inv
      b[a, a] <- diag(length(a))
      eta[idx, ] <- mu +
        tcrossprod(tmp$eta - dat_a$mu, b[, a, drop = FALSE])
      post[idx, pos_a] <- tmp$acov
      post[idx, ] <- tcrossprod(post[idx, , drop = FALSE], b %x% b)
    }
    rest <- v - b %*% v
    post[idx, ] <- post[idx, , drop = FALSE] +
      rep(as.numeric(rest), each = length(idx))
  }
  list(eta = eta, acov = post)
}

# a product Gauss-Hermite rule, centred at the posterior mode, and scaled by the
# Laplace covariance matrix. If there are many latent variables, only 3 nodes
# per latent variable (or quasi-random points) are possible: then, the result is
# only used to centre and scale the nodes again
lav_predict_batch_eap_first <- function(dat = NULL, mode = NULL, acov = NULL,
                                        max_nodes = 50000L) {
  d <- ncol(mode)
  l <- lav_predict_batch_chol(acov, d)
  n <- c(21L, 11L, 7L, 7L, 5L, 5L, 3L)[min(d, 7L)]
  n <- min(n, floor(max_nodes^(1 / d) + 1e-08))
  if (n > 2L && n^d <= 20000) {
    nodes <- lav_predict_batch_nodes(
      d = d, eap_args = list(nodes = n, max_grid = Inf)
    )
    nodes$grid <- TRUE
  } else {
    n <- 0L
    nodes <- lav_predict_batch_eap_points(d, min(4000L, max_nodes))
  }
  out <- lav_predict_batch_eap_rule(dat, centre = mode, l = l, nodes = nodes)
  if (n < 5L) {
    out <- lav_predict_batch_eap_rule(
      dat, centre = out$eta, nodes = nodes,
      l = lav_predict_batch_eap_scale(out$acov, l)
    )
  }

  # only accurate if the likelihood is smooth, relative to the distance between
  # the nodes. Also use the result itself as the scale: the Laplace
  # approximation may be too narrow (and the result as well). These limits
  # (found by simulation) keep the errors of the means and of the standard
  # deviations below 0.01 standard deviations of the latent variables
  limit <- c(4, 2.5, 1.5, 1.5, 1.3)[min(d, 5L)]
  l_post <- lav_predict_batch_eap_scale(out$acov, l)
  info <- pmax(lav_predict_batch_eap_info(dat, centre = mode, l = l),
               lav_predict_batch_eap_info(dat, centre = out$eta, l = l_post))
  todo <- which(rowSums(!(info < limit)) > 0L)
  if (length(todo) > 0L) {
    tmp <- lav_predict_batch_eap_refine(
      dat = lav_predict_batch_subset(dat, todo),
      centre = out$eta[todo, , drop = FALSE],
      l = lav_predict_batch_eap_scale(
        out$acov[todo, , drop = FALSE] + 0.1 * acov[todo, , drop = FALSE],
        l[todo, , drop = FALSE]
      ),
      max_nodes = max_nodes
    )
    out$eta[todo, ] <- tmp$eta
    out$acov[todo, ] <- tmp$acov
  }
  out
}

# EAP for the cases with a likelihood that is not smooth, relative to the width
# of the posterior. For example, if the loadings are very high, the posterior is
# (almost) a uniform distribution between two thresholds. Use a regular grid,
# which is very accurate as soon as the distance between the nodes is somewhat
# smaller than the sharpest details:
# 1. find the centre and the scale of the posterior, with a coarse grid
# 2. use the distance that is needed according to lav_predict_batch_eap_info(),
#    for every dimension (unless this takes more than max_nodes nodes)
lav_predict_batch_eap_refine <- function(dat = NULL, centre = NULL, l = NULL,
                                         max_nodes = 50000L) {
  d <- ncol(centre)
  if (d > 7L) { # too many dimensions for a grid
    return(lav_predict_batch_eap_rule(
      dat, centre = centre, l = l,
      nodes = lav_predict_batch_eap_points(d, max_nodes)
    ))
  }

  radius <- if (d < 4L) 6 else 5
  step <- c(0.5, 0.6, 0.8, 1, 1.2, 1.3, 1.4)[d]
  nodes <- lav_predict_batch_eap_grid(rep(step, d), radius = radius)
  # the variance within a cell of the grid: if there are only a few nodes with
  # a non-zero probability, the scale should not become (almost) zero
  cell <- step^2 / 12
  todo <- seq_len(nrow(centre))
  for (iter in seq_len(10L)) {
    out <- lav_predict_batch_eap_rule(
      lav_predict_batch_subset(dat, todo), nodes = nodes,
      centre = centre[todo, , drop = FALSE], l = l[todo, , drop = FALSE],
      cell = cell
    )
    centre[todo, ] <- out$eta
    l[todo, ] <- lav_predict_batch_eap_scale(
      out$acov, l[todo, , drop = FALSE]
    )
    ok <- rowSums(!(abs(out$z_mean) < 0.2 & abs(log(out$z_var)) < 0.3)) == 0L
    todo <- todo[!ok]
    if (length(todo) == 0L) break
  }

  # the number of times that the distance is divided by sqrt(2)
  info <- lav_predict_batch_eap_info(dat, centre = centre, l = l)
  level <- ceiling(2 * log2(step / pmax(2.5 / sqrt(1 + info), 0.11)))
  level[!(level > 0)] <- 0
  volume <- pi^(d / 2) / gamma(d / 2 + 1) * radius^d
  if (d > 3L) {
    volume <- volume / 2 # see lav_predict_batch_eap_grid()
  }
  eta <- centre
  acov <- l
  id <- lav_predict_row_id(level)
  for (idx in split(seq_along(id), id)) {
    h <- step * 2^(-level[idx[1L], ] / 2)
    h <- h * max(1, volume / prod(h) / max_nodes)^(1 / d)
    out <- lav_predict_batch_eap_rule(
      lav_predict_batch_subset(dat, idx),
      nodes = lav_predict_batch_eap_grid(h, radius = radius),
      centre = centre[idx, , drop = FALSE], l = l[idx, , drop = FALSE]
    )
    eta[idx, ] <- out$eta
    acov[idx, ] <- out$acov
  }
  list(eta = eta, acov = acov)
}

# how sharp are the details of the likelihood? With eta = centre + L z, the
# information about an element of z in an ordered item is at most
# slope^2 / theta, close to a threshold (elsewhere, the log-density is flat, or
# smoother). A single sharp item is worse than many items with the same total
# information: use the square root of the sum of squares over the items. The
# distance between the nodes should be small, relative to 1 / sqrt(information).
# Items without a threshold within the range of the posterior are (almost)
# constant, and are ignored. Returns a matrix (ncase x d)
lav_predict_batch_eap_info <- function(dat = NULL, centre = NULL, l = NULL) {
  d <- ncol(centre)
  pos <- matrix(seq_len(d * d), d, d)
  o <- dat$ord_idx
  slope <- lapply(seq_len(d), function(a) {
    tcrossprod(l[, pos[, a], drop = FALSE], dat$lambda)
  })
  range <- 6 * sqrt(Reduce(`+`, lapply(slope, function(x) x * x)))
  yhat <- dat$offset + tcrossprod(centre, dat$lambda)
  w <- matrix(0, nrow(yhat), ncol(yhat))
  w[, o] <- pmin(
    abs(dat$lower - yhat), abs(dat$upper - yhat)
  )[, o] < range[, o]
  w[dat$na_idx] <- 0
  w <- w / rep(dat$theta_sd^2, each = nrow(yhat))
  # items with residual covariances: always, and for all items of the block
  units <- Filter(function(x) length(x$block$o_idx) > 0L, dat$units)
  for (unit in units) {
    w[unit$rows, unit$block$idx] <- 0
  }
  out <- vapply(slope, function(x) {
    info <- rowSums((w * x * x)^2)
    for (unit in units) {
      x_b <- x[unit$rows, unit$block$idx, drop = FALSE]
      info[unit$rows] <- info[unit$rows] +
        rowSums((x_b %*% solve(unit$block$theta)) * x_b)^2
    }
    sqrt(info)
  }, numeric(nrow(yhat)))
  matrix(out, ncol = d)
}

# cholesky factors of the covariance matrices, or 'l' if this is not possible
lav_predict_batch_eap_scale <- function(acov = NULL, l = NULL) {
  out <- lav_predict_batch_chol(acov, as.integer(sqrt(ncol(acov))))
  bad <- which(!is.finite(rowSums(out)))
  out[bad, ] <- l[bad, ]
  out
}

# a regular grid: the nodes within a distance 'radius' of the origin, where 'h'
# is the distance between the nodes, for each dimension. If there are four or
# more dimensions, half of the nodes are sufficient (as on a checkerboard)
lav_predict_batch_eap_grid <- function(h = 1, radius = 5) {
  z <- matrix(0, 1L, 0L)
  k <- 0
  for (h_j in h) {
    size <- floor(radius / h_j)
    k_j <- seq(-size, size)
    n <- nrow(z)
    z <- cbind(z[rep(seq_len(n), length(k_j)), , drop = FALSE],
               rep(k_j * h_j, each = n))
    k <- rep(k, length(k_j)) + rep(k_j, each = n)
    keep <- rowSums(z * z) <= radius^2
    z <- z[keep, , drop = FALSE]
    k <- k[keep]
  }
  if (length(h) > 3L) {
    z <- z[k %% 2 == 0, , drop = FALSE]
  }
  list(z = z, log_w = numeric(nrow(z)), grid = TRUE)
}

# importance sampling with (deterministic) quasi-random points
lav_predict_batch_eap_points <- function(d = 1L, npoints = 4000L) {
  z <- qnorm(lav_predict_ghk_points(ndim = d, npoints = npoints %/% 2L))
  z <- rbind(z, -z)
  list(z = z, log_w = 0.5 * rowSums(z * z))
}

# the posterior means and covariance matrices of all cases, with the same nodes
# (see lav_predict_batch_nodes()) for all cases: eta = centre + L z
#
# The prior is a quadratic function of z, and can be computed for all cases and
# nodes at once. For the items that load on a single latent variable (and that
# are not part of a block with residual covariances), the sum of the
# log-densities is a smooth function of that latent variable only: see
# lav_predict_batch_eap_cheb(). The other items are evaluated in every node.
#
# The first j latent variables only depend on the first j elements of z; if the
# nodes are a grid (nodes$grid = TRUE), there are only a few different values
#
# also returns the means (z_mean) and variances (z_var) of z; 'cell' is added to
# the variances of z
lav_predict_batch_eap_rule <- function(dat = NULL, centre = NULL, l = NULL,
                                       nodes = list(), cell = 0) {
  d <- ncol(centre)
  z <- nodes$z
  log_w <- nodes$log_w
  nnodes <- nrow(z)
  row_i <- rep(seq_len(d), d)
  col_j <- rep(seq_len(d), each = d)
  zz <- z[, row_i, drop = FALSE] * z[, col_j, drop = FALSE]
  pos <- matrix(seq_len(d * d), d, d)
  # the unique values of the first j elements of z
  z_first <- lapply(seq_len(d), function(j) {
    z_j <- z[, seq_len(j), drop = FALSE]
    id <- if (j < d) lav_predict_row_id(z_j) else seq_len(nnodes)
    first <- which(!duplicated(id))
    list(z = z_j[first, , drop = FALSE], idx = match(id, id[first]))
  })

  # the items that load on a single latent variable (interpolation is only
  # useful if there are many nodes)
  items <- c(dat$ord_idx, dat$num_idx)
  nload <- rowSums(dat$lambda != 0)
  single <- integer(0L)
  if (nnodes > 64L) {
    single <- setdiff(items[nload[items] == 1L],
                      unlist(lapply(dat$blocks, "[[", "idx")))
  }
  # the remaining items (if they depend on the latent variables): the last
  # latent variable that is needed
  other <- setdiff(items[nload[items] > 0L], single)
  last <- rep(d, nrow(dat$lambda))
  max_points <- nnodes %/% 4L # for the interpolation
  if (isTRUE(nodes$grid)) {
    max_points <- min(max_points, 128L) # with more points, it is too slow
    last <- max.col(dat$lambda != 0, ties.method = "last")
    for (block in dat$blocks) {
      last[block$idx] <- max(last[block$idx])
    }
  }

  eta <- z_mean <- z_var <- matrix(0, nrow(centre), d)
  post <- matrix(0, nrow(centre), d * d)
  # in chunks, to limit the memory needed for the ncase x nnodes matrices
  chunk_size <- max(1L, min(1000L, 1200000L %/% nnodes))
  chunks <- split(seq_len(nrow(centre)),
                  (seq_len(nrow(centre)) - 1L) %/% chunk_size)
  for (idx in chunks) {
    n <- length(idx)
    dat_c <- lav_predict_batch_subset(dat, idx)
    l_c <- l[idx, , drop = FALSE]
    centre_c <- centre[idx, , drop = FALSE]

    # prior: 0.5 (dev + L z)' V^{-1} (dev + L z), without the constant
    dev_v <- (centre_c - dat_c$mu) %*% dat$v_inv
    lin <- matrix(0, n, d)
    quad <- matrix(0, n, d * d)
    for (a in seq_len(d)) {
      for (i in a:d) {
        lin[, a] <- lin[, a] + l_c[, pos[i, a]] * dev_v[, i]
        for (b in seq_len(d)) {
          for (j in b:d) {
            quad[, pos[a, b]] <- quad[, pos[a, b]] +
              l_c[, pos[i, a]] * l_c[, pos[j, b]] * dat$v_inv[i, j]
          }
        }
      }
    }
    lw <- rep(log_w, each = n) - tcrossprod(lin, z) - 0.5 * tcrossprod(quad, zz)

    # items: from here on, without the prior
    dat_c$v_inv <- matrix(0, d, d)
    for (j in seq_len(d)) {
      item_j <- single[dat$lambda[single, j] != 0]
      if (length(item_j) == 0L) next
      tmp <- lav_predict_batch_eap_cheb(
        dat = dat_c, items = item_j, mode = centre_c, j = j,
        l_j = l_c[, pos[j, seq_len(j)], drop = FALSE],
        z = z_first[[j]]$z, max_points = max_points
      )
      lw <- lw + if (j < d) tmp[, z_first[[j]]$idx, drop = FALSE] else tmp
    }
    for (j in unique(last[other])) {
      tmp <- lav_predict_batch_eap_items(
        dat = dat_c, items = other[last[other] == j], mode = centre_c,
        l = l_c, z = z_first[[j]]$z
      )
      lw <- lw + if (j < d) tmp[, z_first[[j]]$idx, drop = FALSE] else tmp
    }

    lw[!is.finite(lw)] <- -Inf
    p <- exp(lw - lw[cbind(seq_len(n), max.col(lw, ties.method = "first"))])
    p <- p / rowSums(p)
    # moments of z, then transform: eta = centre + L z
    m1 <- p %*% z
    cov_z <- p %*% zz - m1[, row_i, drop = FALSE] * m1[, col_j, drop = FALSE]
    cov_z[, diag(pos)] <- cov_z[, diag(pos)] + cell
    z_mean[idx, ] <- m1
    z_var[idx, ] <- cov_z[, diag(pos)]
    for (i in seq_len(d)) {
      eta[idx, i] <- centre_c[, i] + rowSums(
        l_c[, pos[i, seq_len(i)], drop = FALSE] *
          m1[, seq_len(i), drop = FALSE]
      )
      for (j in seq_len(d)) {
        tmp <- 0
        for (a in seq_len(i)) {
          for (b in seq_len(j)) {
            tmp <- tmp + l_c[, pos[i, a]] * cov_z[, pos[a, b]] *
              l_c[, pos[j, b]]
          }
        }
        post[idx, pos[i, j]] <- tmp
      }
    }
  }
  list(eta = eta, acov = post, z_mean = z_mean, z_var = z_var)
}

# the sum of the log-densities of 'items' (and of the blocks with these items),
# which only depend on the first ncol(z) latent variables, for all cases and
# nodes (ncase x nnodes)
lav_predict_batch_eap_items <- function(dat = NULL, items = NULL, mode = NULL,
                                        l = NULL, z = NULL) {
  n <- nrow(mode)
  d <- ncol(mode)
  pos <- matrix(seq_len(d * d), d, d)
  dat$ord_idx <- intersect(dat$ord_idx, items)
  dat$num_idx <- intersect(dat$num_idx, items)
  dat$blocks <- Filter(function(x) any(x$idx %in% items), dat$blocks)
  dat$cache <- new.env(parent = emptyenv()) # depends on the blocks
  out <- matrix(0, n, nrow(z))
  # several nodes at once, if there are only a few cases
  size <- max(1L, 2000L %/% n)
  dat_k <- NULL
  for (k in split(seq_len(nrow(z)), (seq_len(nrow(z)) - 1L) %/% size)) {
    rows <- rep(seq_len(n), length(k))
    if (is.null(dat_k) || length(rows) != nrow(dat_k$y)) {
      dat_k <- lav_predict_batch_subset(dat, rows)
    }
    eta <- mode[rows, , drop = FALSE]
    for (i in seq_len(ncol(z))) {
      for (j in seq_len(i)) {
        eta[, i] <- eta[, i] + l[rows, pos[i, j]] * rep(z[k, j], each = n)
      }
    }
    out[, k] <- -lav_predict_batch_obj(eta, dat_k)$obj
  }
  out
}

# the sum of the log-densities of 'items', which load on latent variable j only,
# for all cases and nodes (ncase x nrow(z)), where eta_j = mode_j + l_j z.
# For each case, this is a smooth function of eta_j: evaluate it in a few
# Chebyshev points (on the range of the nodes), and interpolate. The number of
# points is doubled for the cases where the last coefficients are not (yet)
# negligible; if this is not sufficient, the nodes themselves are used
lav_predict_batch_eap_cheb <- function(dat = NULL, items = NULL, mode = NULL,
                                       j = 1L, l_j = NULL, z = NULL,
                                       max_points = 128L, tol = 1e-07) {
  d <- ncol(mode)
  radius <- as.numeric(abs(l_j) %*% apply(abs(z), 2L, max))
  dat$ord_idx <- intersect(dat$ord_idx, items)
  dat$num_idx <- intersect(dat$num_idx, items)
  dat$blocks <- NULL
  # log-densities of the cases 'rows', for a matrix with values of eta_j
  # (one row per case)
  log_dens <- function(rows, x) {
    eta <- matrix(0, length(x), d)
    eta[, j] <- x
    idx <- rep(rows, times = ncol(x))
    matrix(-lav_predict_batch_obj(eta, lav_predict_batch_subset(dat, idx))$obj,
           length(rows))
  }

  out <- matrix(as.numeric(NA), nrow(mode), nrow(z))
  todo <- which(is.finite(radius))
  npoints <- 16L
  while (length(todo) > 0L && npoints <= max_points) {
    angle <- pi * (seq_len(npoints) - 0.5) / npoints
    values <- log_dens(todo, mode[todo, j] + outer(radius[todo], cos(angle)))
    basis <- cos(outer(angle, seq_len(npoints) - 1L)) * 2 / npoints
    basis[, 1L] <- 1 / npoints
    coefs <- values %*% basis
    size <- rowSums(abs(coefs[, npoints - 0:2, drop = FALSE]))
    ok <- which(is.finite(size) & size < tol)
    if (length(ok) > 0L) {
      # Clenshaw's recurrence
      rows <- todo[ok]
      coefs <- coefs[ok, , drop = FALSE]
      x <- tcrossprod(l_j[rows, , drop = FALSE] / radius[rows], z)
      x2 <- 2 * x
      b1 <- coefs[, npoints]
      b2 <- 0
      for (k in (npoints - 1L):2L) {
        tmp <- x2 * b1 - b2 + coefs[, k]
        b2 <- b1
        b1 <- tmp
      }
      out[rows, ] <- x * b1 - b2 + coefs[, 1L]
      todo <- todo[-ok]
    }
    npoints <- 2L * npoints
  }
  # in small chunks, to limit the memory needed
  chunk_size <- max(1L, 100000L %/% nrow(z))
  for (rows in split(todo, (seq_along(todo) - 1L) %/% chunk_size)) {
    out[rows, ] <- log_dens(
      rows, mode[rows, j] + tcrossprod(l_j[rows, , drop = FALSE], z)
    )
  }
  out
}

# latent scores (and their covariance matrices, if acov = TRUE) of all the cases
# in 'dat': the posterior mode (or ML estimate), or the posterior mean if
# eap = TRUE; 'done' flags the cases for which the scores were found
lav_predict_batch_scores <- function(dat = NULL, acov = FALSE, eap = FALSE,
                                     eap_args = list()) {
  if (length(dat$comp) > 0L) {
    return(lav_predict_comp_scores(dat,
      acov = acov, eap = eap, eap_args = eap_args
    ))
  }
  acov <- acov || eap
  out <- lav_predict_batch_newton(dat,
    start = matrix(0, nrow(dat$y), ncol(dat$lambda)), acov = acov
  )
  out$done <- out$converged & as.logical(dat$observed)
  if (eap) {
    # the nodes need a positive definite matrix; lav_predict_eta_ebm_ml() can
    # use the prior covariance matrix instead
    l <- lav_predict_batch_chol(out$acov, ncol(dat$lambda))
    out$done <- out$done & rowSums(!is.finite(l)) == 0L
  }
  idx <- which(out$done)
  if (eap && length(idx) > 0L) {
    post <- lav_predict_batch_eap(
      dat = lav_predict_batch_subset(dat, idx),
      mode = out$eta[idx, , drop = FALSE],
      acov = out$acov[idx, , drop = FALSE], eap_args = eap_args
    )
    out$eta[idx, ] <- post$eta
    out$acov[idx, ] <- post$acov
    out$done[idx] <- rowSums(!is.finite(cbind(post$eta, post$acov))) == 0L
  }
  out
}

# same, but the cases are divided over the processes: one chunk per process, so
# that every process still handles many cases at once
lav_predict_batch_parallel <- function(dat = NULL, run_mode = "no",
                                       ncpus = 1L, cl = NULL, acov = FALSE,
                                       eap = FALSE, eap_args = list()) {
  if (run_mode == "no") {
    return(lav_predict_batch_scores(dat,
      acov = acov, eap = eap, eap_args = eap_args
    ))
  }
  ncase <- nrow(dat$y)
  nchunk <- min(ncase, if (run_mode == "snow") length(cl) else ncpus)
  chunks <- split(seq_len(ncase), rep_len(seq_len(nchunk), ncase))
  dat_list <- lapply(unname(chunks), function(idx) {
    lav_predict_batch_subset(dat, idx)
  })
  if (run_mode == "snow") {
    res <- parallel::parLapply(cl, dat_list, lav_predict_batch_scores,
      acov = acov, eap = eap, eap_args = eap_args
    )
  } else {
    res <- parallel::mclapply(dat_list, lav_predict_batch_scores,
      acov = acov, eap = eap, eap_args = eap_args, mc.cores = nchunk
    )
    # a child process that failed (or was killed) returns an error object, or
    # NULL: run these chunks again in this process, so that the results are
    # complete (or the error is shown as it is)
    failed <- which(!vapply(res, is.list, logical(1L)))
    if (length(failed) > 0L) {
      res[failed] <- lapply(dat_list[failed], lav_predict_batch_scores,
        acov = acov, eap = eap, eap_args = eap_args
      )
    }
  }

  # back in the original order
  row_idx <- order(unlist(chunks, use.names = FALSE))
  out <- list(
    eta = do.call(rbind, lapply(res, "[[", "eta"))[row_idx, , drop = FALSE],
    done = unlist(lapply(res, "[[", "done"))[row_idx]
  )
  out$no_curvature <- unlist(lapply(res, "[[", "no_curvature"))[row_idx]
  if (acov || eap) {
    out$acov <- do.call(rbind, lapply(res, "[[", "acov"))[row_idx, ,
      drop = FALSE]
  }
  out
}
