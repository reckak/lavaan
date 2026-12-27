# marginal ML (estimator = "MML")
#
# The regular latent variables (f) are integrated out, using Gauss-Hermite
# quadrature. The observed dependent variables (which are 'dummy' latent
# variables in the LISREL representation) are not. Given x, f and the observed
# variables (y*, for the ordered variables) are normally distributed. The
# numeric variables have a normal density (the integral is known); the
# quadrature is only needed for the probability of the ordered variables, given
# the numeric variables:
#
#   E(y*_ord | x, y_num, node)   = E(y*_ord | x, y_num) + w node
#   Var(y*_ord | x, y_num, node) = var_ord
#
# where the elements of 'node' (the quadrature points) are independent
# standard normal variables. This holds for all (linear) structural models,
# see lav_mml_moments(). Residual correlations between the ordered variables
# (given the numeric variables) are not supported (see lav_mml_check()).

# the moments of the observed variables, given the model matrices of a single
# group; NULL if a covariance matrix is not positive definite
lav_mml_moments <- function(mlist = NULL, lv_dummy_idx = integer(0L),
                            num_idx = integer(0L), ord_idx = integer(0L)) {
  mm_lambda <- mlist$lambda
  lv_idx <- setdiff(seq_len(ncol(mm_lambda)), lv_dummy_idx)
  nf <- length(lv_idx)
  ib_inv <- lav_lisrel_ibinv(mlist = mlist)
  lambda__ib_inv <- mm_lambda %*% ib_inv
  veta <- ib_inv %*% mlist$psi %*% t(ib_inv)

  # the inverse of the Cholesky factor, or NULL
  chol_inverse <- function(x) {
    if (nrow(x) == 0L) {
      return(x)
    }
    out <- if (anyNA(x)) NULL else try(chol(x), silent = TRUE)
    if (is.null(out) || inherits(out, "try-error")) {
      return(NULL)
    }
    backsolve(out, diag(nrow(x)))
  }

  # the covariance matrix of (f, y*)
  lambda_all <- rbind(
    diag(ncol(mm_lambda))[lv_idx, , drop = FALSE], mm_lambda
  )
  sigma <- lambda_all %*% veta %*% t(lambda_all)
  y_idx <- nf + seq_len(nrow(mm_lambda))
  sigma[y_idx, y_idx] <- sigma[y_idx, y_idx] + mlist$theta

  # given the numeric variables: the covariance matrix of (f, y*_ord), and the
  # regression coefficients
  num <- nf + num_idx
  rest <- c(seq_len(nf), nf + ord_idx)
  num_chol_inv <- chol_inverse(sigma[num, num, drop = FALSE])
  if (is.null(num_chol_inv)) {
    return(NULL)
  }
  num_inv <- tcrossprod(num_chol_inv)
  coef <- sigma[rest, num, drop = FALSE] %*% num_inv
  cond <- sigma[rest, rest, drop = FALSE] -
    tcrossprod(coef, sigma[rest, num, drop = FALSE])

  # f = E(f | y_num) + t(chol_f) %*% node
  f_idx <- seq_len(nf)
  chol_inv <- chol_inverse(cond[f_idx, f_idx, drop = FALSE])
  if (is.null(chol_inv)) {
    return(NULL)
  }
  ord <- nf + seq_along(ord_idx)
  w <- cond[ord, f_idx, drop = FALSE] %*% chol_inv

  list(
    mu = as.numeric(mlist$nu + lambda__ib_inv %*% mlist$alpha),
    pi = if (!is.null(mlist$gamma)) lambda__ib_inv %*% mlist$gamma,
    vy = sigma[y_idx, y_idx, drop = FALSE],
    num_inv = num_inv, num_log_det = -2 * sum(log(diag(num_chol_inv))),
    coef = coef[ord, , drop = FALSE], w = w,
    var_ord = diag(cond)[ord] - rowSums(w^2), tau = as.numeric(mlist$tau),
    # for the gradient
    lambda_all = lambda_all, y_idx = y_idx, num = num, rest = rest,
    coef_all = coef, chol_inv = chol_inv, ib_inv = ib_inv,
    lambda__ib_inv = lambda__ib_inv, veta = veta
  )
}

# the chain rule for lav_mml_moments(): the derivatives (of the loglikelihood)
# with respect to the elements of the model matrices, given the derivatives
# with respect to mu, pi, tau, vy_num, coef, w and var_ord
lav_mml_moments_grad <- function(mlist = NULL, mom = NULL, d_mom = NULL) {
  f_idx <- seq_len(ncol(mom$w))
  ord <- ncol(mom$w) + seq_len(nrow(mom$w))

  # var_ord = diag(cond[ord, ord]) - rowSums(w^2); w = cond[ord, f] chol_inv;
  # chol_inv = solve(chol(cond[f, f]))
  d_w <- d_mom$w - 2 * d_mom$var_ord * mom$w
  tmp <- -crossprod(d_w, mom$w)
  tmp[upper.tri(tmp)] <- 0
  diag(tmp) <- diag(tmp) / 2
  d_cond <- 0 * tcrossprod(mom$coef_all)
  diag(d_cond)[ord] <- d_mom$var_ord
  d_cond[ord, f_idx] <- d_w %*% t(mom$chol_inv)
  d_cond[f_idx, f_idx] <- mom$chol_inv %*% tmp %*% t(mom$chol_inv)
  d_cond <- (d_cond + t(d_cond)) / 2

  # coef = sigma[rest, num] num_inv; cond = sigma[rest, rest] -
  # sigma[rest, num] num_inv sigma[num, rest]
  d_coef <- 0 * mom$coef_all
  d_coef[ord, ] <- d_mom$coef
  d_coef <- d_coef %*% mom$num_inv
  d_sigma <- matrix(0, nrow(mom$lambda_all), nrow(mom$lambda_all))
  d_sigma[mom$rest, mom$rest] <- d_cond
  d_sigma[mom$rest, mom$num] <- d_coef - 2 * d_cond %*% mom$coef_all
  d_sigma[mom$num, mom$num] <- d_mom$vy_num +
    crossprod(mom$coef_all, d_cond %*% mom$coef_all - d_coef)
  d_sigma <- (d_sigma + t(d_sigma)) / 2

  # sigma = lambda_all veta t(lambda_all) + theta
  d_lambda <- 2 * d_sigma %*% mom$lambda_all
  d_veta <- crossprod(mom$lambda_all, d_lambda) / 2

  # the means
  eta <- tcrossprod(d_mom$mu, mom$ib_inv %*% mlist$alpha)
  if (!is.null(mlist$gamma)) {
    eta <- eta + tcrossprod(d_mom$pi, mom$ib_inv %*% mlist$gamma)
  }

  out <- list(
    lambda = d_lambda[mom$y_idx, , drop = FALSE] %*% mom$veta + eta,
    theta = d_sigma[mom$y_idx, mom$y_idx, drop = FALSE],
    psi = t(mom$ib_inv) %*% d_veta %*% mom$ib_inv,
    nu = d_mom$mu,
    alpha = crossprod(mom$lambda__ib_inv, d_mom$mu),
    tau = d_mom$tau
  )
  if (!is.null(mlist$beta)) {
    out$beta <- 2 * t(mom$ib_inv) %*% d_veta %*% mom$veta +
      crossprod(mom$lambda__ib_inv, eta)
  }
  if (!is.null(mlist$gamma)) {
    out$gamma <- crossprod(mom$lambda__ib_inv, d_mom$pi)
  }
  out
}

# the log of the probability of the intervals (lower, upper), for a standard
# normal or logistic variable
lav_mml_log_prob <- function(lower, upper, link = "probit") {
  cdf <- if (link == "logit") plogis else pnorm
  # use the tail that contains the interval
  flip <- which(lower > 0)
  tmp <- lower[flip]
  lower[flip] <- -upper[flip]
  upper[flip] <- -tmp
  log_prob <- log(cdf(upper) - cdf(lower))
  # far in the tail
  idx <- which(log_prob < -600)
  if (length(idx) > 0L) {
    log_upper <- cdf(upper[idx], log.p = TRUE)
    log_prob[idx] <- log_upper +
      log1p(-exp(cdf(lower[idx], log.p = TRUE) - log_upper))
  }
  log_prob
}

# the density at the bounds of the intervals, divided by their probability
lav_mml_dens <- function(bound, log_prob, link = "probit") {
  pdf <- if (link == "logit") dlogis else dnorm
  dens <- pdf(bound) * exp(-log_prob)
  idx <- which(log_prob < -600)
  if (length(idx) > 0L) {
    dens[idx] <- exp(pdf(bound[idx], log = TRUE) - log_prob[idx])
  }
  dens
}

# the casewise marginal loglikelihood for a single group; if grad = TRUE, the
# attribute "gradient" has the derivatives of their sum, with respect to the
# elements of the model matrices
lav_model_mml_loglik <- function(lavmodel = NULL, glist = NULL, group = 1L,
                                 lavdata = NULL, lavcache = NULL,
                                 grad = FALSE) {
  y <- lavdata@X[[group]]
  exo <- if (lavmodel@conditional.x) lavdata@eXo[[group]]
  nobs <- nrow(y)
  node <- lavcache[[group]]$GH$x
  log_weight <- log(as.numeric(lavcache[[group]]$GH$w))
  link <- if (lavmodel@link == "logit") "logit" else "probit"

  mm_in_group <- 1:lavmodel@nmat[group] + cumsum(c(0, lavmodel@nmat))[group]
  mlist <- glist[mm_in_group]
  th_idx <- lavmodel@th.idx[[group]]
  th_idx <- th_idx[th_idx > 0L]
  ord_idx <- unique(th_idx)
  num_idx <- setdiff(seq_len(ncol(y)), ord_idx)

  # not in the parameter space?
  failed <- rep(-Inf, nobs)
  mom <- lav_mml_moments(
    mlist = mlist, lv_dummy_idx = c(
      lavmodel@ov.y.dummy.lv.idx[[group]], lavmodel@ov.x.dummy.lv.idx[[group]]
    ), num_idx = num_idx, ord_idx = ord_idx
  )
  if (is.null(mom) || any(mom$var_ord <= 0) ||
      any(diff(mom$tau)[diff(th_idx) == 0] <= 0)) {
    return(failed)
  }

  # the means given x
  mean_y <- matrix(mom$mu, nobs, ncol(y), byrow = TRUE)
  if (!is.null(mom$pi)) {
    mean_y <- mean_y + tcrossprod(exo, mom$pi)
  }

  # the numeric variables
  res <- y[, num_idx, drop = FALSE] - mean_y[, num_idx, drop = FALSE]
  res_scaled <- res %*% mom$num_inv
  loglik_num <- -0.5 * (length(num_idx) * log(2 * pi) + mom$num_log_det +
                          rowSums(res_scaled * res))

  # the ordered variables, given the numeric variables
  mean_ord <- mean_y[, ord_idx, drop = FALSE] + tcrossprod(res, mom$coef)
  sd_ord <- sqrt(mom$var_ord)

  # the thresholds for each case
  lower <- upper <- matrix(0, nobs, length(ord_idx))
  for (j in seq_along(ord_idx)) {
    cuts <- c(-Inf, mom$tau[th_idx == ord_idx[j]], Inf)
    lower[, j] <- (cuts[y[, ord_idx[j]]] - mean_ord[, j]) / sd_ord[j]
    upper[, j] <- (cuts[y[, ord_idx[j]] + 1L] - mean_ord[, j]) / sd_ord[j]
  }

  # the joint density of the ordered variables and the nodes: use blocks of
  # nodes, to limit the size of the matrices
  block <- ceiling(seq_len(nrow(node)) * (nobs / 5e+05))
  block <- split(seq_len(nrow(node)), block)
  log_joint <- matrix(0, nobs, nrow(node))
  # the gradient needs the probabilities again (store them, if possible)
  log_prob <- vector("list", length(ord_idx))
  store <- grad && length(log_joint) * length(ord_idx) < 1e+07
  for (b in seq_along(block)) {
    idx <- block[[b]]
    node_b <- node[idx, , drop = FALSE]
    out <- matrix(log_weight[idx], nobs, length(idx), byrow = TRUE)
    for (j in seq_along(ord_idx)) {
      shift <- rep(as.numeric(node_b %*% mom$w[j, ]) / sd_ord[j], each = nobs)
      prob_b <- lav_mml_log_prob(lower[, j] - shift, upper[, j] - shift,
                                 link = link)
      out <- out + prob_b
      if (store) {
        log_prob[[j]][[b]] <- prob_b
      }
    }
    log_joint[, idx] <- out
  }
  top <- log_joint[cbind(seq_len(nobs), max.col(log_joint, "first"))]
  post <- exp(log_joint - top)
  loglik <- loglik_num + top + log(rowSums(post))
  # fixed.x = TRUE: the likelihood is conditional on x
  x_idx <- lavmodel@ov.x.dummy.ov.idx[[group]]
  if (lavmodel@fixed.x && length(x_idx) > 0L) {
    x_chol <- chol(mom$vy[x_idx, x_idx, drop = FALSE])
    x_res <- t(y[, x_idx, drop = FALSE]) - mom$mu[x_idx]
    loglik <- loglik + 0.5 * length(x_idx) * log(2 * pi) +
      sum(log(diag(x_chol))) +
      0.5 * colSums(backsolve(x_chol, x_res, transpose = TRUE)^2)
  }
  loglik[is.na(loglik)] <- -Inf
  if (!grad || !all(is.finite(loglik))) {
    return(loglik)
  }

  # gradient: the expected value of the derivatives, given the posterior
  # distribution of the nodes
  post <- post / rowSums(post)
  d_mean <- matrix(0, nobs, ncol(y))
  d_w <- 0 * mom$w

  # the ordered variables, given the numeric variables
  d_tau <- numeric(length(mom$tau))
  d_var <- numeric(length(ord_idx))
  for (j in seq_along(ord_idx)) {
    v <- ord_idx[j]
    d_lower <- d_upper <- numeric(nobs)
    for (b in seq_along(block)) {
      idx <- block[[b]]
      node_b <- node[idx, , drop = FALSE]
      shift <- rep(as.numeric(node_b %*% mom$w[j, ]) / sd_ord[j], each = nobs)
      lower_b <- lower[, j] - shift
      upper_b <- upper[, j] - shift
      prob_b <- if (store) {
        log_prob[[j]][[b]]
      } else {
        lav_mml_log_prob(lower_b, upper_b, link = link)
      }
      post_b <- post[, idx, drop = FALSE] / sd_ord[j]
      dens_l <- post_b * lav_mml_dens(lower_b, prob_b, link = link)
      dens_u <- post_b * lav_mml_dens(upper_b, prob_b, link = link)
      d_lower <- d_lower + rowSums(dens_l)
      d_upper <- d_upper + rowSums(dens_u)
      d_w[j, ] <- d_w[j, ] + colSums(dens_l - dens_u) %*% node_b
      lower_b[!is.finite(lower_b)] <- 0
      upper_b[!is.finite(upper_b)] <- 0
      d_var[j] <- d_var[j] +
        sum(dens_l * lower_b - dens_u * upper_b) / (2 * sd_ord[j])
    }
    d_mean[, v] <- d_lower - d_upper
    for (k in which(th_idx == v)) {
      cat_k <- k - match(v, th_idx) + 1L
      d_tau[k] <- sum(d_upper[y[, v] == cat_k]) -
        sum(d_lower[y[, v] == cat_k + 1L])
    }
  }

  # the numeric variables
  d_mean_ord <- d_mean[, ord_idx, drop = FALSE]
  d_mean[, num_idx] <- res_scaled - d_mean_ord %*% mom$coef

  attr(loglik, "gradient") <- lav_mml_moments_grad(
    mlist = mlist, mom = mom, d_mom = list(
      mu = colSums(d_mean),
      pi = if (!is.null(mom$pi)) crossprod(d_mean, exo),
      tau = d_tau, coef = crossprod(d_mean_ord, res), w = d_w,
      var_ord = d_var,
      vy_num = 0.5 * (crossprod(res_scaled) - nobs * mom$num_inv)
    )
  )
  loglik
}

# stop if the marginal likelihood of this model is not available
lav_mml_check <- function(lavmodel = NULL, lavdata = NULL) {
  reason <- lav_mml_not_available(lavmodel = lavmodel, lavdata = lavdata)
  if (!is.null(reason)) {
    lav_msg_stop(gettextf(
      "The marginal likelihood (estimator = %1$s) is not available %2$s.",
      dQuote("MML"), reason
    ))
  }
  invisible(NULL)
}

# the reason, or NULL. To find out if some of the residuals are correlated, the
# free parameters get arbitrary (but different) values: a covariance is only
# zero for these values if it is always zero
lav_mml_not_available <- function(lavmodel = NULL, lavdata = NULL) {
  if (lavdata@nlevels > 1L) {
    return(gettext("for multilevel data"))
  }
  if (lavdata@data.type == "moment") {
    return(gettext("if there are only sample statistics"))
  }
  if (any(vapply(lavdata@X, anyNA, logical(1L)))) {
    return(gettextf(
      "for incomplete data; use missing = %s", dQuote("listwise")
    ))
  }
  if (lavmodel@composites) {
    return(gettext("for composites"))
  }

  # the arbitrary values: small regressions and covariances
  glist <- lavmodel@GLIST
  value <- 0.2 + 0.1 * sin(seq_len(max(0L, unlist(lavmodel@x.free.idx))))
  for (mm in seq_along(glist)) {
    m_idx <- lavmodel@m.free.idx[[mm]]
    if (names(glist)[mm] == "delta" &&
        (length(m_idx) > 0L || any(glist[[mm]] != 1))) {
      return(gettext("if there are scaling factors (~*~)"))
    }
    glist[[mm]][m_idx] <- value[lavmodel@x.free.idx[[mm]]]
    if (names(glist)[mm] %in% c("theta", "psi")) {
      diag_idx <- intersect(m_idx, lav_mat_diag_idx(ncol(glist[[mm]])))
      glist[[mm]][diag_idx] <- glist[[mm]][diag_idx] + 1
    }
  }

  correlated <- function(x) {
    which(rowSums(abs(x) > 1e-08) > 1) # (including the variance)
  }
  for (g in seq_len(lavdata@ngroups)) {
    mm_in_group <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    mlist <- glist[mm_in_group]
    ov_names <- lavdata@ov.names[[g]]
    ord_idx <- unique(lavmodel@th.idx[[g]])
    ord_idx <- ord_idx[ord_idx > 0L]
    num_idx <- setdiff(seq_len(nrow(mlist$lambda)), ord_idx)
    dummy_idx <- c(
      lavmodel@ov.y.dummy.lv.idx[[g]], lavmodel@ov.x.dummy.lv.idx[[g]]
    )

    # the covariance matrix of the latent variables and y*
    n_lv <- ncol(mlist$lambda)
    lambda_all <- rbind(diag(n_lv), mlist$lambda) %*%
      lav_lisrel_ibinv(mlist = mlist)
    sigma <- lambda_all %*% mlist$psi %*% t(lambda_all)
    y_idx <- n_lv + seq_len(nrow(mlist$lambda))
    sigma[y_idx, y_idx] <- sigma[y_idx, y_idx] + mlist$theta

    # the ordered variables, given the latent and the numeric variables
    given <- c(setdiff(seq_len(n_lv), dummy_idx), y_idx[num_idx])
    v_given <- sigma[given, given, drop = FALSE]
    if (any(diag(v_given) < 1e-08) ||
        (length(given) > 1L && qr(cov2cor(v_given))$rank < length(given))) {
      return(gettext(
        "if the covariance matrix of the latent variables is singular, or if a
        numeric variable has no residual variance"))
    }
    if (length(ord_idx) == 0L) {
      next
    }
    res_cov <- sigma[y_idx, y_idx, drop = FALSE]
    if (length(given) > 0L) {
      res_cov <- res_cov - sigma[y_idx, given, drop = FALSE] %*%
        solve(v_given, sigma[given, y_idx, drop = FALSE])
    }
    bad_idx <- correlated(res_cov[ord_idx, ord_idx, drop = FALSE])
    if (length(bad_idx) > 0L) {
      return(gettextf(
        "if ordered variables have correlated residuals (which can be fixed to
        zero in the model syntax), or if an ordered variable depends on another
        ordered variable: %s",
        lav_msg_view(ov_names[ord_idx[bad_idx]], "none")))
    }

    # logit: the latent responses are not normal; nothing can depend on them
    # (the variance of their residuals is not reduced by the other variables)
    if (lavmodel@link == "logit") {
      lambda_dummy <- mlist$lambda[, dummy_idx, drop = FALSE]
      own_cov <- mlist$theta + lambda_dummy %*%
        mlist$psi[dummy_idx, dummy_idx, drop = FALSE] %*% t(lambda_dummy)
      bad_idx <- intersect(ord_idx, c(
        which(abs(diag(res_cov) - diag(own_cov)) > 1e-08), correlated(own_cov)
      ))
      if (length(bad_idx) > 0L) {
        return(gettextf(
          "if link = %1$s and an ordered variable has an effect on another
          variable, or a residual covariance: %2$s", dQuote("logit"),
          lav_msg_view(ov_names[bad_idx], "none")))
      }
    }
  }

  NULL
}
