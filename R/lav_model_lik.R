# marginal ML (estimator = "MML")
#
# The regular latent variables are integrated out, using Gauss-Hermite
# quadrature. The observed dependent variables (which are 'dummy' latent
# variables in the LISREL representation) are not: given the latent variables
# (and x), all the observed variables (y*, for the ordered variables) are
# normally distributed; the mean depends on the latent variables:
#
#   E(y* | x, node)   = mu + pi x + w node
#   Cov(y* | x, node) = omega
#
# where the elements of 'node' (the quadrature points) are independent
# standard normal variables. This holds for all (linear) structural models,
# see lav_mml_moments(). If the residuals (omega) are correlated, the numeric
# variables are handled jointly, and the ordered variables are conditioned on
# the numeric variables. Residual correlations between the ordered variables
# (given the numeric variables) are not supported (see lav_mml_check()).

# mu, pi, w and omega, given the model matrices of a single group; NULL if the
# covariance matrix of the latent variables is not positive definite
lav_mml_moments <- function(mlist = NULL, lv_dummy_idx = integer(0L)) {
  mm_lambda <- mlist$lambda
  lv_idx <- setdiff(seq_len(ncol(mm_lambda)), lv_dummy_idx)

  if (is.null(mlist$beta)) {
    ib_inv <- diag(ncol(mm_lambda))
  } else {
    ib_inv <- lav_lisrel_ibinv(mlist = mlist)
  }
  lambda__ib_inv <- mm_lambda %*% ib_inv
  veta <- ib_inv %*% mlist$psi %*% t(ib_inv)
  vyf <- mm_lambda %*% veta[, lv_idx, drop = FALSE]
  vy <- mm_lambda %*% veta %*% t(mm_lambda) + mlist$theta

  # the latent variables: eta = E(eta | x) + t(chol_f) %*% node
  chol_inv <- matrix(0, length(lv_idx), length(lv_idx))
  if (length(lv_idx) > 0L) {
    vf <- veta[lv_idx, lv_idx, drop = FALSE]
    chol_f <- if (anyNA(vf)) NULL else try(chol(vf), silent = TRUE)
    if (is.null(chol_f) || inherits(chol_f, "try-error")) {
      return(NULL)
    }
    chol_inv <- backsolve(chol_f, diag(length(lv_idx)))
  }
  w <- vyf %*% chol_inv

  list(
    mu = as.numeric(mlist$nu + lambda__ib_inv %*% mlist$alpha),
    pi = if (!is.null(mlist$gamma)) lambda__ib_inv %*% mlist$gamma,
    w = w, vy = vy, omega = vy - tcrossprod(w), tau = as.numeric(mlist$tau),
    # for the gradient
    lv_idx = lv_idx, ib_inv = ib_inv, lambda__ib_inv = lambda__ib_inv,
    veta = veta, chol_inv = chol_inv
  )
}

# the chain rule for lav_mml_moments(): the derivatives (of the loglikelihood)
# with respect to the elements of the model matrices, given the derivatives
# with respect to mu, pi, w, omega and tau
lav_mml_moments_grad <- function(mlist = NULL, mom = NULL, d_mom = NULL) {
  lambda <- mlist$lambda
  lv_idx <- mom$lv_idx
  d_omega <- (d_mom$omega + t(d_mom$omega)) / 2

  # omega = vy - w t(w); w = vyf chol_inv
  d_w <- d_mom$w - 2 * d_omega %*% mom$w
  d_vyf <- d_w %*% t(mom$chol_inv)

  # chol_f = chol(vf)
  tmp <- -crossprod(d_w, mom$w)
  tmp[upper.tri(tmp)] <- 0
  diag(tmp) <- diag(tmp) / 2
  d_vf <- mom$chol_inv %*% tmp %*% t(mom$chol_inv)

  # vyf = lambda veta[, f]; vf = veta[f, f]; vy = lambda veta t(lambda) + theta
  d_veta <- t(lambda) %*% d_omega %*% lambda
  d_veta[, lv_idx] <- d_veta[, lv_idx] + t(lambda) %*% d_vyf
  d_veta[lv_idx, lv_idx] <- d_veta[lv_idx, lv_idx] + d_vf
  d_veta <- (d_veta + t(d_veta)) / 2

  # the means
  eta <- tcrossprod(d_mom$mu, mom$ib_inv %*% mlist$alpha)
  if (!is.null(mlist$gamma)) {
    eta <- eta + tcrossprod(d_mom$pi, mom$ib_inv %*% mlist$gamma)
  }

  out <- list(
    lambda = 2 * d_omega %*% lambda %*% mom$veta +
      d_vyf %*% mom$veta[lv_idx, , drop = FALSE] + eta,
    theta = d_omega,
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
  mom <- lav_mml_moments(mlist, lv_dummy_idx = c(
    lavmodel@ov.y.dummy.lv.idx[[group]], lavmodel@ov.x.dummy.lv.idx[[group]]
  ))
  if (is.null(mom) || any(diff(mom$tau)[diff(th_idx) == 0] <= 0)) {
    return(failed)
  }

  # the means given x (without the contribution of the nodes)
  mean_y <- matrix(mom$mu, nobs, ncol(y), byrow = TRUE)
  if (!is.null(mom$pi)) {
    mean_y <- mean_y + tcrossprod(exo, mom$pi)
  }

  # the numeric variables
  w_num <- mom$w[num_idx, , drop = FALSE]
  res <- y[, num_idx, drop = FALSE] - mean_y[, num_idx, drop = FALSE]
  omega_inv <- matrix(0, length(num_idx), length(num_idx))
  log_det <- 0
  if (length(num_idx) > 0L) {
    omega_chol <- try(chol(mom$omega[num_idx, num_idx, drop = FALSE]),
                      silent = TRUE)
    if (inherits(omega_chol, "try-error")) {
      return(failed)
    }
    omega_inv <- chol2inv(omega_chol)
    log_det <- 2 * sum(log(diag(omega_chol)))
  }

  # the ordered variables, given the numeric variables
  coef <- mom$omega[ord_idx, num_idx, drop = FALSE] %*% omega_inv
  w_ord <- mom$w[ord_idx, , drop = FALSE] - coef %*% w_num
  mean_ord <- mean_y[, ord_idx, drop = FALSE] + tcrossprod(res, coef)
  var_ord <- diag(mom$omega)[ord_idx] -
    rowSums(coef * mom$omega[ord_idx, num_idx, drop = FALSE])
  if (any(var_ord <= 0)) {
    return(failed)
  }
  sd_ord <- sqrt(var_ord)

  # the thresholds for each case
  lower <- upper <- matrix(0, nobs, length(ord_idx))
  for (j in seq_along(ord_idx)) {
    cuts <- c(-Inf, mom$tau[th_idx == ord_idx[j]], Inf)
    lower[, j] <- (cuts[y[, ord_idx[j]]] - mean_ord[, j]) / sd_ord[j]
    upper[, j] <- (cuts[y[, ord_idx[j]] + 1L] - mean_ord[, j]) / sd_ord[j]
  }

  # the joint density of the data and the nodes: use blocks of nodes, to limit
  # the size of the matrices
  block <- ceiling(seq_len(nrow(node)) * (nobs / 5e+05))
  block <- split(seq_len(nrow(node)), block)
  quad <- 0.5 * rowSums((res %*% omega_inv) * res)
  log_joint <- matrix(0, nobs, nrow(node))
  # the gradient needs the probabilities again (store them, if possible)
  log_prob <- vector("list", length(ord_idx))
  store <- grad && length(log_joint) * length(ord_idx) < 1e+07
  for (b in seq_along(block)) {
    idx <- block[[b]]
    node_b <- node[idx, , drop = FALSE]
    shift_num <- tcrossprod(node_b, w_num)
    # -0.5 t(res - shift) omega_inv (res - shift)
    out <- tcrossprod(res %*% omega_inv, shift_num) - quad
    out <- out + rep(log_weight[idx] - 0.5 * (
      rowSums((shift_num %*% omega_inv) * shift_num) + log_det +
        length(num_idx) * log(2 * pi)
    ), each = nobs)
    for (j in seq_along(ord_idx)) {
      shift <- rep(as.numeric(node_b %*% w_ord[j, ]) / sd_ord[j], each = nobs)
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
  loglik <- top + log(rowSums(post))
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
  node_mean <- post %*% node
  node_cross <- crossprod(node, colSums(post) * node)

  # the numeric variables
  res_node <- crossprod(res, node_mean)
  w_cross <- w_num %*% node_cross
  res_cross <- crossprod(res) - tcrossprod(res_node, w_num) -
    tcrossprod(w_num, res_node) + tcrossprod(w_cross, w_num)
  d_mean <- matrix(0, nobs, ncol(y))
  d_mean[, num_idx] <- (res - tcrossprod(node_mean, w_num)) %*% omega_inv
  d_w <- 0 * mom$w
  d_w[num_idx, ] <- omega_inv %*% (res_node - w_cross)
  d_omega <- 0 * mom$omega
  d_omega[num_idx, num_idx] <-
    0.5 * (omega_inv %*% res_cross %*% omega_inv - nobs * omega_inv)

  # the ordered variables, given the numeric variables
  d_tau <- numeric(length(mom$tau))
  d_var <- numeric(length(ord_idx))
  for (j in seq_along(ord_idx)) {
    v <- ord_idx[j]
    d_lower <- d_upper <- numeric(nobs)
    for (b in seq_along(block)) {
      idx <- block[[b]]
      node_b <- node[idx, , drop = FALSE]
      shift <- rep(as.numeric(node_b %*% w_ord[j, ]) / sd_ord[j], each = nobs)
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
      d_w[v, ] <- d_w[v, ] + colSums(dens_l - dens_u) %*% node_b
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

  # the conditional moments depend on the moments of the numeric variables
  if (length(num_idx) > 0L && length(ord_idx) > 0L) {
    d_w_ord <- d_w[ord_idx, , drop = FALSE]
    d_mean_ord <- d_mean[, ord_idx, drop = FALSE]
    d_coef <- crossprod(d_mean_ord, res) - tcrossprod(d_w_ord, w_num)
    d_mean[, num_idx] <- d_mean[, num_idx] - d_mean_ord %*% coef
    d_w[num_idx, ] <- d_w[num_idx, ] - crossprod(coef, d_w_ord)
    d_omega[ord_idx, num_idx] <- d_coef %*% omega_inv - 2 * d_var * coef
    d_omega[num_idx, num_idx] <- d_omega[num_idx, num_idx] -
      crossprod(coef, d_coef %*% omega_inv) + crossprod(coef, d_var * coef)
  }
  diag(d_omega)[ord_idx] <- d_var

  attr(loglik, "gradient") <- lav_mml_moments_grad(
    mlist = mlist, mom = mom, d_mom = list(
      mu = colSums(d_mean),
      pi = if (!is.null(mom$pi)) crossprod(d_mean, exo),
      w = d_w, omega = d_omega, tau = d_tau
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
