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
# standard normal variables, see lav_mml_moments(). Only the diagonal elements
# of omega are used: the residuals are assumed to be independent.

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
    w = w, omega = vy - tcrossprod(w), tau = as.numeric(mlist$tau),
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
  var_num <- diag(mom$omega)[num_idx]

  # the ordered variables
  w_ord <- mom$w[ord_idx, , drop = FALSE]
  mean_ord <- mean_y[, ord_idx, drop = FALSE]
  var_ord <- diag(mom$omega)[ord_idx]
  if (any(var_num <= 0) || any(var_ord <= 0)) {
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
  res_scaled <- res / rep(var_num, each = nobs)
  quad <- 0.5 * rowSums(res_scaled * res)
  log_joint <- matrix(0, nobs, nrow(node))
  # the gradient needs the probabilities again (store them, if possible)
  log_prob <- vector("list", length(ord_idx))
  store <- grad && length(log_joint) * length(ord_idx) < 1e+07
  for (b in seq_along(block)) {
    idx <- block[[b]]
    node_b <- node[idx, , drop = FALSE]
    shift_num <- tcrossprod(node_b, w_num)
    # -0.5 (res - shift)^2 / var_num
    out <- tcrossprod(res_scaled, shift_num) - quad
    out <- out + rep(log_weight[idx] - 0.5 * (
      as.numeric(shift_num^2 %*% (1 / var_num)) + sum(log(2 * pi * var_num))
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
  d_mean <- matrix(0, nobs, ncol(y))
  d_mean[, num_idx] <- (res - tcrossprod(node_mean, w_num)) /
    rep(var_num, each = nobs)
  res_node <- crossprod(res, node_mean)
  w_cross <- w_num %*% node_cross
  d_w <- 0 * mom$w
  d_w[num_idx, ] <- (res_node - w_cross) / var_num
  res_cross <- colSums(res^2) - 2 * rowSums(res_node * w_num) +
    rowSums(w_cross * w_num)
  d_omega <- numeric(ncol(y))
  d_omega[num_idx] <- 0.5 * (res_cross / var_num - nobs) / var_num

  # the ordered variables
  d_tau <- numeric(length(mom$tau))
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
      d_omega[v] <- d_omega[v] +
        sum(dens_l * lower_b - dens_u * upper_b) / (2 * sd_ord[j])
    }
    d_mean[, v] <- d_lower - d_upper
    for (k in which(th_idx == v)) {
      cat_k <- k - match(v, th_idx) + 1L
      d_tau[k] <- sum(d_upper[y[, v] == cat_k]) -
        sum(d_lower[y[, v] == cat_k + 1L])
    }
  }

  attr(loglik, "gradient") <- lav_mml_moments_grad(
    mlist = mlist, mom = mom, d_mom = list(
      mu = colSums(d_mean),
      pi = if (!is.null(mom$pi)) crossprod(d_mean, exo),
      w = d_w, omega = diag(d_omega, nrow = ncol(y)), tau = d_tau
    )
  )
  loglik
}

# stop if the marginal likelihood of this model is not available
lav_mml_check <- function(lavmodel = NULL, lavpartable = NULL,
                          lavdata = NULL) {
  # observed dependent variables: only the indicators of the latent variables,
  # and only if they do not have an effect on other variables
  ov_ind <- lavpartable$rhs[lavpartable$op == "=~"]
  for (g in seq_len(lavdata@ngroups)) {
    beta_mm <- which(names(lavmodel@GLIST) == "beta" &
      rep(seq_along(lavmodel@nmat), lavmodel@nmat) == g)
    lv_idx <- lavmodel@ov.y.dummy.lv.idx[[g]]
    has_effect <- vapply(lv_idx, function(j) {
      free_idx <- lavmodel@m.free.idx[[beta_mm]]
      any(lavmodel@GLIST[[beta_mm]][, j] != 0) ||
        any(col(lavmodel@GLIST[[beta_mm]])[free_idx] == j)
    }, logical(1L))
    ov_dummy <- lavdata@ov.names[[g]][lavmodel@ov.y.dummy.ov.idx[[g]]]
    bad <- c(
      ov_dummy[has_effect | !ov_dummy %in% ov_ind],
      lavdata@ov.names[[g]][lavmodel@ov.x.dummy.ov.idx[[g]]]
    )
    if (length(bad) > 0L) {
      lav_msg_stop(gettextf(
        "The marginal likelihood (estimator = %1$s) is not available if the
        structural model contains observed variables, except for covariates (if
        conditional_x = TRUE) and direct effects on the indicators: %2$s.",
        dQuote("MML"), lav_msg_view(bad, "none")))
    }
  }

  invisible(NULL)
}
