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

# the density at the (lower and upper) bounds of the intervals, divided by
# their probability
lav_mml_dens <- function(lower, upper, log_prob, link = "probit") {
  pdf <- if (link == "logit") dlogis else dnorm
  inv_prob <- exp(-log_prob)
  idx <- which(log_prob < -600)
  lapply(list(lower = lower, upper = upper), function(bound) {
    dens <- pdf(bound) * inv_prob
    if (length(idx) > 0L) {
      dens[idx] <- exp(pdf(bound[idx], log = TRUE) - log_prob[idx])
    }
    dens
  })
}

# cases with the same values have the same loglikelihood: find the different
# rows of the data of a single group (the patterns: all the variables), and,
# for each ordered variable, the different rows of the values that determine
# its probability (its own value, the numeric variables, and the covariates)
#   - id:    the number of the row, for each case (or for each pattern)
#   - first: the first case (or pattern) of each different row
lav_mml_patterns <- function(y = NULL, exo = NULL, ord_idx = integer(0L)) {
  unique_rows <- function(x) {
    if (ncol(x) == 0L) {
      return(list(id = rep(1L, nrow(x)), first = 1L))
    }
    id <- rep(1L, nrow(x))
    for (j in seq_len(ncol(x))) {
      value <- match(x[, j], unique(x[, j]))
      id <- id + (value - 1) * max(id)
      id <- match(id, unique(id))
    }
    list(id = id, first = which(!duplicated(id)))
  }

  out <- unique_rows(cbind(y, exo))
  y <- y[out$first, , drop = FALSE]
  other <- cbind(
    y[, setdiff(seq_len(ncol(y)), ord_idx), drop = FALSE],
    exo[out$first, , drop = FALSE]
  )
  out$item <- lapply(ord_idx, function(v) {
    unique_rows(cbind(y[, v, drop = FALSE], other))
  })
  out
}

# the casewise marginal loglikelihood for a single group (without the sampling
# weights)
#   - grad = TRUE: the attribute "gradient" has the derivatives of their
#     (weighted) sum, with respect to the elements of the model matrices
#   - scores = TRUE: the attribute "scores" has the derivatives for each case,
#     with respect to the free parameters
lav_model_mml_loglik <- function(lavmodel = NULL, glist = NULL, group = 1L,
                                 lavdata = NULL, lavcache = NULL,
                                 grad = FALSE, scores = FALSE) {
  y <- lavdata@X[[group]]
  exo <- if (lavmodel@conditional.x) lavdata@eXo[[group]]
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
  failed <- rep(-Inf, nrow(y))
  mom <- lav_mml_moments(
    mlist = mlist, lv_dummy_idx = c(
      lavmodel@ov.y.dummy.lv.idx[[group]], lavmodel@ov.x.dummy.lv.idx[[group]]
    ), num_idx = num_idx, ord_idx = ord_idx
  )
  if (is.null(mom) || any(mom$var_ord <= 0) ||
      any(diff(mom$tau)[diff(th_idx) == 0] <= 0)) {
    return(failed)
  }

  # from here on, a 'case' is a pattern: a different row of the data
  pat <- lavcache[[group]]$patterns
  if (length(pat$id) != nrow(y)) {
    pat <- lav_mml_patterns(y = y, exo = exo, ord_idx = ord_idx)
  }
  wt <- lavdata@weights[[group]]
  if (is.null(wt)) {
    wt <- rep(1, nrow(y))
  }
  wt <- as.numeric(rowsum(wt, pat$id))
  y <- y[pat$first, , drop = FALSE]
  if (!is.null(exo)) {
    exo <- exo[pat$first, , drop = FALSE]
  }
  nobs <- nrow(y)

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

  # the thresholds for each different row of an ordered variable
  lower <- upper <- vector("list", length(ord_idx))
  for (j in seq_along(ord_idx)) {
    first <- pat$item[[j]]$first
    y_j <- y[first, ord_idx[j]]
    cuts <- c(-Inf, mom$tau[th_idx == ord_idx[j]], Inf)
    lower[[j]] <- (cuts[y_j] - mean_ord[first, j]) / sd_ord[j]
    upper[[j]] <- (cuts[y_j + 1L] - mean_ord[first, j]) / sd_ord[j]
  }

  # the joint density of the ordered variables and the nodes: use blocks of
  # nodes, to limit the size of the matrices
  block <- ceiling(seq_len(nrow(node)) * (nobs / 5e+05))
  block <- split(seq_len(nrow(node)), block)
  log_joint <- matrix(0, nobs, nrow(node))
  # the gradient needs the probabilities again (store them, if possible).
  # During the optimization ('memo' is an environment): if the last evaluation
  # was for the same parameter values (the objective function), it is reused
  log_prob <- vector("list", length(ord_idx))
  memo <- lavcache[[group]]$memo
  store <- (grad || scores || !is.null(memo)) &&
    sum(lengths(lower)) * as.numeric(nrow(node)) < 1e+07
  known <- !is.null(memo) && identical(memo$mlist, mlist)
  if (known) {
    log_joint <- memo$log_joint
    log_prob <- memo$log_prob
  }
  for (b in if (known) integer(0L) else seq_along(block)) {
    idx <- block[[b]]
    node_b <- node[idx, , drop = FALSE]
    out <- matrix(log_weight[idx], nobs, length(idx), byrow = TRUE)
    for (j in seq_along(ord_idx)) {
      shift <- rep(as.numeric(node_b %*% mom$w[j, ]) / sd_ord[j],
                   each = length(lower[[j]]))
      prob_b <- matrix(
        lav_mml_log_prob(lower[[j]] - shift, upper[[j]] - shift, link = link),
        nrow = length(lower[[j]])
      )
      out <- out + if (nrow(prob_b) == nobs) {
        prob_b
      } else {
        prob_b[pat$item[[j]]$id, , drop = FALSE]
      }
      if (store) {
        log_prob[[j]][[b]] <- prob_b
      }
    }
    log_joint[, idx] <- out
  }
  if (!is.null(memo) && !known) {
    memo$mlist <- mlist
    memo$log_joint <- log_joint
    memo$log_prob <- log_prob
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
  loglik_case <- loglik[pat$id]
  if (!(grad || scores) || !all(is.finite(loglik))) {
    return(loglik_case)
  }

  # gradient: the expected value of the derivatives, given the posterior
  # distribution of the nodes. The derivatives with respect to the means are
  # sums over the cases in each row of 'd_mean' (which have the same values of
  # x and of the numeric variables)
  post <- post / rowSums(post)
  d_mom <- list(
    mu = numeric(ncol(y)),
    pi = if (!is.null(mom$pi)) 0 * mom$pi,
    tau = numeric(length(mom$tau)), coef = 0 * mom$coef, w = 0 * mom$w,
    var_ord = numeric(length(ord_idx)), vy_num = 0 * mom$num_inv
  )
  if (scores) {
    d_case <- lapply(d_mom, function(x) matrix(0, nobs, length(x)))
  }
  if (grad) {
    d_mom$mu[num_idx] <- colSums(wt * res_scaled)
    d_mom$vy_num <- 0.5 *
      (crossprod(res_scaled, wt * res_scaled) - sum(wt) * mom$num_inv)
  }

  # the ordered variables, given the numeric variables
  for (j in seq_along(ord_idx)) {
    v <- ord_idx[j]
    item <- pat$item[[j]]
    y_j <- y[item$first, v]
    # the derivatives for each different row (the sum over the cases), or for
    # each case
    d_lower <- d_upper <- numeric(length(item$first))
    if (scores) {
      c_lower <- c_upper <- numeric(nobs)
    }
    for (b in seq_along(block)) {
      idx <- block[[b]]
      node_b <- node[idx, , drop = FALSE]
      shift <- rep(as.numeric(node_b %*% mom$w[j, ]) / sd_ord[j],
                   each = length(item$first))
      lower_b <- lower[[j]] - shift
      upper_b <- upper[[j]] - shift
      prob_b <- if (store) {
        log_prob[[j]][[b]]
      } else {
        lav_mml_log_prob(lower_b, upper_b, link = link)
      }
      dens <- lav_mml_dens(lower_b, upper_b, prob_b, link = link)
      dens_l <- matrix(dens$lower, length(item$first)) / sd_ord[j]
      dens_u <- matrix(dens$upper, length(item$first)) / sd_ord[j]
      lower_b[!is.finite(lower_b)] <- 0
      upper_b[!is.finite(upper_b)] <- 0
      dens_var <- (dens_l * lower_b - dens_u * upper_b) / (2 * sd_ord[j])
      if (grad) {
        post_b <- wt * post[, idx, drop = FALSE]
        if (length(item$first) < nobs) {
          post_b <- rowsum(post_b, item$id, reorder = FALSE)
        }
        d_lower <- d_lower + rowSums(post_b * dens_l)
        d_upper <- d_upper + rowSums(post_b * dens_u)
        d_mom$w[j, ] <- d_mom$w[j, ] +
          colSums(post_b * (dens_l - dens_u)) %*% node_b
        d_mom$var_ord[j] <- d_mom$var_ord[j] + sum(post_b * dens_var)
      }
      if (scores) {
        post_b <- post[, idx, drop = FALSE]
        post_l <- post_b * dens_l[item$id, , drop = FALSE]
        post_u <- post_b * dens_u[item$id, , drop = FALSE]
        c_lower <- c_lower + rowSums(post_l)
        c_upper <- c_upper + rowSums(post_u)
        w_idx <- j + (seq_len(ncol(mom$w)) - 1L) * nrow(mom$w)
        d_case$w[, w_idx] <- d_case$w[, w_idx] + (post_l - post_u) %*% node_b
        d_case$var_ord[, j] <- d_case$var_ord[, j] +
          rowSums(post_b * dens_var[item$id, , drop = FALSE])
      }
    }

    tau_idx <- which(th_idx == v)
    if (grad) {
      d_mean <- d_lower - d_upper
      d_mom$mu[v] <- sum(d_mean)
      if (!is.null(mom$pi)) {
        d_mom$pi[v, ] <- crossprod(d_mean, exo[item$first, , drop = FALSE])
      }
      d_mom$coef[j, ] <- crossprod(d_mean, res[item$first, , drop = FALSE])
      for (k in seq_along(tau_idx)) {
        d_mom$tau[tau_idx[k]] <- sum(d_upper[y_j == k]) -
          sum(d_lower[y_j == k + 1L])
      }
    }
    if (scores) {
      d_case$mu[, v] <- c_lower - c_upper
      for (k in seq_along(tau_idx)) {
        d_case$tau[, tau_idx[k]] <- c_upper * (y[, v] == k) -
          c_lower * (y[, v] == k + 1L)
      }
    }
  }

  # the numeric variables: their mean has an effect on the mean of the
  # ordered variables
  if (grad) {
    d_mom$mu[num_idx] <- d_mom$mu[num_idx] -
      crossprod(mom$coef, d_mom$mu[ord_idx])
    if (!is.null(mom$pi)) {
      d_mom$pi[num_idx, ] <- crossprod(res_scaled, wt * exo) -
        crossprod(mom$coef, d_mom$pi[ord_idx, , drop = FALSE])
    }
    attr(loglik_case, "gradient") <- lav_mml_moments_grad(
      mlist = mlist, mom = mom, d_mom = d_mom
    )
  }
  if (scores) {
    d_case$mu[, num_idx] <- res_scaled -
      d_case$mu[, ord_idx, drop = FALSE] %*% mom$coef
    # all the products of the columns of a and b (column-major)
    products <- function(a, b) {
      a[, rep(seq_len(ncol(a)), ncol(b)), drop = FALSE] *
        b[, rep(seq_len(ncol(b)), each = ncol(a)), drop = FALSE]
    }
    if (!is.null(mom$pi)) {
      d_case$pi <- products(d_case$mu, exo)
    }
    d_case$coef <- products(d_case$mu[, ord_idx, drop = FALSE], res)
    d_case$vy_num <- 0.5 * (products(res_scaled, res_scaled) -
      matrix(mom$num_inv, nobs, length(num_idx)^2, byrow = TRUE))
    score_matrix <- do.call(cbind, d_case) %*% lav_mml_moments_jacobian(
      lavmodel = lavmodel, glist = glist, group = group, mlist = mlist,
      mom = mom, d_mom = d_mom
    )
    attr(loglik_case, "scores") <- score_matrix[pat$id, , drop = FALSE]
  }
  loglik_case
}

# the jacobian of the elements of d_mom (see lav_mml_moments_grad()) with
# respect to the free parameters
lav_mml_moments_jacobian <- function(lavmodel = NULL, glist = NULL,
                                     group = 1L, mlist = NULL, mom = NULL,
                                     d_mom = NULL) {
  zero <- lapply(d_mom, function(x) 0 * x)
  rows <- lapply(names(zero), function(what) {
    lapply(seq_along(zero[[what]]), function(i) {
      unit <- zero
      unit[[what]][i] <- 1
      lav_mml_free_gradient(
        lavmodel = lavmodel, glist = glist, group = group,
        d_mlist = lav_mml_moments_grad(mlist = mlist, mom = mom, d_mom = unit)
      )
    })
  })
  do.call(rbind, unlist(rows, recursive = FALSE))
}

# from the derivatives with respect to the elements of the model matrices of a
# single group to the derivatives with respect to the free parameters (without
# the simple equality constraints): the sum over all elements with the same
# free parameter (this includes both triangles of the symmetric matrices)
lav_mml_free_gradient <- function(lavmodel = NULL, glist = NULL, group = 1L,
                                  d_mlist = NULL) {
  if (lavmodel@ceq.simple.only) {
    x_idx <- lavmodel@x.unco.idx
    dx <- numeric(lavmodel@nx.unco)
  } else {
    x_idx <- lavmodel@x.free.idx
    dx <- numeric(lavmodel@nx.free)
  }
  for (mm in 1:lavmodel@nmat[group] + sum(lavmodel@nmat[seq_len(group - 1L)])) {
    d_mm <- d_mlist[[names(glist)[mm]]]
    m_idx <- lavmodel@m.free.idx[[mm]]
    if (is.null(d_mm) || length(m_idx) == 0L) next
    d_x <- rowsum(d_mm[m_idx], x_idx[[mm]])
    idx <- as.integer(rownames(d_x))
    dx[idx] <- dx[idx] + as.numeric(d_x)
  }
  dx
}

# the marginal loglikelihood of a single group: the (weighted) sum of the
# casewise loglikelihoods
lav_mml_sum <- function(loglik = NULL, lavdata = NULL, group = 1L) {
  wt <- lavdata@weights[[group]]
  if (is.null(wt)) {
    return(sum(loglik))
  }
  # (a case with a zero weight is ignored, whatever its loglikelihood)
  sum((wt * loglik)[wt > 0])
}

# the (total) first-order information of a single group: the outer product of
# the casewise scores, or (as for estimator = "ML") of their sums within the
# clusters
lav_mml_info_firstorder <- function(lavmodel = NULL, group = 1L,
                                    lavdata = NULL, lavcache = NULL,
                                    lavoptions = NULL) {
  loglik <- lav_model_mml_loglik(
    lavmodel = lavmodel, glist = lavmodel@GLIST, group = group,
    lavdata = lavdata, lavcache = lavcache, scores = TRUE
  )
  sc <- attr(loglik, "scores")
  if (is.null(sc)) {
    lav_msg_stop(gettext(
      "The marginal likelihood is zero for the current parameter values."))
  }
  wt <- lavdata@weights[[group]]
  if (length(lavdata@cluster) > 0L) {
    if (!is.null(wt)) {
      sc <- wt * sc
    }
    sc <- rowsum(sc, lavdata@Lp[[group]]$cluster.idx[[2]], reorder = FALSE)
    if (nrow(sc) < 2L) {
      lav_msg_stop(gettext(
        "Cluster-robust standard errors need at least two clusters in each
         group."))
    }
    # lower bias if the number of clusters is small
    return(crossprod(sc) * nrow(sc) / (nrow(sc) - 1))
  }
  if (is.null(wt)) {
    return(crossprod(sc))
  }
  lav_samp_wt_crossprod(sc, wt, lavoptions$sampling.weights.type)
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
# zero for these values if it is always zero; the free parameters 'fixed_idx'
# keep their values
lav_mml_not_available <- function(lavmodel = NULL, lavdata = NULL,
                                  fixed_idx = integer(0L)) {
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
    keep <- !lavmodel@x.free.idx[[mm]] %in% fixed_idx
    m_idx <- m_idx[keep]
    glist[[mm]][m_idx] <- value[lavmodel@x.free.idx[[mm]][keep]]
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

# modindices(): the parameters that are added to the model one by one
# (user = 10L in the parameter table of the extended model): for which of them
# is the marginal likelihood not available? (a logical value for each row of
# the parameter table)
lav_mml_bad_candidates <- function(object = NULL) {
  partable <- object@ParTable
  extra_idx <- partable$free[partable$user == 10L & partable$free > 0L]
  vapply(seq_along(partable$lhs), function(i) {
    partable$free[i] %in% extra_idx && !is.null(lav_mml_not_available(
      lavmodel = object@Model, lavdata = object@Data,
      fixed_idx = setdiff(extra_idx, partable$free[i])
    ))
  }, logical(1L))
}
