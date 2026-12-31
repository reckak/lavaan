# factor scores for two-level models (continuous data), see
# lav_predict_eta_normal()
#
# The scores of one level are based on the components of the observed variables
# of this level (their within or between part). They are not observed, but given
# all the observed values of the cluster, they have a normal distribution, with
# known mean (lav_predict_2l_ycomp()) and covariance matrix P
# (lav_predict_2l_post_cov()). P depends on the size of the cluster, and on the
# missing values.
#
# - EBM: applying the usual (single-level) coefficients to these posterior means
#   gives the exact posterior means of the latent variables
# - ML: the latent variables that are scored (level = 2: those of this cluster;
#   level = 1: those of this case) are unknown constants, and everything else
#   is random, given the covariates: the ML scores are the generalized least
#   squares estimates, based on all the observed values of the cluster, see
#   lav_predict_2l_ml()

# the scores for one group and one level
#
# y: the data of this group
# m: a list with the model-implied moments of this block: 'sigma', 'sigma_inv',
#    'veta', 'eeta', 'ey', and the loadings: 'lambda' and 'lambda_cov' (see
#    lav_predict_ov_y()), 'lambda_star' and 'fixes' (see
#    lav_predict_collapse()). All the latent variables, including the dummies
# lavmodel: all the exogenous covariates are dummy ov.x's, see
#    lav_predict_exo_dummies()
#
# returns a list with
# - fs: the scores, one row per case (level = 1) or cluster (level = 2)
# - fsm: the coefficients for the posterior means (EBM only)
# - var, cov: a list with the (marginal) covariance matrices of the scores, and
#   a list with their covariances with the true values (in the columns)
# - idx: for every row of fs, the index of its matrices in these lists
# - empty_lv: transform = TRUE: the latent variables without indicators
lav_predict_2l_group <- function(lavmodel = NULL, lavdata = NULL,
                                 lavimplied = NULL, y = NULL, g = 1L,
                                 level = 1L, m = NULL, bartlett = FALSE,
                                 transform = FALSE, moments = FALSE) {
  if (!level %in% 1:2) {
    lav_msg_stop(gettext("only 2 levels are supported"))
  }
  b <- lav_predict_block_idx(lavdata, g, level)
  lp <- lavdata@Lp[[g]]
  missing_flag <- lavdata@missing %in% c("ml", "ml.x")
  group_idx <- (g - 1L) * lavdata@nlevels + seq_len(lavdata@nlevels)
  implied <- lapply(lavimplied, function(x) x[group_idx])
  y_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[b]]
  y_ov_idx <- lavmodel@ov.y.dummy.ov.idx[[b]]
  x_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[b]]
  x_ov_idx <- lavmodel@ov.x.dummy.ov.idx[[b]]

  if (ncol(m$veta) == 0L) {
    nrows <- if (level == 1L) nrow(y) else lp$nclusters[[2]]
    return(list(
      fs = matrix(0, nrows, 0L), fsm = NULL, var = list(matrix(0, 0L, 0L)),
      cov = list(matrix(0, 0L, 0L)), idx = rep(1L, nrows),
      empty_lv = integer(0L), partial = 0L
    ))
  }

  comp <- lav_predict_2l_ycomp(
    y = y, lp = lp, mp = lavdata@Mp[[g]], implied = implied, level = level,
    missing_flag = missing_flag
  )
  if (bartlett || transform || moments) {
    post <- lav_predict_2l_post_cov(
      lp = lp, implied = implied, level = level, missing_flag = missing_flag,
      y1 = y, y2 = comp$y2, mp = lavdata@Mp[[g]]
    )
  }
  yc <- t(t(comp$y) - m$ey)

  if (bartlett) {
    out <- lav_predict_2l_ml(
      lavmodel = lavmodel, lavdata = lavdata, implied = implied, y = y, yc = yc,
      g = g, level = level, m = m, post = post
    )
  } else {
    fsm <- m$veta %*% t(m$lambda) %*% m$sigma_inv
    out <- list(fs = t(fsm %*% t(yc)) + rep(m$eeta, each = nrow(yc)),
                fsm = fsm)
    if (transform || moments) {
      # if P is the posterior covariance matrix, the covariance matrix of the
      # posterior means is Sigma - P
      fsm_reg <- m$veta %*% t(m$lambda_cov) %*% m$sigma_inv
      s_fsm <- lapply(post$cov, function(p) (m$sigma - p) %*% t(fsm))
      out$var <- lapply(s_fsm, function(x) fsm %*% x)
      out$cov <- lapply(s_fsm, function(x) t(fsm_reg %*% x))
      out$idx <- post$idx
    }
  }

  out$empty_lv <- integer(0L)
  if (transform) {
    out <- lav_predict_2l_transform(
      out = out, eeta = m$eeta, veta = m$veta, lambda = m$lambda,
      y_lv_idx = y_lv_idx, bartlett = bartlett,
      given_x = lav_predict_2l_lv_x(
        lavmodel = lavmodel, lavdata = lavdata, implied = implied, y = y,
        yc = yc, g = g, level = level, m = m
      )
    )
  }

  # the dummy latent variables are observed variables
  out$fs[, y_lv_idx] <- comp$y[, y_ov_idx, drop = FALSE]
  out$fs[, x_lv_idx] <- comp$y[, x_ov_idx, drop = FALSE]

  out
}

# the posterior means of the within (level = 1) or between (level = 2)
# components of the observed variables, given all the data: a matrix ('y') with
# the variables in the order of this level. Also returns the cluster means
# ('y2')
lav_predict_2l_ycomp <- function(y = NULL, lp = NULL, mp = NULL,
                                 implied = NULL, level = 1L,
                                 missing_flag = FALSE) {
  # cluster means (Y2); recompute from the data (rather than the
  # sample statistics) so that the same code path handles newdata,
  # where the cluster structure comes from lavdata (= the newdata
  # object; see lav_predict_internal)
  if (!is.null(lp$unit_weights) && length(lp$unit_weights) == nrow(y)) {
    # level-1 sampling weights: weighted cluster means
    y2 <- rowsum.default(y * lp$unit_weights,
      group = lp$cluster.idx[[2]], reorder = FALSE, na.rm = FALSE
    ) / lp$cluster_size_eff
  } else {
    y2 <- rowsum.default(y,
      group = lp$cluster.idx[[2]], reorder = FALSE, na.rm = FALSE
    ) / lp$cluster.size[[2]]
  }

  # random effects (=random intercepts or cluster means)
  if (missing_flag) {
    # missing data: use the posterior means from the E-step,
    # conditioning on ALL the observed data (new in 0.7-1); the
    # missing values are replaced by their posterior means, so
    # that the (linear) factor score computation yields the
    # exact posterior means E(eta | all observed data)
    mb_j <- lav_mvn_cl_mi_estep_ranef(
      y1 = y, y2 = y2, lp = lp, mp = mp,
      mu_w = implied$mean[[1]], sigma_w = implied$cov[[1]],
      mu_b = implied$mean[[2]], sigma_b = implied$cov[[2]],
      se = FALSE, impute = TRUE
    )
  } else {
    out <- lav_mvn_cl_implied22l(lp = lp, implied = implied)
    mb_j <- lav_mvn_cl_em_estep_ranef(
      ylp = list(list(), list(Y2 = y2)), lp = lp,
      sigma_w = out$sigma_w, sigma_b = out$sigma_b,
      sigma_zz = out$sigma_zz, sigma_yz = out$sigma_yz,
      mu_z = out$mu_z, mu_w = out$mu_w, mu_b = out$mu_b,
      se = FALSE
    )
  }

  # for the variables at both levels, the random effects are on the scale
  # of the total means (within + between), but we need the between part
  # only. The within means are not zero if there are within covariates
  # with a non-zero mean
  ov_idx <- lp$ov.idx
  both_idx <- which(ov_idx[[1]] %in% ov_idx[[2]])
  mb_j[, both_idx] <- mb_j[, both_idx, drop = FALSE] -
    rep(implied$mean[[1]][both_idx], each = nrow(mb_j))

  if (level == 1L) {
    y_w <- y[, ov_idx[[1]], drop = FALSE]
    # with missing = "ml": use the (posterior-mean) completed data
    if (!is.null(attr(mb_j, "y1w.imputed"))) {
      y_w <- attr(mb_j, "y1w.imputed")
    }
    out <- y_w - mb_j[lp$cluster.idx[[2]], , drop = FALSE]
  } else {
    y_b <- matrix(0, nrow = nrow(mb_j), ncol = ncol(y))
    y_b[, ov_idx[[1]]] <- mb_j
    between_idx <- lp$between.idx[[2]]
    if (length(between_idx) > 0L) {
      y_b[, between_idx] <- y[!duplicated(lp$cluster.idx[[2]]), between_idx]
      # with missing = "ml": use the (posterior-mean) completed
      # between-only variables
      if (!is.null(attr(mb_j, "z.imputed"))) {
        y_b[, between_idx] <- attr(mb_j, "z.imputed")
      }
    }
    out <- y_b[, ov_idx[[2]], drop = FALSE]
  }

  list(y = out, y2 = y2)
}

# the ML (Bartlett) scores of one group and level
#
# Given the covariates, let 'Sigma', 'V' and 'C' be the covariance matrices of
# the components of the observed variables of this level, of the latent
# variables, and between them, and let P be the posterior covariance matrix of
# these components (given all the observed values of the cluster). The posterior
# means of the components have covariance matrix S = Sigma - P. If Z contains
# the loadings of the latent variables that are scored, the information about
# them (in all the observed values) is
#
#   M = Z' Omega Z,  with Omega = Sigma^-1 S Sigma^-1
#
# and M^-1 Z' Sigma^-1 are the coefficients for the (centered) posterior means.
# If the components are observed, S = Sigma, and these are the usual (single
# level) coefficients (Z' Sigma^-1 Z)^-1 Z' Sigma^-1
#
# If a covariate of the case (level = 1) or the cluster (level = 2) itself is
# missing: it is random, but its relation with the latent variables that are
# scored is not used, see lav_predict_2l_x_missing() (as for single-level
# models, see lav_predict_ml_fsc())
#
# arguments: see lav_predict_2l_group(). yc: the centered posterior means of the
# components, post: the result of lav_predict_2l_post_cov()
lav_predict_2l_ml <- function(lavmodel = NULL, lavdata = NULL, implied = NULL,
                              y = NULL, yc = NULL, g = 1L, level = 1L,
                              m = NULL, post = NULL) {
  b <- lav_predict_block_idx(lavdata, g, level)
  lp <- lavdata@Lp[[g]]
  y_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[b]]
  dummy_lv_idx <- c(y_lv_idx, lavmodel@ov.x.dummy.lv.idx[[b]])
  dummy_ov_idx <- c(lavmodel@ov.y.dummy.ov.idx[[b]],
                    lavmodel@ov.x.dummy.ov.idx[[b]])
  nvar <- nrow(m$lambda)
  nlv <- ncol(m$lambda)

  # the covariates
  x <- lav_predict_2l_x_idx(lavmodel = lavmodel, lavdata = lavdata, g = g,
                            level = level)
  x_post <- lav_predict_2l_x_post(
    y = y, yc = yc, ey = m$ey, x = x, lp = lp, implied = implied, level = level
  )

  # the moments, and the latent variables that are scored together
  mom <- lav_predict_ml_moments(
    lavmodel = lavmodel, b = b, sigma = m$sigma, veta = m$veta,
    lambda = m$lambda, cut_lv_idx = x$cut_lv_idx
  )
  true <- mom$true
  model <- mom$model
  cut_flag <- length(x$cut_lv_idx) > 0L
  layers <- lav_predict_ml_layers(
    lavmodel = lavmodel, b = b, lambda = m$lambda, lambda_star = m$lambda_star,
    fixes = m$fixes
  )

  # which variables have an observed value?
  obs <- !is.na(y[, lp$ov.idx[[level]], drop = FALSE])
  if (level == 2L) {
    obs <- rowsum.default(obs + 0, group = lp$cluster.idx[[2]],
                          reorder = FALSE) > 0
  }

  # units with the same matrices, and the same missing covariates
  x_miss <- !obs[, x$ov_idx, drop = FALSE]
  id <- (post$idx - 1) * length(x_post$cov) + x_post$idx
  id <- lav_predict_row_id(cbind(id, x_miss))
  units <- split(seq_along(id), match(id, unique(id)))
  given_x <- vector("list", length(x_post$cov))

  # Omega, and the matrix before the posterior means; if the moments that are
  # used to compute the scores are not the true ones, Sigma is replaced by
  # Sigma + delta (the information in the data does not change)
  weights <- function(gx, omega, delta) {
    if (is.null(delta)) {
      return(list(omega = omega, pre = gx$sigma_inv))
    }
    tmp <- solve(diag(nrow(omega)) + omega %*% delta)
    list(omega = tmp %*% omega, pre = tmp %*% gx$sigma_inv)
  }

  fs <- matrix(as.numeric(NA), nrow(yc), nlv)
  var_list <- cov_list <- vector("list", length(units))
  idx <- integer(nrow(yc))
  for (u in seq_along(units)) {
    rows <- units[[u]]
    idx[rows] <- u
    k <- x_post$idx[rows[1L]]
    if (is.null(given_x[[k]])) {
      given_x[[k]] <- lav_predict_2l_given_x(
        true = true, model = model, x_idx = x$ov_idx, x_cov = x_post$cov[[k]],
        cut_flag = cut_flag
      )
    }
    gx <- given_x[[k]]
    keep <- gx$keep
    s <- gx$sigma - post$cov[[post$idx[rows[1L]]]][keep, keep, drop = FALSE]
    omega <- gx$sigma_inv %*% s %*% gx$sigma_inv
    wt <- weights(gx, omega, gx$delta)

    # the coefficients
    fsc <- matrix(as.numeric(NA), nlv, length(keep))
    obs_u <- obs[rows[1L], ]
    for (l in seq_along(layers)) {
      layer <- layers[[l]]
      ind <- abs(layer$lambda[obs_u, layer$tcols, drop = FALSE]) > layer$tol
      # (without any observed indicator: NA)
      ok <- colSums(ind) > 0
      tcols <- layer$tcols[ok]
      cols <- intersect(layer$cols, tcols)
      if (length(cols) == 0L) next
      gx_l <- gx
      wt_l <- wt
      if (any(x_miss[rows[1L], ])) {
        # (the moments depend on the latent variables that are scored)
        gx_l <- lav_predict_2l_given_x(
          true = true, model = lav_predict_2l_x_missing(
            mom = model, lambda = layer$lambda[, tcols, drop = FALSE],
            tcols = tcols, x_idx = x$ov_idx, miss = x_miss[rows[1L], ]
          ), x_idx = x$ov_idx, x_cov = x_post$cov[[k]], cut_flag = TRUE
        )
        wt_l <- weights(gx, omega, gx_l$delta)
      }
      z <- layer$lambda[keep, tcols, drop = FALSE]
      if (gx$unknown_x) {
        z <- z + lav_predict_2l_x_loadings(z, gx = gx_l, tcols = tcols)
      }
      tmp <- lav_predict_2l_solve_info(t(z) %*% wt_l$omega %*% z) %*% t(z) %*%
        wt_l$pre
      fsc[cols, ] <- tmp[match(cols, tcols), , drop = FALSE]
    }
    # dummies: the component itself
    fsc[dummy_lv_idx, ] <- 0
    pos <- match(dummy_ov_idx, keep)
    fsc[cbind(dummy_lv_idx, pos)[!is.na(pos), , drop = FALSE]] <- 1

    x_dev <- x_post$dev[rows, , drop = FALSE]
    y_dev <- yc[rows, keep, drop = FALSE] - x_dev %*% t(gx$y_slopes)
    fs[rows, ] <- rep(m$eeta, each = length(rows)) +
      x_dev %*% t(gx$lv_slopes) + y_dev %*% t(fsc)

    # including the variance of the conditional means E(eta | x)
    var_x <- m$veta - gx$veta
    var_list[[u]] <- fsc %*% s %*% t(fsc) + var_x
    cov_list[[u]] <- fsc %*% s %*% gx$sigma_inv %*% gx$cov + var_x
  }

  list(fs = fs, var = var_list, cov = cov_list, idx = idx)
}

# ML scores: the (observed) variables that are treated as covariates. Returns
# - ov_idx: their position among the variables of this level
# - data_idx: their columns in the data, including the covariates that only
#   belong to the other level: the components of a covariate that is part of
#   both levels depend on them
# - cut_lv_idx: the other observed dependent variables with an effect on a
#   latent variable
#
# An observed dependent variable may have an effect on a latent variable. This
# effect tells us how the latent variable is distributed, and it is not used
# for the ML scores (as for single-level models, see lav_predict_ov_y()). If it
# does not depend on a latent variable itself, this is equivalent to treating it
# as a covariate. This also works if only its sum over the levels is observed
lav_predict_2l_x_idx <- function(lavmodel = NULL, lavdata = NULL, g = 1L,
                                 level = 1L) {
  b <- lav_predict_block_idx(lavdata, g, level)
  y_effect <- lav_predict_ml_y_effect(lavmodel = lavmodel, b = b)
  ov_idx <- c(lavmodel@ov.x.dummy.ov.idx[[b]], y_effect$ov_idx)

  lp <- lavdata@Lp[[g]]
  other <- 3L - level
  b2 <- lav_predict_block_idx(lavdata, g, other)
  other_idx <- lp$ov.idx[[other]][lavmodel@ov.x.dummy.ov.idx[[b2]]]
  list(
    ov_idx = ov_idx,
    data_idx = c(lp$ov.idx[[level]][ov_idx],
                 setdiff(other_idx, lp$ov.idx[[level]])),
    cut_lv_idx = y_effect$cut_lv_idx
  )
}

# path[i, j] = TRUE: latent variable j has a direct or indirect effect on
# latent variable i
lav_predict_lv_paths <- function(beta = NULL) {
  path <- beta != 0
  path[is.na(path)] <- FALSE
  for (k in seq_len(ncol(path))) {
    path <- path | outer(path[, k], path[k, ])
  }
  path
}

# the posterior distribution of the components of the covariates, given the data
# of the covariates only: the means (in deviation from the model-implied means,
# one row per case or cluster), the distinct covariance matrices, and for every
# row, the index of its matrix
#
# The covariance matrices are zero, unless a covariate is part of both levels,
# or has missing values
lav_predict_2l_x_post <- function(y = NULL, yc = NULL, ey = NULL, x = NULL,
                                  lp = NULL, implied = NULL, level = 1L) {
  nx <- length(x$ov_idx)
  both_flag <- any(lp$ov.idx[[level]][x$ov_idx] %in% lp$both.idx[[2]])
  if (nx == 0L || (!both_flag && !anyNA(y[, x$data_idx]))) {
    return(list(dev = yc[, x$ov_idx, drop = FALSE],
                cov = list(matrix(0, nx, nx)), idx = rep(1L, nrow(yc))))
  }

  # as if all the other variables are missing
  y[, -x$data_idx] <- as.numeric(NA)
  mp <- lav_data_mi_patterns(y, lp = lp)
  comp <- lav_predict_2l_ycomp(
    y = y, lp = lp, mp = mp, implied = implied, level = level,
    missing_flag = TRUE
  )
  post <- lav_predict_2l_post_cov(
    lp = lp, implied = implied, level = level, missing_flag = TRUE,
    y1 = y, y2 = comp$y2, mp = mp
  )
  if (!anyNA(y[, x$data_idx])) {
    # the matrices only depend on the size of the cluster
    size <- lav_cl_wt_counts(lp)$cluster_size
    if (level == 1L) {
      size <- size[lp$cluster.idx[[2]]]
    }
    first <- which(!duplicated(size))
    post$cov <- post$cov[post$idx[first]]
    post$idx <- match(size, size[first])
  }
  list(
    dev = t(t(comp$y[, x$ov_idx, drop = FALSE]) - ey[x$ov_idx]),
    cov = lapply(post$cov, function(v) {
      v[x$ov_idx, x$ov_idx, drop = FALSE]
    }),
    idx = post$idx
  )
}

# ML scores: the moments given the covariates, if 'x_cov' is the posterior
# covariance matrix of their components (see lav_predict_2l_x_post())
#
# true: the model-implied moments, model: the moments that are used to compute
# the scores (these are different if cut_flag = TRUE). Returns
# - keep: the variables that are not known, given the covariates
# - sigma, veta, cov: the moments of these variables and the latent variables
# - delta: sigma (model) minus sigma (true)
# - y_slopes, lv_slopes: the regression coefficients of these variables, and of
#   the latent variables, on (the components of) the covariates
# - unknown_x: TRUE if the components of (some of) the covariates are not known,
#   and in that case x_part, see lav_predict_2l_x_loadings()
lav_predict_2l_given_x <- function(true = NULL, model = NULL, x_idx = NULL,
                                   x_cov = NULL, cut_flag = FALSE) {
  nvar <- nrow(true$sigma)
  sigma_x <- true$sigma[x_idx, x_idx, drop = FALSE]
  if (length(x_idx) > 0L) {
    sigma_x_inv <- lav_predict_2l_solve(sigma_x)
  } else {
    sigma_x_inv <- sigma_x
  }
  known <- x_idx[diag(x_cov) <= 1e-12 * diag(sigma_x)]
  keep <- setdiff(seq_len(nvar), known)
  # (Var(E(x | data)), between the inverses)
  b <- sigma_x_inv %*% (sigma_x - x_cov) %*% sigma_x_inv
  condition <- function(mom) {
    y_x <- mom$sigma[keep, x_idx, drop = FALSE]
    x_lv <- mom$cov[x_idx, , drop = FALSE]
    list(
      sigma = mom$sigma[keep, keep, drop = FALSE] - y_x %*% b %*% t(y_x),
      cov = mom$cov[keep, , drop = FALSE] - y_x %*% b %*% x_lv,
      veta = mom$veta - t(x_lv) %*% b %*% x_lv
    )
  }

  out <- condition(true)
  out$keep <- keep
  out$sigma_inv <- lav_predict_2l_solve(out$sigma)
  out$y_slopes <- true$sigma[keep, x_idx, drop = FALSE] %*% sigma_x_inv
  out$lv_slopes <- t(true$cov[x_idx, , drop = FALSE]) %*% sigma_x_inv

  given_x <- out
  if (cut_flag) {
    given_x <- condition(model)
    out$delta <- given_x$sigma - out$sigma
  }
  out$unknown_x <- any(x_cov != 0)
  if (out$unknown_x) {
    out$x_part <- list(
      sigma = model$sigma[keep, x_idx, drop = FALSE],
      cov = model$cov[x_idx, , drop = FALSE], sigma_x_inv = sigma_x_inv,
      x_cov = x_cov, veta = given_x$veta
    )
  }

  out
}

# ML scores: the moments that are used to compute the scores if some of the
# covariates of the case (or the cluster) itself are missing ('miss'). They are
# random, with their own distribution (given the other covariates), but they are
# not related to the latent variables that are scored ('tcols', with loadings
# 'lambda') otherwise: only their direct effects on the observed variables are
# used. mom: see lav_predict_ml_moments()
lav_predict_2l_x_missing <- function(mom = NULL, lambda = NULL, tcols = NULL,
                                     x_idx = NULL, miss = NULL) {
  sigma_x <- mom$sigma[x_idx, x_idx, drop = FALSE]
  x_lv <- mom$cov[x_idx, tcols, drop = FALSE]
  # the observed variables are: lambda eta + direct x + residuals
  direct <- (mom$sigma[, x_idx, drop = FALSE] - lambda %*% t(x_lv)) %*%
    lav_predict_2l_solve(sigma_x)
  # the change of the covariances of x and eta
  change <- matrix(0, length(x_idx), length(tcols))
  change[miss, ] <- -x_lv[miss, , drop = FALSE]
  if (!all(miss)) {
    change[miss, ] <- change[miss, , drop = FALSE] +
      sigma_x[miss, !miss, drop = FALSE] %*%
      lav_predict_2l_solve(sigma_x[!miss, !miss, drop = FALSE]) %*%
      x_lv[!miss, , drop = FALSE]
  }
  tmp <- direct %*% change %*% t(lambda)
  mom$sigma <- mom$sigma + tmp + t(tmp)
  mom$cov[, tcols] <- mom$cov[, tcols, drop = FALSE] + direct %*% change
  mom
}

# if the components of the covariates are not known, they are related to the
# latent variables that are scored, also given the data of the covariates. If
# 'lambda' contains the loadings of these latent variables ('tcols'): the
# effects of these latent variables through (the expected values of) these
# components
lav_predict_2l_x_loadings <- function(lambda = NULL, gx = NULL, tcols = NULL) {
  x <- gx$x_part
  x_lv <- x$cov[, tcols, drop = FALSE]
  direct <- (x$sigma - lambda %*% t(x_lv)) %*% x$sigma_x_inv
  direct %*% x$x_cov %*% x$sigma_x_inv %*% x_lv %*%
    lav_predict_2l_solve(x$veta[tcols, tcols, drop = FALSE])
}

# the inverse of a covariance matrix. If it is singular up to rounding errors
# (for example, if the residual variances of the between level are zero): a
# generalized inverse
lav_predict_2l_solve <- function(x = NULL) {
  sd1 <- sqrt(pmax(diag(x), 0))
  sd1[sd1 == 0] <- 1
  x <- x / tcrossprod(sd1)
  if (rcond(x) > 1e-13) {
    out <- solve(x)
  } else {
    eig <- eigen(x, symmetric = TRUE)
    keep <- which(eig$values > 1e-13 * max(eig$values, 0))
    vec <- eig$vectors[, keep, drop = FALSE]
    out <- vec %*% (t(vec) / eig$values[keep])
  }
  unname(out / tcrossprod(sd1))
}

# the inverse of the information matrix of the ML scores. If it is singular (two
# latent variables can not be distinguished): the pseudo-inverse, as for
# single-level models, see lav_predict_solve()
lav_predict_2l_solve_info <- function(x = NULL) {
  sd1 <- sqrt(pmax(diag(x), 0))
  if (all(sd1 > 0) && rcond(x / tcrossprod(sd1)) > 1e-10) {
    solve(x, tol = 0) # (the scales may be very different)
  } else {
    MASS::ginv(x)
  }
}

# the distribution of the latent variables, given the data of the exogenous
# covariates only. Returns
# - x_lv_idx: the dummies of the covariates of this level
# - dev: the conditional means (minus the model-implied means), one row per case
#   or cluster
# - var: the distinct covariance matrices of these conditional means, and
# - idx: for every row of 'dev', the index of its matrix
lav_predict_2l_lv_x <- function(lavmodel = NULL, lavdata = NULL, implied = NULL,
                                y = NULL, yc = NULL, g = 1L, level = 1L,
                                m = NULL) {
  b <- lav_predict_block_idx(lavdata, g, level)
  lp <- lavdata@Lp[[g]]
  x_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[b]]
  x <- list(ov_idx = lavmodel@ov.x.dummy.ov.idx[[b]])
  if (length(x_lv_idx) == 0L) {
    nlv <- ncol(m$veta)
    return(list(x_lv_idx = x_lv_idx, dev = matrix(0, nrow(yc), nlv),
                var = list(matrix(0, nlv, nlv)), idx = rep(1L, nrow(yc))))
  }
  tmp <- lav_predict_2l_x_idx(lavmodel = lavmodel, lavdata = lavdata, g = g,
                              level = level)
  x$data_idx <- setdiff(
    tmp$data_idx, lp$ov.idx[[level]][setdiff(tmp$ov_idx, x$ov_idx)]
  )
  x_post <- lav_predict_2l_x_post(
    y = y, yc = yc, ey = m$ey, x = x, lp = lp, implied = implied, level = level
  )
  sigma_x <- m$veta[x_lv_idx, x_lv_idx, drop = FALSE]
  slopes <- m$veta[, x_lv_idx, drop = FALSE] %*% lav_predict_2l_solve(sigma_x)
  list(
    x_lv_idx = x_lv_idx, dev = x_post$dev %*% t(slopes),
    var = lapply(x_post$cov, function(v) {
      slopes %*% (sigma_x - v) %*% t(slopes)
    }),
    idx = x_post$idx
  )
}

# transform = TRUE: the scores have the model-implied covariance matrix 'veta'
# for every cluster size and missing-data pattern, and the model-implied
# covariances with the covariates: as for single-level models, only the part of
# the scores that does not depend on the covariates is transformed, see
# lav_predict_transform_fsc()
#
# out: a list with the (untransformed) scores and their covariance matrices, see
# lav_predict_2l_group(). given_x: see lav_predict_2l_lv_x(). The factors
# without indicators are the conditional means given the other (transformed)
# scores, see lav_predict_tmat_empty()
lav_predict_2l_transform <- function(out = NULL, eeta = NULL, veta = NULL,
                                     lambda = NULL, y_lv_idx = NULL,
                                     bartlett = FALSE, given_x = NULL) {
  nlv <- ncol(veta)
  x_lv_idx <- given_x$x_lv_idx
  empty_flag <- colSums(lambda != 0) == 0
  out$empty_lv <- setdiff(which(empty_flag), c(y_lv_idx, x_lv_idx))
  x_dev <- given_x$dev
  dev <- out$fs - rep(eeta, each = nrow(out$fs)) - x_dev
  out$fs[] <- as.numeric(NA)
  out$fsm <- NULL
  out$partial <- 0L
  # units with the same matrices
  id <- (out$idx - 1) * length(given_x$var) + given_x$idx
  units <- split(seq_along(id), match(id, unique(id)))
  var_list <- cov_list <- vector("list", length(units))
  idx <- integer(length(id))
  for (u in seq_along(units)) {
    rows <- units[[u]]
    idx[rows] <- u
    var_x <- given_x$var[[given_x$idx[rows[1L]]]]
    var_u <- out$var[[out$idx[rows[1L]]]] - var_x
    cov_u <- out$cov[[out$idx[rows[1L]]]] - var_x
    var_list[[u]] <- cov_list[[u]] <- matrix(as.numeric(NA), nlv, nlv)
    sub <- setdiff(which(!empty_flag & !is.na(diag(var_u))), x_lv_idx)
    if (length(sub) == 0L) next
    veta_u <- veta - var_x
    veta_sub <- veta_u[sub, sub, drop = FALSE]
    var_sub <- var_u[sub, sub, drop = FALSE]
    if (bartlett) {
      tmat <- lav_predict_tmat_det_cov(fs_cov = var_sub, veta = veta_sub)
    } else {
      # see lav_predict_tmat_green_cov(), but these scores may be linearly
      # dependent
      veta_sqrt <- lav_mat_sym_sqrt(veta_sub)
      eig <- eigen(veta_sqrt %*% var_sub %*% veta_sqrt, symmetric = TRUE)
      keep <- which(eig$values > 1e-10 * max(eig$values, 0))
      vec <- eig$vectors[, keep, drop = FALSE]
      tmat <- veta_sqrt %*% vec %*% (t(vec) / sqrt(eig$values[keep])) %*%
        veta_sqrt
      if (length(keep) < length(sub)) {
        out$partial <- out$partial + length(rows)
      }
    }
    to <- c(sub, out$empty_lv)
    tmat <- rbind(tmat, veta_u[out$empty_lv, sub, drop = FALSE] %*%
                    lav_predict_solve(veta_sub) %*% tmat)
    out$fs[rows, to] <- dev[rows, sub, drop = FALSE] %*% t(tmat) +
      x_dev[rows, to, drop = FALSE]
    var_list[[u]][to, to] <- tmat %*% var_sub %*% t(tmat) +
      var_x[to, to, drop = FALSE]
    cov_list[[u]][to, ] <- tmat %*% cov_u[sub, , drop = FALSE] +
      var_x[to, , drop = FALSE]
  }
  out$fs <- out$fs + rep(eeta, each = nrow(out$fs))
  out$var <- var_list
  out$cov <- cov_list
  out$idx <- idx

  out
}

# two-level models: the (squared) distances of the factor scores, based on the
# covariance matrix of the scores of this cluster (level = 2) or case
# (level = 1). fs: the scores (without the dummies), fs_cov: for every group, a
# list with the distinct covariance matrices ('var'), and the index of the
# matrix of every row of fs ('idx')
lav_predict_mdist_2l <- function(fs = NULL, fs_cov = NULL, lavmodel = NULL,
                                 lavdata = NULL, lavsamplestats = NULL,
                                 level = 1L) {
  eeta <- lav_model_eeta(
    lavmodel = lavmodel, lavsamplestats = lavsamplestats, remove_dummy_lv = TRUE
  )
  lapply(seq_len(lavdata@ngroups), function(g) {
    b <- lav_predict_block_idx(lavdata, g, level)
    lv_idx <- seq_len(ncol(fs[[g]])) # (the dummies are the last columns)
    dev <- fs[[g]] - rep(eeta[[b]][lv_idx], each = nrow(fs[[g]]))
    d2 <- rep(as.numeric(NA), nrow(dev))
    idx <- fs_cov[[g]]$idx
    for (rows in split(seq_along(idx), idx)) {
      sigma <- fs_cov[[g]]$var[[idx[rows[1L]]]][lv_idx, lv_idx, drop = FALSE]
      if (!anyNA(sigma)) {
        d2[rows] <- lav_predict_mdist_d2(dev[rows, , drop = FALSE], sigma)
      }
    }
    d2
  })
}

# two-level models: the (squared) distances of the predicted values (type =
# "yhat") and of the residuals (type = "resid") of the observed variables of the
# within level (level = 1). The between components are not part of these
# distances. Both are linear functions of the posterior means of the within
# components, with covariance matrix Sigma - P (see lav_predict_2l_post_cov())
#
# NA if none of the variables of a case is observed
lav_predict_mdist_2l_ov <- function(lavmodel = NULL, lavdata = NULL,
                                    lavsamplestats = NULL, lavimplied = NULL,
                                    lavpta = NULL, data_obs = NULL, exo = NULL,
                                    type = "resid", method = "EBM") {
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  ey <- lav_model_ey(lavmodel = lavmodel, lavsamplestats = lavsamplestats)
  eeta <- lav_model_eeta(lavmodel = lavmodel, lavsamplestats = lavsamplestats)
  lavmodel <- lav_predict_exo_dummies(lavmodel = lavmodel, lavpta = lavpta)
  if (type == "yhat") {
    fs <- lav_predict_eta(
      lavmodel = lavmodel, lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied, data_obs = data_obs, exo = exo, method = method,
      level = 1L, fs_cov = TRUE
    )
    fs_cov <- attr(fs, "fs_cov")
  }

  lapply(seq_len(lavdata@ngroups), function(g) {
    lp <- lavdata@Lp[[g]]
    y <- data_obs[[g]]
    b <- lav_predict_block_idx(lavdata, g, 1L)
    x_idx <- lavmodel@ov.x.dummy.ov.idx[[b]]
    # the slopes of the predicted values on the latent variables (with dummies)
    nlv <- length(eeta[[b]])
    lambda <- lav_lisrel_eyetax3(
      mlist = lavmodel@GLIST[mm_idx[[b]]], eta = rbind(numeric(nlv), diag(nlv)),
      ov_y_dummy_ov_idx = lavmodel@ov.y.dummy.ov.idx[[b]],
      ov_x_dummy_ov_idx = x_idx,
      ov_y_dummy_lv_idx = lavmodel@ov.y.dummy.lv.idx[[b]],
      ov_x_dummy_lv_idx = lavmodel@ov.x.dummy.lv.idx[[b]],
      direct_x = TRUE, use_wmat = TRUE
    )
    lambda <- unname(t(lambda[-1L, , drop = FALSE]) - lambda[1L, ])
    endo <- lav_predict_endo(lavmodel = lavmodel, b = b)
    d2 <- rep(as.numeric(NA), nrow(y))

    if (type == "yhat") {
      lambda <- lav_predict_endo_lambda(lambda = lambda, endo = endo)
      dev <- tcrossprod(fs[[g]] - rep(eeta[[b]], each = nrow(y)), lambda)
      idx <- fs_cov[[g]]$idx
      var_list <- fs_cov[[g]]$var
    } else {
      missing_flag <- lavdata@missing %in% c("ml", "ml.x")
      implied <- lapply(lavimplied, function(x) {
        x[(g - 1L) * lavdata@nlevels + seq_len(lavdata@nlevels)]
      })
      comp <- lav_predict_2l_ycomp(
        y = y, lp = lp, mp = lavdata@Mp[[g]], implied = implied, level = 1L,
        missing_flag = missing_flag
      )
      post <- lav_predict_2l_post_cov(
        lp = lp, implied = implied, level = 1L, missing_flag = missing_flag,
        y1 = y, y2 = comp$y2, mp = lavdata@Mp[[g]]
      )
      dev <- unname(comp$y) - rep(drop(ey[[b]]), each = nrow(y))
      if (!is.null(endo)) {
        dev[, endo$ov_idx] <- dev[, endo$ov_idx, drop = FALSE] -
          tcrossprod(dev[, endo$ov_idx, drop = FALSE], endo$beta)
      }
      idx <- post$idx
      sigma <- unname(implied$cov[[1L]])
    }

    ov_idx <- setdiff(lp$ov.idx[[1L]], lp$ov.idx[[1L]][x_idx])
    ok <- rowSums(!is.na(y[, ov_idx, drop = FALSE])) > 0
    for (rows in split(which(ok), idx[ok])) {
      if (type == "yhat") {
        var_i <- var_list[[idx[rows[1L]]]]
        if (anyNA(var_i) || anyNA(dev[rows, ])) next
        d2[rows] <- lav_predict_mdist_d2(
          dev[rows, , drop = FALSE], lambda %*% var_i %*% t(lambda)
        )
      } else {
        d2[rows] <- lav_predict_mdist_resid(
          resid = dev[rows, , drop = FALSE],
          sigma = sigma - unname(post$cov[[idx[rows[1L]]]]), lambda = lambda,
          x_idx = x_idx, endo = endo, y = comp$y[rows, , drop = FALSE]
        )
      }
    }
    d2
  })
}

# level = 2 and assemble = TRUE: a single data.frame with one row per cluster,
# for all the groups, in the order of the groups and the clusters. The last
# columns are the group (if there are multiple groups) and the cluster id. A
# column that is not available for a group is NA
lav_predict_2l_assemble <- function(out = NULL, lavdata = NULL) {
  out <- lapply(out, function(x) {
    if (is.null(colnames(x))) {
      colnames(x) <- sprintf("V%d", seq_len(ncol(x)))
    }
    x
  })
  col_names <- unique(unlist(lapply(out, colnames)))
  do.call(rbind, lapply(seq_len(lavdata@ngroups), function(g) {
    data_1 <- matrix(as.numeric(NA), nrow(out[[g]]), length(col_names),
                     dimnames = list(NULL, col_names))
    data_1[, colnames(out[[g]])] <- out[[g]]
    data_1 <- as.data.frame(data_1)
    if (lavdata@ngroups > 1L) {
      data_1[[lavdata@group]] <- rep(lavdata@group.label[g], nrow(data_1))
    }
    data_1[[lavdata@cluster[1L]]] <- lavdata@Lp[[g]]$cluster.id[[2L]]
    data_1
  }))
}

# two-level models with conditional.x = TRUE: rewrite the model matrices as if
# conditional.x = FALSE. The covariates become (dummy) latent variables; their
# means and (co)variances (mean.x and cov.x) are not free parameters, and the
# scores are conditional on the covariates, so this does not change the model.
# A covariate that is part of both levels is regressed on the other covariates
# of each level; this is replaced by their joint means and (co)variances.
# Returns the model, the model-implied moments, and the data object (with all
# the variables in ov.names); the arguments are returned if there is nothing to
# do
lav_predict_2l_uncond <- function(lavmodel = NULL, lavdata = NULL,
                                  lavimplied = NULL, lavpta = NULL) {
  if (lavdata@nlevels == 1L || !lavmodel@conditional.x) {
    return(list(lavmodel = lavmodel, lavdata = lavdata,
                lavimplied = lavimplied))
  }
  for (g in seq_len(lavdata@ngroups)) {
    lavdata@ov.names[[g]] <- lavdata@Lp[[g]]$ov.names
  }

  # (these lists may be shorter if there are no dummies in the last blocks)
  length(lavmodel@ov.y.dummy.lv.idx) <- lavmodel@nblocks
  length(lavmodel@ov.y.dummy.ov.idx) <- lavmodel@nblocks
  length(lavmodel@ov.x.dummy.lv.idx) <- lavmodel@nblocks
  length(lavmodel@ov.x.dummy.ov.idx) <- lavmodel@nblocks

  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  glist <- dim_names <- list()
  for (b in seq_len(lavmodel@nblocks)) {
    g <- (b - 1L) %/% lavdata@nlevels + 1L
    level <- (b - 1L) %% lavdata@nlevels + 1L
    ov_names <- lavdata@ov.names[[g]][lavdata@Lp[[g]]$ov.idx[[level]]]
    old <- lavmodel@GLIST[mm_idx[[b]]]
    old_names <- lavmodel@dimNames[mm_idx[[b]]]
    names(old_names) <- names(old)
    lv_names <- old_names$lambda[[2]]
    x_names <- character(0L)
    if (!is.null(old$gamma)) {
      x_names <- old_names$gamma[[2]]
    }
    nvar <- length(ov_names)
    lv <- seq_along(lv_names)
    x_lv <- length(lv_names) + seq_along(x_names)
    nlv <- length(lv) + length(x_lv)
    y_ov <- match(old_names$lambda[[1]], ov_names)
    x_ov <- match(x_names, ov_names)

    new <- list(
      lambda = matrix(0, nvar, nlv), theta = matrix(0, nvar, nvar),
      psi = matrix(0, nlv, nlv), beta = matrix(0, nlv, nlv),
      nu = matrix(0, nvar, 1L), alpha = matrix(0, nlv, 1L)
    )
    new$lambda[y_ov, lv] <- old$lambda
    new$lambda[cbind(x_ov, x_lv)] <- 1
    new$theta[y_ov, y_ov] <- old$theta
    new$psi[lv, lv] <- old$psi
    new$nu[y_ov, ] <- old$nu
    new$alpha[lv, ] <- old$alpha
    if (!is.null(old$beta)) {
      new$beta[lv, lv] <- old$beta
    }
    if (length(x_lv) > 0L) {
      new$beta[lv, x_lv] <- old$gamma
      new$psi[x_lv, x_lv] <- old$cov.x
      new$alpha[x_lv, ] <- old$mean.x
    }
    all_lv <- c(lv_names, x_names)
    dim_names <- c(dim_names, list(
      list(ov_names, all_lv), list(ov_names, ov_names), list(all_lv, all_lv),
      list(all_lv, all_lv), list(ov_names, "intercept"),
      list(all_lv, "intercept")
    ))

    lavmodel@nmat[b] <- length(new)
    lavmodel@nvar[b] <- nvar
    # the dummies; if a covariate is part of both levels, it was treated as a
    # dependent variable
    y_lv <- as.integer(lavmodel@ov.y.dummy.lv.idx[[b]])
    x_flag <- all_lv[y_lv] %in% lavpta$vnames$ov.x[[b]]
    x_lv <- c(y_lv[x_flag], x_lv)
    y_lv <- y_lv[!x_flag]
    if (any(new$beta[x_lv, x_lv] != 0)) {
      ib_inv <- solve(diag(length(x_lv)) - new$beta[x_lv, x_lv])
      new$psi[x_lv, x_lv] <- ib_inv %*% new$psi[x_lv, x_lv] %*% t(ib_inv)
      new$alpha[x_lv, ] <- ib_inv %*% new$alpha[x_lv, ]
      new$beta[x_lv, x_lv] <- 0
    }
    lavmodel@ov.y.dummy.lv.idx[[b]] <- y_lv
    lavmodel@ov.y.dummy.ov.idx[[b]] <- match(all_lv[y_lv], ov_names)
    lavmodel@ov.x.dummy.lv.idx[[b]] <- x_lv
    lavmodel@ov.x.dummy.ov.idx[[b]] <- match(all_lv[x_lv], ov_names)
    glist <- c(glist, new)
  }
  lavmodel@GLIST <- glist
  lavmodel@dimNames <- dim_names
  lavmodel@conditional.x <- FALSE

  list(lavmodel = lavmodel, lavdata = lavdata,
       lavimplied = lav_model_implied(lavmodel))
}
