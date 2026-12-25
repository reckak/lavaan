# numeric approximation of the Hessian
# using an analytic gradient
#
# method = "richardson" (the default): 4-point Richardson
#   extrapolation (4 x npar gradient evaluations), with a fixed
#   (absolute) step size h
# method = "central": plain central differences (2 x npar gradient
#   evaluations), with a *relative* step size h * max(0.01, |x_j|);
#   cheaper, and the appropriate choice when the gradient itself
#   contains a numerical layer (eg random-slope models); the floor
#   (0.01) keeps the step small for parameters that are close to zero
#   (eg tiny random-slope (co)variances), where a step of size h is
#   far too large
#
# asym_action = "warn" (the default): warn if the Hessian is not
#   (almost) symmetric; "none": no warning, but the result gets an
#   attribute "asymmetric" (TRUE/FALSE), so that the caller can decide
#   what to do (eg switch to a more accurate method)
#
# `NA' semantics: if the gradient cannot be computed (or is not
# finite) at one of the perturbed parameter values, an all-NA matrix
# is returned (callers can check with anyNA()), rather than a hard
# stop or a silently wrong Hessian
#
# single-level + missing data (FIML): the part of the Hessian that depends
# on the data is computed analytically, and only the derivative of the
# jacobian of the model-implied moments is approximated numerically (see
# lav_model_hessian_fiml())
lav_model_hessian <- function(lavmodel = NULL,
                              lavsamplestats = NULL,
                              lavdata = NULL,
                              lavoptions = NULL,
                              lavcache = NULL,
                              group_weight = TRUE,
                              ceq_simple = FALSE,
                              h = 1e-06,
                              method = "richardson",
                              asym_action = "warn") {
  # estimator <- lavmodel@estimator

  # catch numerical gradient
  if (lavoptions$optim.gradient == "numerical") {
    obj_f <- function(x) {
      lavmodel2 <- lav_model_set_parameters(lavmodel, x = x)
      lav_model_objective(
        lavmodel = lavmodel2,
        lavsamplestats = lavsamplestats, lavdata = lavdata,
        lavcache = lavcache
      )[1]
    }
    x <- lav_model_get_parameters(lavmodel = lavmodel)
    hessian <- try(numDeriv::hessian(func = obj_f, x = x),
                   silent = TRUE)
    if (inherits(hessian, "try-error")) {
      hessian <- matrix(as.numeric(NA), length(x), length(x))
    }
    return(hessian)
  }

  # two-level + missing data: use Louis's (1982) method (one analytic
  # pass) instead of numerically differentiating the gradient (which
  # needs 4 x npar full-data gradient passes); new in 0.7-1
  if (!is.null(lavdata) && lavdata@nlevels > 1L &&
      lavdata@ngroups == 1L &&
      lavsamplestats@missing.flag &&
      lavmodel@estimator == "ML" &&
      !lavmodel@conditional.x &&
      !lav_model_rs_flag(lavmodel) &&
      is.null(lavdata@weights[[1]]) &&
      # not (yet) with level-1 sampling weights
      is.null(lavdata@Lp[[1]]$unit_weights)) {
    hessian <- try(
      lav_mvn_cl_mi_h_louis(
        lavmodel = lavmodel,
        lavsamplestats = lavsamplestats,
        lavdata = lavdata,
        ceq_simple = ceq_simple
      ),
      silent = TRUE
    )
    if (!inherits(hessian, "try-error") && all(is.finite(hessian))) {
      return(hessian)
    }
    # if the Louis computation fails, fall through to the numerical
    # approximation below
  }

  # computing the Richardson extrapolation (or central differences)
  if (!ceq_simple && lavmodel@ceq.simple.only) {
    npar <- lavmodel@nx.unco
    type_glist <- "unco"
  } else {
    npar <- lavmodel@nx.free
    type_glist <- "free"
  }
  hessian <- matrix(0, npar, npar)
  x <- lav_model_get_parameters(lavmodel = lavmodel)
  if (!ceq_simple && lavmodel@ceq.simple.only) {
    # unpack
    x <- drop(x %*% t(lavmodel@ceq.simple.K))
  }

  # the gradient at a perturbed x; NULL if it cannot be computed
  grad_at <- function(x_p) {
    out <- try(
      lav_model_grad(
        lavmodel = lavmodel,
        glist = lav_model_x2glist(
          lavmodel = lavmodel, type = type_glist, x = x_p
        ),
        lavsamplestats = lavsamplestats,
        lavdata = lavdata,
        lavcache = lavcache,
        type = "free",
        group_weight = group_weight,
        ceq_simple = ceq_simple,
        omega = omega
      ),
      silent = TRUE
    )
    if (inherits(out, "try-error") || anyNA(out) ||
        any(!is.finite(out))) {
      return(NULL)
    }
    out
  }
  hessian_na <- matrix(as.numeric(NA), npar, npar)

  # single-level + missing data: the gradient is t(Delta) %*% g, where only g
  # (= omega) depends on the data. If omega is kept fixed, differentiating
  # the gradient gives the part of the Hessian that involves the derivative of
  # Delta, without a loop over the missing patterns; the other part is
  # hessian_1
  omega <- hessian_1 <- NULL
  if (method == "richardson") {
    fiml <- lav_model_hessian_fiml(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      lavdata = lavdata, group_weight = group_weight,
      ceq_simple = ceq_simple
    )
    if (!is.null(fiml)) {
      omega <- fiml$omega
      hessian_1 <- fiml$hessian
      # if omega is fixed, the gradient is a polynomial of a low degree in
      # x[j] (unless the model is nonrecursive): we can use a larger step
      # size, to reduce the rounding error
      h <- 1e-03
    }
  }

  for (j in seq_len(npar)) {
    if (method == "central") {
      # central differences, relative step size
      h_j <- h * max(0.01, abs(x[j]))
      x_left <- x_right <- x
      x_left[j] <- x[j] - h_j
      x_right[j] <- x[j] + h_j

      g_left <- grad_at(x_left)
      g_right <- grad_at(x_right)
      if (is.null(g_left) || is.null(g_right)) {
        return(hessian_na)
      }

      hessian[, j] <- (g_right - g_left) / (2 * h_j)
    } else {
      # Richardson extrapolation
      # FIXME: the number below should vary as a function of 'x[j]'
      h_j <- h
      x_left <- x_left2 <- x_right <- x_right2 <- x
      x_left[j] <- x[j] - h_j
      x_left2[j] <- x[j] - 2 * h_j
      x_right[j] <- x[j] + h_j
      x_right2[j] <- x[j] + 2 * h_j

      g_left <- grad_at(x_left)
      g_left2 <- grad_at(x_left2)
      g_right <- grad_at(x_right)
      g_right2 <- grad_at(x_right2)
      if (is.null(g_left) || is.null(g_left2) ||
          is.null(g_right) || is.null(g_right2)) {
        return(hessian_na)
      }

      hessian[, j] <- (g_left2 - 8 * g_left + 8 * g_right - g_right2) /
        (12 * h_j)
    }
  }

  if (!is.null(hessian_1)) {
    hessian <- hessian + hessian_1
  }

  # check if Hessian is (almost) symmetric, as it should be
  max_diff <- max(abs(hessian - t(hessian)))
  asym_flag <- max_diff > 1e-05 * max(diag(hessian))
  if (asym_flag && asym_action == "warn") {
    # hm, Hessian is not symmetric -> WARNING!
    lav_msg_warn(gettextf(
    "Hessian is not fully symmetric. Max diff = %1$s (Max diag Hessian = %2$s)",
    max_diff, max(diag(hessian))))
    # FIXME: use numDeriv::hessian instead?
  }
  hessian <- (hessian + t(hessian)) / 2.0
  if (asym_action == "none") {
    attr(hessian, "asymmetric") <- asym_flag
  }

  hessian
}

# single-level models with missing data (FIML), estimator = "ML"
#
# the Hessian (of the objective function) is the sum of two parts:
#
#   1) t(Delta) %*% I1 %*% Delta, where I1 is the observed information of the
#      saturated model, evaluated at the model-implied moments
#   2) the derivative of t(Delta) %*% g, where g (the gradient with respect
#      to the model-implied moments) is kept fixed
#
# both I1 and g need only one loop over the missing patterns, while the
# numerical approximation of the full Hessian needs 4 x npar loops
#
# returns a list with part 1 (hessian), and g (omega, see lav_model_omega()),
# or NULL if this is not available for this model
lav_model_hessian_fiml <- function(lavmodel = NULL,
                                   lavsamplestats = NULL,
                                   lavdata = NULL,
                                   group_weight = TRUE,
                                   ceq_simple = FALSE) {
  if (is.null(lavdata) || lavdata@nlevels > 1L ||
      !lavsamplestats@missing.flag ||
      lavmodel@estimator != "ML" ||
      !lavmodel@meanstructure ||
      lavmodel@categorical ||
      lavmodel@conditional.x ||
      lavmodel@composites ||
      lavmodel@correlation ||
      lavmodel@group.w.free ||
      lav_model_rs_flag(lavmodel)) {
    return(NULL)
  }

  sigma_hat <- lav_model_sigma(lavmodel = lavmodel, extra = TRUE)
  mu_hat <- lav_model_mu(lavmodel = lavmodel)
  if (!all(vapply(sigma_hat, function(x) isTRUE(attr(x, "po")), NA))) {
    return(NULL)
  }

  out <- try({
    omega <- lav_model_omega(
      sigma_hat = sigma_hat, mu_hat = mu_hat,
      lavsamplestats = lavsamplestats,
      estimator = "ML",
      meanstructure = TRUE
    )

    delta <- lav_model_delta(lavmodel = lavmodel)
    if (ceq_simple && lavmodel@ceq.simple.only) {
      delta <- lapply(delta, function(x) x %*% lavmodel@ceq.simple.K)
    }
    hessian <- 0
    for (g in seq_len(lavsamplestats@ngroups)) {
      info <- -lav_mvnorm_missing_logl_hessian_samplestats(
        yp = lavsamplestats@missing[[g]],
        mu = as.numeric(mu_hat[[g]]), sigma_1 = sigma_hat[[g]]
      ) / lavsamplestats@ntotal
      # as in lav_model_grad()
      if (group_weight) {
        info <- info * lavsamplestats@nobs[[g]] / lavsamplestats@ntotal
      }
      hessian <- hessian + crossprod(delta[[g]], info %*% delta[[g]])
    }
    list(hessian = hessian, omega = omega)
  }, silent = TRUE)

  if (inherits(out, "try-error") || !all(is.finite(out$hessian))) {
    return(NULL)
  }

  out
}
