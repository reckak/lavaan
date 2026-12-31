# various ways to compute a (scaled) difference chi-square test statistic

# - 0.6-13: fix multiple-group UG^2 bug in Satorra.2000 (reported by
#           Gronneberg, Foldnes and Moss) when Satterthwaite = TRUE and
#           ngroups > 1L (use old_approach = TRUE to get the old result)

# All equality-constraint reductions below use lav_con_eq_basis(): one
# orthonormal basis (eq.constraints.K, orthonormalized ceq.simple.K, or the
# ceq.JAC null space when equality constraints coexist with inequality
# constraints/bounds -- where the @eq.constraints/@ceq.simple.only packing
# flags are both FALSE), so K / t(K) round-trips are consistent everywhere.

lav_test_diff_satorra2000 <- function(m1, m0, h1 = TRUE, a_method = "delta",
                                      m_a = NULL,
                                      satterthwaite = FALSE,
                                      scaled_shifted = FALSE,
                                      old_approach = FALSE) {
  if (scaled_shifted) {
    satterthwaite <- TRUE
  }

  # extract information from m1 and m2
  t1 <- m1@test[[1]]$stat
  r1 <- m1@test[[1]]$df

  t0 <- m0@test[[1]]$stat
  r0 <- m0@test[[1]]$df

  # m = difference between the df's
  m <- r0 - r1

  # check for identical df setting
  if (m == 0L) {
    return(list(
      t_delta = (t0 - t1), scaling.factor = as.numeric(NA),
      df_delta = m, a = as.numeric(NA), b = as.numeric(NA)
    ))
  }

  # check for (near) identical test statistics (despite m > 0)
  if (abs(t1 - t0) < sqrt(.Machine$double.eps)) {
    lav_msg_warn(gettext("the test statistic of the restricted model is (nearly)
                         identical to the test statistic of the full model;
                         check your models."))
  }


  # bail out here, if m == 0 (but we should catch this earlier)
  # if(m < 1L) {
  #    txt <- paste("Can not compute (scaled) difference test when ",
  #                 "the degrees of freedom (df) are the same for both ",
  #                 "models:\n",
  #                 "Df model 1 = ", r1, ", and Df model 2 = ", r0, "\n",
  #                 sep = "")
  #            stop(lav_txt2message(txt, header = "lavaan ERROR:"))
  # }

  m_gamma <- lav_gamma_used(m1, at_implied = TRUE) # the same for m1 and m0
  # check for NULL
  if (is.null(m_gamma)) {
    lav_msg_stop(gettext(
      "can not compute Gamma matrix; perhaps missing = \"ml\"?"))
  }

  # two-level ML: use the units of the information matrices (clusters)
  units <- lav_test_ug_units(
    m_gamma = m_gamma, lavsamplestats = m1@SampleStats, lavdata = m1@Data,
    lavmodel = m1@Model
  )
  m_gamma <- units$m_gamma

  if (h1) {
    wls_v <- lavTech(m1, "WLS.V")
    m_pi <- lav_model_delta(m1@Model)
    p <- lavTech(lav_test_diff_info_object(m1), "information")
    # needed? (yes, if h1 already has eq constraints)
    p_inv <- lav_model_info_augment_invert(m1@Model,
      information = p,
      inverted = TRUE
    )
    # compute 'A' matrix
    # NOTE: order of parameters may change between h1 and H0, so be
    # careful!
    if (is.null(m_a)) {
      m_a <- lav_test_diff_a(m1, m0, method = a_method, reference = "H1")
      # take into account equality constraints m1
      eq_basis_m1 <- lav_con_eq_basis(m1@Model)
      if (!is.null(eq_basis_m1)) {
        m_a <- m_a %*% t(eq_basis_m1)
      }
      if (lav_debug()) print(m_a)
    }
  } else {
    lav_msg_stop(gettext("not ready yet"))

    wls_v <- lavTech(m0, "WLS.V")
    m_pi <- lav_model_delta(m0@Model)
    p <- lavTech(m0, "information")
    # needed?
    p_inv <- lav_model_info_augment_invert(m0@Model,
      information = p,
      inverted = TRUE
    )

    # compute 'A' matrix
    # NOTE: order of parameters may change between H1 and H0, so be
    # careful!
    if (is.null(m_a)) {
      # m1, m0 OR m0, m1 (works for delta, but not for exact)
      m_a <- lav_test_diff_a(m1, m0, method = a_method, reference = "H0")
      # take into account equality constraints m1
      eq_basis_m0 <- lav_con_eq_basis(m0@Model)
      if (!is.null(eq_basis_m0)) {
        m_a <- m_a %*% t(eq_basis_m0)
      }
      if (lav_debug()) print(m_a)
    }
  }

  # compute tr UG per group
  ngroups <- m1@SampleStats@ngroups

  # safety check: m_a %*% p_inv %*% t(m_a) should NOT contain all-zero
  # rows/columns
  # FIXME: is this really needed? As we use ginv later on
  apa <- m_a %*% p_inv %*% t(m_a)
  c_sums <- colSums(apa)
  r_sums <- rowSums(apa)
  empty_idx <- which(abs(c_sums) < .Machine$double.eps^0.5 &
    abs(r_sums) < .Machine$double.eps^0.5)
  if (length(empty_idx) > 0) {
    m_a <- m_a[-empty_idx, , drop = FALSE]
  }
  if (nrow(m_a) == 0L) {
    # oops... abort!
    return(list(
      t_delta = (t0 - t1), scaling.factor = as.numeric(NA),
      df_delta = m, a = as.numeric(NA), b = as.numeric(NA)
    ))
  }

  # paapaap
  paapaap <- p_inv %*% t(m_a) %*% MASS::ginv(m_a %*%
                               p_inv %*% t(m_a)) %*% m_a %*% p_inv

  # compute scaling factor
  fg <- units$nobs / units$ntotal

  # both traces live in the npar x npar space: with M = paapaap
  # (symmetric) and K_g = Pi_g' V_g Gamma_g V_g Pi_g, we have
  # U = V Pi M Pi' V, so that (Satorra 2000, eq. 23)
  #   tr(U Gamma)     = sum_g fg_g tr(M K_g)
  #   tr((U Gamma)^2) = tr((M K)^2), K = sum_g fg_g K_g
  # this replaces the stacked pstar x pstar computation; the fg * Gamma_g
  # with UNweighted V blocks convention is trace-equivalent to the
  # Gamma_g / fg + fg-weighted-V convention used elsewhere (see the
  # SCALING CONVENTIONS note in lav_samplestats_gamma.R)
  k_group <- vector("list", length = ngroups)
  trace_ugamma_group <- numeric(ngroups)
  for (g in 1:ngroups) {
    vp <- wls_v[[g]] %*% m_pi[[g]] # pstar x npar
    k_group[[g]] <- crossprod(vp, m_gamma[[g]] %*% vp)
    trace_ugamma_group[g] <- sum(paapaap * k_group[[g]])
  }
  trace_ugamma <- sum(fg * trace_ugamma_group)

  trace_ugamma2 <- as.numeric(NA)
  if (satterthwaite) {
    if (old_approach) {
      # this is what we did <0.6-13: also the second trace per group
      trace_ugamma2_group <- numeric(ngroups)
      for (g in 1:ngroups) {
        mk <- paapaap %*% k_group[[g]]
        trace_ugamma2_group[g] <- sum(mk * t(mk))
      }
      trace_ugamma2 <- sum(fg * trace_ugamma2_group)
    } else {
      # global approach (not group-specific)
      k_all <- fg[1] * k_group[[1]]
      for (g in seq_len(ngroups - 1L) + 1L) {
        k_all <- k_all + fg[g] * k_group[[g]]
      }
      mk <- paapaap %*% k_all
      trace_ugamma2 <- sum(mk * t(mk))
    }
  }

  if (satterthwaite && !scaled_shifted) {
    cd <- trace_ugamma2 / trace_ugamma
    df_delta <- trace_ugamma^2 / trace_ugamma2
    t_delta <- (t0 - t1) / cd
    a <- as.numeric(NA)
    b <- as.numeric(NA)
  } else if (satterthwaite && scaled_shifted) {
    a <- sqrt(m / trace_ugamma2)
    # b <- m - sqrt(m * trace_ugamma^2 / trace_ugamma2)
    b <- m - a * trace_ugamma
    df_delta <- m
    t_delta <- (t0 - t1) * a + b
    cd <- as.numeric(NA)
  } else {
    cd <- 1 / m * trace_ugamma
    df_delta <- m
    t_delta <- (t0 - t1) / cd
    a <- as.numeric(NA)
    b <- as.numeric(NA)
  }

  list(
    t_delta = t_delta, scaling.factor = cd, df_delta = df_delta,
    trace.ugamma = trace_ugamma, trace.ugamma2 = trace_ugamma2,
    a = a, b = b
  )
}

# the difference tests use the information matrix of the standard errors; but
# with sampling weights, and se= not set by the user, this is the observed
# information only because se = "robust.huber.white" is then the default: use
# the information of the test statistic (see lav_test_info_default())
lav_test_diff_info_object <- function(object, test = object@Options$test) {
  if (isTRUE(object@Options$.information.test.default)) {
    object@Options$information[1] <- lav_test_info_default(test)
  }
  object
}

lav_test_diff_sb2001 <- function(m1, m0, test = 2) {
  # extract information from m1 and m2
  t1 <- m1@test[[1]]$stat
  r1 <- m1@test[[1]]$df
  c1 <- m1@test[[test]]$scaling.factor

  ## check for situations when scaling.factor would be NA
  if (r1 == 0) {
    ## saturated model
    c1 <- 1 # canceled out by 0 when calculating "cd"

  } else if (r1 > 0 && isTRUE(all.equal(t1, 0))) {
    ## perfect fit
    c1 <- 0 # cancels out r1 when calculating "cd"
  }

  t0 <- m0@test[[1]]$stat
  r0 <- m0@test[[1]]$df
  c0 <- m0@test[[test]]$scaling.factor

  # m = difference between the df's
  m <- r0 - r1

  # check for identical df setting
  if (m == 0L) {
    return(list(
      T.delta = (t0 - t1), scaling.factor = as.numeric(NA),
      df.delta = m
    ))
  }

  # compute c_d
  cd <- (r0 * c0 - r1 * c1) / m

  # warn if cd is negative
  if (cd < 0) {
    lav_msg_warn(gettext("scaling factor is negative"))
    cd <- as.numeric(NA)
  }

  # compute scaled difference test
  t_delta <- (t0 - t1) / cd

  list(T.delta = t_delta, scaling.factor = cd, df.delta = m)
}

lav_test_diff_sb2010 <- function(m1, m0, test = 2,
                                             h1 = FALSE) {
  ### FIXME: check if models are nested at the parameter level!!!

  # extract information from m1 and m2
  t1 <- m1@test[[1]]$stat
  r1 <- m1@test[[1]]$df
  # c1 <- m1@test[[test]]$scaling.factor
  # if (r1 == 0) { # saturated model
  #   c1 <- 1
  # }

  t0 <- m0@test[[1]]$stat
  r0 <- m0@test[[1]]$df
  c0 <- m0@test[[test]]$scaling.factor
  if (r0 == 0) { # should never happen
    c0 <- 1
  }

  # m = difference between the df's
  m <- r0 - r1

  # check for identical df setting
  if (m == 0L) {
    return(list(
      T.delta = (t0 - t1), scaling.factor = as.numeric(NA),
      df.delta = m
    ))
  }

  # generate `M10' model
  if (h1) {
    # M0 with M1 parameters
    m01 <- lav_test_diff_m10(m0, m1, test = TRUE)
    c01 <- m01@test[[test]]$scaling.factor

    # check if vcov is positive definite (new in 0.6)
    # if not, we may get negative values
    eigvals <- eigen(lavTech(m01, "information"),
      symmetric = TRUE, only.values = TRUE
    )$values
    if (any(eigvals < -1 * .Machine$double.eps^(3 / 4))) {
      lav_msg_warn(gettext(
        "information matrix of the M01 model is not positive definite."
      ))
      # "                  As a result, the scale-factor can not be computed.")
      # cd <- as.numeric(NA)
    } # else {
    # compute c_d
    # cd.01 <- (r0 * c01 - r1 * c0) / m ???
    cd <- (r0 * c0 - r1 * c01) / m
    # }
  } else {
    # M1 with M0 parameters (as in Satorra & Bentler 2010)
    m10 <- lav_test_diff_h1_h0(m1, m0, test = TRUE)
    c10 <- m10@test[[test]]$scaling.factor

    # check if vcov is positive definite (new in 0.6)
    # if not, we may get negative values
    eigvals <- eigen(lavTech(m10, "information"),
      symmetric = TRUE, only.values = TRUE
    )$values
    if (any(eigvals < -1 * .Machine$double.eps^(3 / 4))) {
      lav_msg_warn(gettext(
        "information matrix of the M10 model is not positive definite."
      ))
      # "                  As a result, the scale-factor can not be computed.")
      # cd <- as.numeric(NA)
    } # else {
    # compute c_d
    cd <- (r0 * c0 - r1 * c10) / m
    # }
  }

  # compute scaled difference test
  t_delta <- (t0 - t1) / cd

  list(
    T.delta = t_delta, scaling.factor = cd, df.delta = m,
    T.delta.unscaled = (t0 - t1)
  )
}

# the model 'm1', but with the parameter values that give the model-implied
# statistics of 'm0'
#
# If the parameters of m0 are also those of m1, these are simply the estimates
# of m0. Otherwise (for example a fixed loading instead of a fixed variance),
# find the values with the method of Gauss-Newton. As the models are nested,
# the solution is exact.
lav_test_diff_h1_h0 <- function(m1, m0, test = FALSE) {
  lavmodel <- m1@Model
  stat_idx <- lav_test_diff_stat_idx(m1 = m1, m0 = m0, uncond = FALSE)
  target <- unlist(lav_model_wls_est(m0@Model))[stat_idx]
  # do not depend on the units of the variables
  scale <- lav_test_diff_stat_scale(m1)
  has_ceq <- !is.null(formals(lavmodel@ceq.function))

  # the residuals: also for the equality constraints of m1
  residuals <- function(x) {
    lavmodel <- lav_model_set_parameters(lavmodel, x = x)
    c((target - unlist(lav_model_wls_est(lavmodel))) / scale,
      if (has_ceq) -1 * lavmodel@ceq.function(x))
  }

  # the estimates of m0; parameters that are not in m0 are zero
  pt0 <- m0@ParTable
  pt1 <- m1@ParTable
  par_key <- function(pt) {
    swap <- pt$op == "~~" & pt$lhs > pt$rhs
    paste(ifelse(swap, pt$rhs, pt$lhs), pt$op, ifelse(swap, pt$lhs, pt$rhs),
          pt$block, sep = "\r")
  }
  free_idx <- which(pt1$free > 0L & !duplicated(pt1$free))
  x <- numeric(length(free_idx))
  x[pt1$free[free_idx]] <- pt0$est[match(par_key(pt1), par_key(pt0))][free_idx]
  x[is.na(x)] <- 0
  res <- try(residuals(x), silent = TRUE)
  if (!inherits(res, "try-error") && isTRUE(max(abs(res)) < 1e-6)) {
    return(lav_test_diff_m10(m1 = m1, m0 = m0, test = test))
  }

  x <- lav_model_get_parameters(lavmodel)
  res <- residuals(x)
  for (i in seq_len(100L)) {
    if (max(abs(res)) < 1e-10) {
      break
    }
    jac <- do.call(rbind,
                   lav_model_delta(lav_model_set_parameters(lavmodel, x = x)))
    if (lavmodel@ceq.simple.only) {
      jac <- jac %*% lavmodel@ceq.simple.K
    }
    jac <- jac / scale
    if (has_ceq) {
      jac <- rbind(jac, lav_func_jacobian_complex(lavmodel@ceq.function, x))
    }
    # (the units of the parameters can also be very different)
    norm <- sqrt(colSums(jac * jac))
    norm[norm == 0] <- 1
    step <- drop(MASS::ginv(t(t(jac) / norm)) %*% res) / norm
    # smaller steps, if needed
    improved <- FALSE
    for (j in seq_len(15L)) {
      x_new <- x + step
      res_new <- residuals(x_new)
      if (isTRUE(sum(res_new^2) < sum(res^2))) {
        improved <- TRUE
        break
      }
      step <- step / 2
    }
    if (!improved) {
      break
    }
    x <- x_new
    res <- res_new
  }
  if (max(abs(res)) > 1e-6) {
    lav_msg_warn(gettext(
      "the less restricted model can not reproduce the model-implied
       statistics of the more restricted model: the models are not nested, and
       the difference test may be invalid."))
  }

  # the gradient is not zero at this point: the second derivatives with
  # respect to the parameters (MLR) would depend on the parameterization of
  # m1; use those with respect to the model-implied statistics
  if (test) {
    m1@Options$observed.information[] <- "h1"
    m1@Options$.observed.information.test.default <- FALSE
  }

  # m1 with these values
  m1_h0 <- m1
  m1_h0@ParTable$est <- lav_model_get_parameters(
    lav_model_set_parameters(lavmodel, x = x), type = "user", extra = TRUE
  )
  lav_test_diff_m10(m1 = m1, m0 = m1_h0, test = test)
}

# the units of the statistics (the rows of delta): products (y1 ~~ y2) or ratios
# (y ~ x) of the standard deviations of the variables; 1 for the thresholds
lav_test_diff_stat_scale <- function(object) {
  ov <- object@Data@ov
  ov_sd <- sqrt(as.numeric(ov$var))
  ov_sd[ov$type == "ordered" | !is.finite(ov_sd) | ov_sd == 0] <- 1
  one_sd <- function(x) {
    out <- ov_sd[match(x, ov$name)]
    ifelse(is.na(out), 1, out)
  }
  nm <- unlist(lav_inspect_delta_rownames(object), use.names = FALSE)
  covs <- grepl("~~", nm, fixed = TRUE)
  # (a mean or an intercept: there is no variable with the name "1")
  lhs <- sub("~.*$", "", nm)
  rhs <- one_sd(sub("^[^~]*~+", "", nm))
  one_sd(lhs) * ifelse(covs, rhs, 1 / rhs)
}

# create a new model 'm10', where we use model 'm1', but we
# inject it with the values of 'm0'
lav_test_diff_m10 <- function(m1, m0, test = FALSE) {
  # switch of verbose/se/test
  options_1 <- m1@Options
  # switch of optim.gradient check
  options_1$check.gradient <- FALSE

  # should we compute se/test statistics?
  if (!test) {
    options_1$se <- "none"
    options_1$test <- "none"
  }

  pt_m0 <- lav_pt_set_cache(m0@ParTable, m0@pta)
  pt_m1 <- lav_pt_set_cache(m1@ParTable, m1@pta)

  # `extend' PT.M1 partable to include all `fixed-to-zero parameters'
  # (if conditional.x = TRUE, the covariates must remain exogenous: no
  # regressions of the covariates on other variables)
  strict_exo <- m1@Model@conditional.x
  pt_m1_full <- lav_pt_full(
    partable = pt_m1, strict_exo = strict_exo,
    free = TRUE, start = TRUE
  )
  pt_m1_extended <- lav_pt_merge(pt_m1, pt_m1_full,
    remove_duplicated = TRUE, warn = FALSE
  )

  # the data and sample statistics slots are reused: keep the order of the
  # observed variables
  pt_m1_extended <- lav_pt_keep_ov_order(pt_m1_extended, m1)

  # remove most columns
  pt_m1_extended$start <- NULL # new in 0.6-4! (otherwise, they are used)
  pt_m1_extended$est <- NULL
  pt_m1_extended$se <- NULL

  # in addition, use 'NA' for free parameters in ustart column
  free_par_idx <- which(pt_m1_extended$free > 0L)
  pt_m1_extended$ustart[free_par_idx] <- as.numeric(NA)

  # `extend' PT.M0 partable to include all `fixed-to-zero parameters'
  pt_m0_full <- lav_pt_full(
    partable = pt_m0, strict_exo = strict_exo,
    free = TRUE, start = TRUE
  )
  pt_m0_extended <- lav_pt_merge(pt_m0, pt_m0_full,
    remove_duplicated = TRUE, warn = FALSE
  )
  # remove most columns, but not 'est'
  pt_m0_extended$ustart <- NULL
  pt_m0_extended$start <- NULL
  pt_m0_extended$se <- NULL


  # FIXME:
  # - check if H0 does not contain additional parameters...

  options_1$optim.method <- "none"
  options_1$optim.force.converged <- TRUE
  options_1$baseline <- FALSE
  options_1$fit.by.level <- FALSE
  options_1$h1 <- TRUE # needed after all (yuan.benter.mplus)
  options_1$start <- pt_m0_extended # new in 0.6!
  m10 <- lavaan(
    model = pt_m1_extended,
    slot_options = options_1,
    slot_sample_stats = m1@SampleStats,
    slot_data = m1@Data,
    slot_cache = m1@Cache,
    verbose = FALSE
  )

  m10
}

# compute the `A' matrix: the jacobian of the constraint function a(\delta)
# (see Satorra 2000)
#
# stat_idx: the positions of the statistics (the rows of delta) of m1 in m0:
# their order may be different (see lav_test_diff_stat_idx())
#
lav_test_diff_a <- function(m1, m0, method = "delta", reference = "H1",
                            stat_idx = lav_test_diff_stat_idx(m1, m0)) {
  # FIXME!!!!

  af <- NULL
  if (method == "exact") {
    if (reference == "H1") {
      af <- lav_test_diff_af_h1(m1 = m1, m0 = m0)
      if (is.null(af)) {
        method <- "delta"
      }
      xx <- m1@optim$x
      # ceq.simple: one value for each row of the information matrix
      if (m1@Model@ceq.simple.only) {
        xx <- drop(m1@Model@ceq.simple.K %*% xx)
      }
    } else { # evaluate under H0
      lav_msg_stop(gettext("not ready yet"))
      # af <- .test_compute_partable_A_diff_h0(m1 = m1, m0 = m0)
      xx <- m0@optim$x
    }
  }

  if (!is.null(af)) {
    m_a <- try(lav_func_jacobian_complex(func = af, x = xx), silent = TRUE)
    if (inherits(m_a, "try-error")) {
      m_a <- lav_func_jacobian_simple(func = af, x = xx)
    }
    # take into account equality constraints m1 (as for "delta" below)
    eq_basis_m1 <- lav_con_eq_basis(m1@Model)
    if (!is.null(eq_basis_m1)) {
      m_a <- m_a %*% eq_basis_m1
    }
  } else if (method == "delta") {
    # use a numeric approximation of `A'
    delta1_list <- lav_model_delta(m1@Model)
    delta0_list <- lav_model_delta(m0@Model)
    # two-level ML: use the unconditional statistics, so that the result does
    # not depend on conditional.x
    if (m1@Model@multilevel && m1@Model@conditional.x &&
        m1@Model@estimator == "ML") {
      delta1_list <- lav_model_delta_cond2uncond(
        delta = delta1_list, lavimplied = m1@implied, lavmodel = m1@Model
      )
      delta0_list <- lav_model_delta_cond2uncond(
        delta = delta0_list, lavimplied = m0@implied, lavmodel = m0@Model
      )
    }
    delta1 <- do.call(rbind, delta1_list)
    delta0 <- do.call(rbind, delta0_list)
    delta0 <- delta0[stat_idx, , drop = FALSE]

    # take into account equality constraints m0
    # note: delta has one column per non-collapsed free parameter; the basis
    # K maps it to the constrained space, so we post-multiply by K (NOT t(K))
    eq_basis_m0 <- lav_con_eq_basis(m0@Model)
    if (!is.null(eq_basis_m0)) {
      delta0 <- delta0 %*% eq_basis_m0
    }

    # take into account equality constraints m1
    eq_basis_m1 <- lav_con_eq_basis(m1@Model)
    if (!is.null(eq_basis_m1)) {
      delta1 <- delta1 %*% eq_basis_m1
    }

    # H <- solve(t(Delta1) %*% Delta1) %*% t(Delta1) %*% Delta0
    h <- MASS::ginv(delta1) %*% delta0
    m_a <- t(lav_mat_ortho_complement(h))
  }

  m_a
}


# the positions of the statistics of m1 (the rows of delta) in m0: the order of
# the observed variables, and so of their moments, may be different
#
# uncond: two-level ML: the unconditional statistics, as in lav_test_diff_a()
lav_test_diff_stat_idx <- function(m1, m0, uncond = TRUE) {
  stat_names <- function(object) {
    if (uncond && object@Model@estimator == "ML") {
      object <- lav_residuals_uncond_2l_object(object)
    }
    out <- lav_inspect_delta_rownames(object)
    unlist(lapply(seq_along(out), function(g) {
      # y1 ~~ y2 is the same as y2 ~~ y1
      nm <- vapply(strsplit(out[[g]], "~~", fixed = TRUE), function(x) {
        paste(sort(x), collapse = "~~")
      }, character(1L))
      # two levels: the first level, and the second one
      paste(g, nm, stats::ave(seq_along(nm), nm, FUN = seq_along))
    }))
  }
  out <- match(stat_names(m1), stat_names(m0))
  if (anyNA(out)) {
    lav_msg_stop(gettext(
      "the models are not based on the same observed variables."))
  }
  out
}

# the constraint function a(x) for the free parameters of H1 (m1), such that
# a(x) = 0 under H0 (m0)
#
# The order of the parameters, and even the (p)labels, may be different in the
# two models: look up every parameter of H0 in H1. Then a(x) contains
#   - the == constraints of H0, as a function of the parameters of H1
#   - the parameters that are free in H1, but fixed in H0
#   - the parameters that share a single free parameter in H0 (ceq.simple)
#
# Constraints that also hold in H1 do no harm: they have no effect in the
# (constrained) parameter space of H1.
#
# Returns NULL if a parameter is free in H0, but fixed in H1 (for example the
# latent means, if the intercepts are equal across groups): H0 is then not a
# restriction of the parameters of H1, and such a function does not exist.
lav_test_diff_af_h1 <- function(m1, m0) {
  pt_m0 <- parTable(m0)
  pt_m1 <- parTable(m1)

  # select .p*. parameters only
  pt_m0 <- pt_m0[grep(".p", pt_m0$plabel, fixed = TRUE), ]
  pt_m1 <- pt_m1[grep(".p", pt_m1$plabel, fixed = TRUE), ]

  # check if parameter space is the same
  if (nrow(pt_m0) != nrow(pt_m1)) {
    lav_msg_stop(gettext(
      "unconstrained parameter set is not the same in m0 and m1"))
  }

  # the block is the combination of the group and the level (use the number:
  # the labels may differ); the order of the variables in a covariance is
  # arbitrary
  par_key <- function(pt) {
    swap <- pt$op == "~~" & pt$lhs > pt$rhs
    paste(ifelse(swap, pt$rhs, pt$lhs), pt$op, ifelse(swap, pt$lhs, pt$rhs),
          if (is.null(pt$block)) 1L else pt$block, sep = "\r")
  }
  p1_idx <- match(par_key(pt_m0), par_key(pt_m1))
  if (anyNA(p1_idx)) {
    i <- which(is.na(p1_idx))[1L]
    lav_msg_stop(gettextf(
      "parameter in H0 not found in H1: %s",
      paste0(pt_m0$lhs[i], " ", pt_m0$op[i], " ", pt_m0$rhs[i],
             " (block = ", pt_m0$block[i], ")")
    ))
  }

  # for each parameter of H0: the number of the free parameter in H0, and in
  # H1. Under ceq.simple, parameters of H1 may have the same number, but the
  # information matrix has a row for each
  free0 <- pt_m0$free
  free1 <- pt_m1$free
  if (m1@Model@ceq.simple.only) {
    free1[free1 > 0L] <- seq_len(sum(free1 > 0L))
  }
  free1 <- free1[p1_idx]

  idx <- which(free0 > 0L & free1 == 0L)
  if (length(idx) > 0L) {
    lav_msg_warn(gettextf(
      "a_method = %1$s is not available: a fixed parameter in H1 is free in H0
       (%2$s); using a_method = %3$s instead.", dQuote("exact"),
      paste(pt_m0$lhs[idx[1L]], pt_m0$op[idx[1L]], pt_m0$rhs[idx[1L]]),
      dQuote("delta")))
    return(NULL)
  }

  # free in H1, but fixed in H0
  fixed_idx <- which(free0 == 0L & free1 > 0L)
  # free in H0, but equal to the first one with the same number
  first_idx <- match(free0, free0)
  equal_idx <- which(free0 > 0L & first_idx != seq_along(free0))
  # the free parameters of H0
  unique_idx <- which(free0 > 0L & !duplicated(free0))

  ceq_function <- m0@Model@ceq.function
  has_ceq <- !is.null(formals(ceq_function))

  function(x) {
    # the values of the parameters that are free in H1, in the order of H0
    value <- rep(x[1L] * 0, length(free1))
    value[free1 > 0L] <- x[free1]

    out <- c(value[fixed_idx] - pt_m0$ustart[fixed_idx],
             value[equal_idx] - value[first_idx[equal_idx]])
    if (has_ceq) {
      x0 <- rep(x[1L] * 0, max(free0))
      x0[free0[unique_idx]] <- value[unique_idx]
      out <- c(ceq_function(x0), out)
    }
    out
  }
}
