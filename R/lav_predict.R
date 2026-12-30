# lavPredict() contains a collection of `predict' methods
# the unifying theme is that they all rely on the (unknown, to be estimated)
# or (known, apriori specified) values for the latent variables
#
# lv: latent variables (aka `factor scores')
# ov: predict linear part of y_i
#
# - YR 11 June 2013: first version, in order to get factor scores for the
#                    categorical case
# - YR 12 Jan 2014: refactoring + lav_predict_fy (to be used by estimator MML)
#
# - YR 25 Mar 2025: transformed factor scores (correlation-preserving)

# overload standard R function `predict'
setMethod(
  "predict", "lavaan",
  function(object, newdata = NULL, ...) {
    dotdotdot <- list(...)
    if (length(dotdotdot) > 0L) {
      for (j in seq_along(dotdotdot)) {
        lav_msg_warn(gettextf(
          "Unknown argument %s for %s", sQuote(names(dotdotdot)[j]),
          sQuote("predict"))
        )
      }
    }
    lavPredict(
      object = object, newdata = newdata, type = "lv", method = "EBM",
      fsm = FALSE, rel = FALSE, optim_method = "newton"
    )
  }
)

# efaList version
lav_efalist_predict <- function(object, ...) {
  # kill object$loadings if present
  object[["loadings"]] <- NULL

  if (length(object) == 1L) {
    # unlist
    object <- object[[1]]
  } else {
    # use the 'last' one per default
    object <- object[[length(object)]]
  }

  predict(object, ...)
}

# public function
lavPredict <- function(object, newdata = NULL, # keep order of predict(), 0.6-7 # nolint
                       type = "lv", method = "EBM", transform = FALSE,
                       se = "none", acov = "none", label = TRUE, fsm = FALSE,
                       mdist = FALSE, rel = FALSE,
                       append_data = FALSE, assemble = FALSE, # or TRUE?
                       level = 1L, optim_method = "newton", eta = NULL,
                       parallel = c("auto", "no", "multicore", "snow"),
                       ncpus = NULL, cl = NULL,
                       drop_list_single_group = TRUE,
                       mdist_draws = 2000L,
                       eap_args = list(),
                       local_independence = FALSE,
                      ...) {
  dotdotdot <- list(...)
  lav_adapt_func(environment(), dotdotdot, NULL)

  parallel <- match.arg(parallel)

  # catch efaList objects (before the object checks below, which need a
  # single lavaan object)
  if (inherits(object, "efaList")) {
    # kill object$loadings if present
    object[["loadings"]] <- NULL
    if (length(object) == 1L) {
      # unlist
      object <- object[[1]]
    } else {
      # use the 'last' one per default
      object <- object[[length(object)]]
    }
  }

  stopifnot(inherits(object, "lavaan"))

  # check object
  object <- lav_object_check_version(object)
  lav_object_casewise_check(object, gettext("lavPredict()"), rv_too = FALSE)
  lavmodel <- object@Model
  lavdata <- object@Data
  lavsamplestats <- object@SampleStats
  lavh1 <- object@h1
  lavimplied <- object@implied
  lavpartable <- object@ParTable

  # random slopes? use the dedicated empirical Bayes route:
  # - level = 2: posterior means of the between latent variables
  #   (including the random slopes); se = "standard" gives the
  #   posterior standard deviations
  # - level = 1: within factor scores, conditional on the posterior
  #   means of the cluster-level random effects (exact posterior means)
  if (lav_model_rs_flag(lavmodel)) {
    if (!lav_keyword_canonical(type) %in%
        c("latent", "lv", "factor", "factor.score", "factorscore")) {
      lav_msg_stop(gettext(
        "for models with random slopes, only type = \"lv\" is
         supported (for now)."))
    }
    if (!tolower(method) %in% c("ebm", "regression")) {
      lav_msg_stop(gettext(
        "for models with random slopes, only method = \"EBM\" is
         supported (the posterior means)."))
    }
    if (!is.null(newdata)) {
      lav_msg_stop(gettext(
        "newdata is not supported (yet) for models with random
         slopes."))
    }
    if (fsm || mdist || rel || transform || append_data) {
      lav_msg_stop(gettext(
        "the fsm/mdist/rel/transform/append_data options are not
         supported (yet) for models with random slopes."))
    }
    # acov implies se (as elsewhere); the full posterior covariance matrix
    # of the between-level scores is not returned (only the posterior
    # standard deviations)
    acov_flag <- !is.null(acov) && acov != "none"
    se_flag <- (!is.null(se) && se != "none") || acov_flag
    if (acov_flag) {
      lav_msg_warn(gettext(
        "the full sampling covariance matrix (acov) of the factor scores
         is not available (yet) for models with random slopes; only the
         standard errors (se) are returned."))
    }
    if (se_flag && level == 1L) {
      lav_msg_stop(gettext(
        "standard errors for the level-1 factor scores are not
         available (yet) for models with random slopes."))
    }
    eb <- lav_mvn_cl_rs_eb(
      lavmodel = lavmodel, lavdata = lavdata,
      lavcache = object@Cache, se = se_flag
    )
    if (level == 2L) {
      out1 <- eb$l2
      se1 <- eb$se2
    } else {
      out1 <- eb$l1
      se1 <- NULL
    }
    if (!label) {
      colnames(out1) <- NULL
    }
    class(out1) <- c("lavaan.matrix", "matrix")
    if (!drop_list_single_group) {
      out1 <- list(out1)
      if (!is.null(se1)) {
        se1 <- list(se1)
      }
    }
    if (se_flag) {
      attr(out1, "se") <- se1
    }
    return(out1)
  }

  # warn if the model does not contain any 'regular' latent variables, or
  # composites
  if (length(lav_object_vnames(lavpartable, "lv.regular")) == 0L &&
        length(lav_object_vnames(lavpartable, "lv.composite")) == 0L) {
    lav_msg_warn(gettextf("fitted model does not contain regular
    (i.e., measured) latent variables; the matrix of factor scores may
    contain no columns"))
  }

  res <- lav_predict_internal(
    lavmodel = lavmodel, lavdata = lavdata,
    lavsamplestats = lavsamplestats, lavimplied = lavimplied, lavh1 = lavh1,
    lavpartable = lavpartable, newdata = newdata, type = type, method = method,
    transform = transform, se = se, acov = acov, label = label,
    fsm = fsm, rel = rel,
    mdist = mdist, append_data = append_data, assemble = assemble,
    level = level, optim_method = optim_method, eta = eta,
    parallel = parallel, ncpus = ncpus, cl = cl,
    drop_list_single_group = drop_list_single_group,
    mdist_draws = mdist_draws,
    eap_args = eap_args,
    local_independence = isTRUE(local_independence)
  )

  res
}

# internal version, to be used if lavobject does not exist yet
lav_predict_internal <- function(lavmodel = NULL,
                               lavdata = NULL,
                               lavsamplestats = NULL,
                               lavh1 = NULL,
                               lavimplied = NULL,
                               lavpartable = NULL,
                               # standard options
                               newdata = NULL, # keep order of predict(), 0.6-7
                               type = "lv", method = "EBM", transform = FALSE,
                               se = "none", acov = "none", label = TRUE,
                               fsm = FALSE, rel = FALSE,
                               mdist = FALSE,
                               append_data = FALSE, assemble = FALSE, # or TRUE?
                               level = 1L, optim_method = "newton", eta = NULL,
                               parallel = "no", ncpus = NULL, cl = NULL,
                               drop_list_single_group = TRUE,
                               mdist_draws = 2000L,
                               eap_args = list(),
                               local_independence = FALSE) {
  # Delta-augmented ML correlation mode: absorb the free ~*~ scales
  # into the measurement part (LAMBDA/THETA/NU), so that the whole
  # prediction machinery operates on raw-metric model matrices that
  # match the raw-metric data and implied moments (idempotent no-op
  # otherwise)
  lavmodel <- lav_model_delta_absorb(lavmodel)

  # two-level models: always use the conditional.x = FALSE representation
  lavpta <- lav_pt_attributes(lavpartable)
  tmp <- lav_predict_2l_uncond(
    lavmodel = lavmodel, lavdata = lavdata, lavimplied = lavimplied,
    lavpta = lavpta
  )
  lavmodel <- tmp$lavmodel
  lavdata <- tmp$lavdata
  lavimplied <- tmp$lavimplied

  # type (case-insensitive; dots and underscores are interchangeable)
  type <- lav_keyword_canonical(type)
  if (type %in% c("latent", "lv", "factor", "factor.score", "factorscore")) {
    type <- "lv"
  } else if (type %in% c("ov", "yhat")) {
    type <- "yhat"
  } else if (type %in% c("residuals", "resid", "error")) {
    type <- "resid"
  }

  # two-level models with ordered variables: the (joint) posterior of the
  # latent variables of both levels is not available (yet)
  if (lavmodel@categorical && lavdata@nlevels > 1L) {
    lav_msg_stop(gettext(
      "lavPredict() is not available (yet) for two-level models with ordered
      (categorical) variables."))
  }

  # two-level models: the predicted values are based on the scores of both
  # levels, see lav_predict_yhat_2l()
  if (lavdata@nlevels > 1L && type %in% c("yhat", "resid", "fy")) {
    if (mdist) {
      lav_msg_stop(gettextf(
        "for two-level models, %1$s is only available if %2$s.",
        "mdist = TRUE", "type = \"lv\""))
    }
    if (!is.null(eta)) {
      lav_msg_stop(gettextf(
        "the %s argument is not available (yet) for two-level models.",
        "eta="))
    }
    if (type == "fy" && level > 1L) {
      lav_msg_stop(gettextf(
        "for two-level models, %1$s is only available if %2$s.",
        "type = \"fy\"", "level = 1"))
    }
  }

  # if resid, not for categorical, unless mdist = TRUE: in that case the
  # expected residuals of the latent responses are computed by Monte Carlo
  # integration (Mansolf & Reise, 2017; see lav_predict_mdist_cat)
  if (type == "resid" && lavmodel@categorical && !mdist) {
    lav_msg_stop(gettext(
      "casewise residuals not available if data is categorical
      (unless mdist = TRUE)"))
  }

  if (mdist && !type %in% c("lv", "yhat", "resid")) {
    lav_msg_stop(gettextf(
      "%1$s is only available if type is one of: %2$s.",
      "mdist = TRUE", "lv resid yhat"))
  }
  # (if there are only covariances, there are no dummies either)
  if (mdist && type != "resid" && lavdata@nlevels == 1L &&
      any(vapply(lavmodel@GLIST[names(lavmodel@GLIST) == "lambda"], ncol,
                 integer(1L)) == 0L)) {
    lav_msg_stop(gettextf(
      "if there are no latent variables in the model, %1$s is only available
      if %2$s.", "mdist = TRUE", "type = \"resid\""))
  }

  # append_data? check level
  if (append_data && level > 1L) {
    lav_msg_warn(gettext("append_data not available if level > 1L"))
    append_data <- FALSE
  }

  # mdist? -> fsm = TRUE (continuous data only; for categorical data the
  # distances are computed by Monte Carlo integration, and no factor score
  # matrix is involved)
  mdist_cat_flag <- mdist && lavmodel@categorical
  fsm_user <- fsm
  if (mdist && !mdist_cat_flag) {
    fsm <- TRUE
  }
  # two-level models: the coefficients of the ML or the transformed scores are
  # not the same for all the clusters
  if (fsm && lavdata@nlevels > 1L &&
      (transform || tolower(method) %in% c("ml", "bartlett", "bartlet"))) {
    if (fsm_user) {
      lav_msg_warn(gettextf(
        "for two-level models, there is no single factor score matrix if %1$s
        or %2$s; the %3$s argument is ignored.",
        "method = \"ML\"", "transform = TRUE", "fsm="))
    }
    fsm <- FALSE
  }

  # se?
  if (acov != "none") {
    se <- acov # acov implies se
  }
  if (se != "none") {
    if (is.logical(se) && se) {
      se <- "standard"
      if (acov != "none") {
        acov <- se # reverse-imply upstream
      }
    }
    if (type != "lv") {
      lav_msg_stop(gettext("standard errors only available if type = \"lv\""))
    }
    # NOTE: for transformed (correlation-preserving) factor scores, the
    # standard errors are those of the transformed scores; see
    # compute_fscov() in lav_predict_eta_normal() (continuous data) and the
    # delta-method expression in lav_predict_eta_ebm_ml() (categorical data)
    # NOTE: for categorical data, the standard errors are computed in
    # lav_predict_eta_ebm_ml() from the curvature of the (EBM/ML) objective at
    # the optimum, and so differ from one response pattern to the next.
    # if(lavdata@missing %in% c("ml", "ml.x")) {
    #    se <- acov <- "none"
    #    warning("lavaan WARNING: standard errors not
    #                 available (yet) for missing data + fiml")
    # }
  }

  # need full data set supplied
  if (is.null(newdata)) {
    # use internal copy:
    if (lavdata@data.type != "full") {
      lav_msg_stop(gettext(
        "sample statistics were used for fitting and newdata is empty"))
    } else if (is.null(lavdata@X[[1]])) {
      lav_msg_stop(gettext("no local copy of data; FIXME!"))
    } else {
      data_obs <- lavdata@X
      ov_names <- lavdata@ov.names
    }
    exo <- lavdata@eXo
  } else {
    if (NROW(newdata) == 0L) {
      lav_msg_stop(gettext("newdata has no rows."))
    }
    ov <- lavdata@ov
    # for multilevel models, the cluster variable must be present in
    # newdata, so that a fresh cluster structure (Lp) can be built
    if (lavdata@nlevels > 1L &&
        !all(lavdata@cluster %in% names(newdata))) {
      lav_msg_stop(gettextf(
        "newdata does not contain the cluster variable(s): %s",
        lav_msg_view(lavdata@cluster, "none")))
    }
    # ordered variables: use the categories of the original data (and
    # not the categories that are present in newdata) (issue #665)
    newdata <- lav_predict_recode_ordered(newdata = newdata, ov = ov)
    new_data <- lav_lavdata(
      data = newdata,
      group = lavdata@group,
      cluster = lavdata@cluster,
      ov_names = lavdata@ov.names,
      ov_names_x = lavdata@ov.names.x,
      ov_names_l = lavdata@ov.names.l,
      ordered = ov$name[ov$type == "ordered"],
      lavoptions = list(
        std.ov = lavdata@std.ov,
        group.label = lavdata@group.label,
        level.label = lavdata@level.label,
        missing = lavdata@missing,
        allow.empty.cell = TRUE
      ), # was FALSE before?
      allow_single_case = TRUE
    )
    # if ordered, check if number of levels is still the same (new in 0.6-7)
    if (lavmodel@categorical) {
      orig_ordered_idx <- which(lavdata@ov$type == "ordered")
      orig_ordered_lev <- lavdata@ov$nlev[orig_ordered_idx]
      match_new_idx <- match(
        lavdata@ov$name[orig_ordered_idx],
        new_data@ov$name
      )
      new_ordered_lev <- new_data@ov$nlev[match_new_idx]
      if (any(orig_ordered_lev - new_ordered_lev != 0)) {
        lav_msg_stop(
          gettext("mismatch number of categories for some ordered variables
                  in newdata compared to original data.")
        )
      }
    }
    data_obs <- new_data@X
    exo <- new_data@eXo
    ov_names <- new_data@ov.names

    # for multilevel models, replace lavdata by the freshly-built
    # newdata object: the downstream code needs the newdata cluster
    # structure (Lp), missing patterns (Mp) and dimensions (new in
    # 0.7-1); lavsamplestats is kept as-is (only used for the
    # model-implied quantities)
    if (lavdata@nlevels > 1L) {
      lavdata <- new_data
    }
  }

  # user-specified values for the latent variables: convert a matrix or a
  # vector to a list (one matrix per group); if newdata is given, the rows
  # of the matrix correspond to the (used) rows of newdata, and not to the
  # rows of the original data (issue #667)
  if (!is.null(eta) && type != "lv") {
    if (is.null(newdata)) {
      eta_case_idx <- lavdata@case.idx
    } else {
      eta_case_idx <- new_data@case.idx
    }
    eta <- lav_predict_eta_user(eta = eta, case_idx = eta_case_idx)
    eta <- lav_predict_eta_check(
      eta = eta, lavmodel = lavmodel, lv_names = lavpta$vnames$lv
    )
  }

  # categorical data + mdist: expected (squared) M-distances of the latent
  # responses, via Monte Carlo integration (Mansolf & Reise, 2017)
  if (mdist_cat_flag) {
    if (!type %in% c("lv", "resid", "yhat")) {
      lav_msg_stop(gettext(
        "mdist is only available if type is one of: lv resid yhat"))
    }
    if (level > 1L) {
      lav_msg_stop(gettext(
        "mdist with categorical data is not available if level > 1L"))
    }
    mdist_cat <- lav_predict_mdist_cat(
      lavmodel = lavmodel, lavdata = lavdata,
      lavsamplestats = lavsamplestats, lavimplied = lavimplied,
      lavpta = lavpta, data_obs = data_obs, exo = exo,
      type = type, method = method, ndraws = mdist_draws
    )
    # (squared metric, as in the continuous case)
    mdist_1 <- lapply(mdist_cat, "[[", "d2")
  }

  if (type == "lv") {
    if (!is.null(eta)) {
      lav_msg_warn(gettext("lvs will be predicted here;
                           supplying eta= has no effect"))
    }

    # post fit check (lv pd?)
    # ok <- lav_object_post_check(object)
    # if(!ok) {
    #    stop("lavaan ERROR: lavInspect(,\"post.check\") is not TRUE;
    #       factor scores can not be computed. See the WARNING message.")
    # }

    out <- lav_predict_eta(
      lavobject = NULL, lavmodel = lavmodel,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied, lavpta = lavpta,
      se = se, acov = acov, level = level,
      data_obs = data_obs, exo = exo, method = method,
      fsm = fsm, rel = rel, transform = transform, optim_method = optim_method,
      parallel = parallel, ncpus = ncpus, cl = cl,
      local_independence = local_independence,
      eap_args = eap_args, ml_inf = TRUE,
      fs_cov = mdist && lavdata@nlevels > 1L
    )
    fs_cov <- attr(out, "fs_cov") # two-level models

    # extract fsm here
    if (fsm) {
      fsm_1 <- attr(out, "fsm")
      fsm_all <- fsm_1 # including the dummies, needed for mdist
    }

  # extract rel here
  if (rel) {
    rel_1 <- attr(out, "rel")
  }

    # extract se here
    if (se != "none") {
      se_1 <- attr(out, "se")
      if (acov != "none") {
        acov_1 <- attr(out, "acov")
      }
    }

    # remove dummy lv? (removes attr!)
    out <- lapply(seq_len(lavdata@ngroups), function(g) {
      # determine block
      b <- lav_predict_block_idx(lavdata, g, level)
      lv_idx <- c(
        lavmodel@ov.y.dummy.lv.idx[[b]],
        lavmodel@ov.x.dummy.lv.idx[[b]]
      )
      ret <- out[[g]]
      if (length(lv_idx) > 0L) {
        ret <- out[[g]][, -lv_idx, drop = FALSE]
      }
      ret
    })

    # we need to remove the dummy's before we transform
    # (update 0.6-20: no longer needed... as transform happens internally)
    if (fsm) {
      fsm_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
        # determine block
        b <- lav_predict_block_idx(lavdata, g, level)
        lv_idx <- c(
          lavmodel@ov.y.dummy.lv.idx[[b]],
          lavmodel@ov.x.dummy.lv.idx[[b]]
        )
        # keep the columns of all the observed variables: the scores may also
        # depend on the observed variables in the structural part
        ret <- fsm_1[[g]]
        if (length(lv_idx) > 0L && !is.null(ret)) {
          ret <- ret[-lv_idx, , drop = FALSE]
        }
        # conditional.x: this is the coefficient matrix given the covariates;
        # add the columns of the covariates
        if (lavmodel@conditional.x && !is.null(ret)) {
          ret <- cbind(ret, lav_predict_fsm_x(
            fsm = ret, lavmodel = lavmodel, lavimplied = lavimplied, b = b
          ))
        }
        ret
      })
    }

#   # new in 0.6-16
#   # we assume the dummy lv's have already been removed
#     if (transform) {
#       # VETA <- lav_model_veta(lavmodel = lavmodel, remove.dummy.lv = TRUE)
#       EETA <- lav_model_eeta(
#         lavmodel = lavmodel,
#         lavsamplestats = lavsamplestats, remove.dummy.lv = TRUE
#       )
#       # compute transformation matrix
#       if (tolower(method) %in% c("ebm", "regression")) {
#         tmat <- lav_predict_tmat_green(lavmodel = lavmodel,
#                                        lavimplied = lavimplied)
#       } else {
#         tmat <- lav_predict_tmat_det(lavmodel = lavmodel,
#                                      lavimplied = lavimplied)
#       }
#
#       # update fsm_1
#       if (fsm) {
#         fsm_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
#           # determine block
#           if (lavdata@nlevels == 1L) {
#             b <- g
#           } else {
#             b <- (g - 1) * lavdata@nlevels + level
#           }
#           ret <- tmat[[b]] %*% fsm_1[[g]]
#           ret
#         })
#       }
#
#       out <- lapply(seq_len(lavdata@ngroups), function(g) {
#         # determine block
#         if (lavdata@nlevels == 1L) {
#           b <- g
#         } else {
#           b <- (g - 1) * lavdata@nlevels + level
#         }
#
#         FS.centered <- scale(out[[g]], center = TRUE, scale = FALSE)
#         #FS.cov <- crossprod(FS.centered) / nrow(FS.centered)
#         #FS.cov.inv <- try(solve(FS.cov), silent = TRUE)
#         #if (inherits(FS.cov.inv, "try-error")) {
#         #  lav_msg_warn(
#         #    gettext("could not invert (co)variance matrix of factor scores;
#         #            returning original factor scores."))
#         #  return(out[[g]])
#         #}
#         #fs.inv.sqrt <- lav_mat_sym_sqrt(FS.cov.inv)
#         #veta.sqrt <- lav_mat_sym_sqrt(VETA[[g]])
#         #tmp <- FS.centered %*% fs.inv.sqrt %*% veta.sqrt
#         tmp <- FS.centered %*% t(tmat[[b]])
#         ret <- t(t(tmp) + drop(EETA[[g]]))
#
#         ret
#       })
#     }

    # new in 0.6-17
    if (mdist && lavdata@nlevels > 1L) {
      mdist_1 <- lav_predict_mdist_2l(
        fs = out, fs_cov = fs_cov, lavmodel = lavmodel, lavdata = lavdata,
        lavsamplestats = lavsamplestats, level = level
      )
    } else if (mdist && !mdist_cat_flag) {
      veta <- lav_model_veta(lavmodel = lavmodel, remove_dummy_lv = TRUE)
      eeta <- lav_model_eeta(
        lavmodel = lavmodel,
        lavsamplestats = lavsamplestats, remove_dummy_lv = TRUE
      )
      # under conditional.x, lavimplied has no joint 'cov'; the relevant Sigma
      # is Cov(y|x) = res.cov (partial matching would wrongly pick cov.x), and
      # the variance of the conditional means E(ETA|x) must be added
      if (lavmodel@conditional.x) {
        implied_cov <- lavimplied$res.cov
        vetax <- lav_model_vetax(lavmodel = lavmodel, remove_dummy_lv = TRUE)
      } else {
        implied_cov <- lavimplied$cov
      }
      mdist_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
        # determine block
        b <- lav_predict_block_idx(lavdata, g, level)
        # only the rows of the 'regular' latent variables, but the columns of
        # all the observed variables (including the covariates)
        a <- fsm_all[[g]]
        lv_idx <- c(
          lavmodel@ov.y.dummy.lv.idx[[b]],
          lavmodel@ov.x.dummy.lv.idx[[b]]
        )
        if (length(lv_idx) > 0L) {
          a <- a[-lv_idx, , drop = FALSE]
        }
        fs_cov <- a %*% implied_cov[[b]] %*% t(a)
        if (lavmodel@conditional.x) {
          fs_cov <- fs_cov + veta[[b]] - vetax[[b]]
        }
        # (squared) Mahalanobis distance
        lav_predict_mdist_d2(t(t(out[[g]]) - drop(eeta[[b]])), fs_cov)
      })
      if (anyNA(unlist(data_obs))) {
        mdist_1 <- lav_predict_mdist_mi(
          mdist = mdist_1, type = "lv", pred = out,
          lavmodel = lavmodel, lavdata = lavdata,
          lavsamplestats = lavsamplestats, lavimplied = lavimplied,
          lavpta = lavpta, data_obs = data_obs, exo = exo, method = method,
          transform = transform, sigma = implied_cov, mean_1 = eeta,
          var_x = if (lavmodel@conditional.x) Map(`-`, veta, vetax)
        )
      }
    }

    # (two-level models: a matrix; the dummies are the last columns)
    if (rel) {
      rel_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
        if (lavdata@nlevels > 1L) {
          rel_1[[g]][, seq_len(ncol(out[[g]])), drop = FALSE]
        } else if (!is.null(rel_1[[g]])) {
          rel_1[[g]][seq_len(ncol(out[[g]]))]
        }
      })
    }

    # append original/new data? (also remove attr)
    if (append_data && level == 1L) {
      out <- lapply(seq_len(lavdata@ngroups), function(g) {
        ret <- cbind(out[[g]], data_obs[[g]])
        ret
      })
    }

    if (se != "none") {
      se_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
        # determine block
        b <- lav_predict_block_idx(lavdata, g, level)
        lv_idx <- c(
          lavmodel@ov.y.dummy.lv.idx[[b]],
          lavmodel@ov.x.dummy.lv.idx[[b]]
        )
        ret <- se_1[[g]]
        if (length(lv_idx) > 0L) {
          ret <- se_1[[g]][, -lv_idx, drop = FALSE]
        }
        ret
      })
      if (acov != "none") {
        acov_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
          # determine block
          b <- lav_predict_block_idx(lavdata, g, level)
          lv_idx <- c(
            lavmodel@ov.y.dummy.lv.idx[[b]],
            lavmodel@ov.x.dummy.lv.idx[[b]]
          )
          ret <- acov_1[[g]]
          if (length(lv_idx) > 0L) {
            if (is.matrix(acov_1[[g]])) {
              ret <- acov_1[[g]][-lv_idx, -lv_idx, drop = FALSE]
            } else if (is.list(acov_1[[g]])) {
              ret <- lapply(acov_1[[g]], function(x) {
                ret <- x[-lv_idx, -lv_idx, drop = FALSE]
                ret
              })
            }
          }
          ret
        })
      } # acov
    } # se

    # label?
    if (label) {
      for (g in seq_len(lavdata@ngroups)) {
        gg <- lav_predict_block_idx(lavdata, g, level)

        if (append_data) {
          colnames(out[[g]]) <- c(
            lavpta$vnames$lv[[gg]],
            ov_names[[g]]
          ) # !not gg
        } else {
          colnames(out[[g]]) <- lavpta$vnames$lv[[gg]]
        }

        if (fsm && !is.null(fsm_1[[g]])) {
          # the names of the observed variables of this block, in the order of
          # the model matrices
          mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)[[gg]]
          mm_names <- lavmodel@dimNames[mm_idx]
          names(mm_names) <- names(lavmodel@GLIST)[mm_idx]
          fsm_ov <- mm_names$lambda[[1L]]
          if (lavmodel@conditional.x) {
            fsm_ov <- c(fsm_ov, mm_names$gamma[[2L]])
          }
          dimnames(fsm_1[[g]]) <- list(lavpta$vnames$lv[[gg]], fsm_ov)
        }

        if (se != "none") {
          if (!is.null(se_1[[g]])) {
            colnames(se_1[[g]]) <- lavpta$vnames$lv[[gg]]
          }
        }

        if (rel) {
          if (is.matrix(rel_1[[g]])) {
            colnames(rel_1[[g]]) <- lavpta$vnames$lv[[gg]]
          } else if (!is.null(rel_1[[g]])) {
            names(rel_1[[g]]) <- lavpta$vnames$lv[[gg]]
          }
        }

        if (acov != "none") {
          if (is.null(acov_1[[g]])) {
            # skip
          } else if (is.matrix(acov_1[[g]])) {
            dimnames(acov_1[[g]]) <- list(
              lavpta$vnames$lv[[gg]],
              lavpta$vnames$lv[[gg]]
            )
          } else if (is.list(acov_1[[g]])) {
            acov_1[[g]] <- lapply(acov_1[[g]], function(x) {
              dimnames(x) <- list(
                lavpta$vnames$lv[[gg]],
                lavpta$vnames$lv[[gg]]
              )
              x
            })
          }
        }
      } # g

      # group.labels
      if (lavdata@ngroups > 1L) {
        names(out) <- lavdata@group.label
        if (se != "none") {
          names(se_1) <- lavdata@group.label
        }
        if (rel && lavdata@nlevels > 1L) {
          names(rel_1) <- lavdata@group.label
        }
        if (acov != "none") {
          names(acov_1) <- lavdata@group.label
        }
      }
    } # label

    # yhat: estimated value for the observed indicators, given (estimated)
    # factor scores
    # resid: y - yhat
  } else if (type %in% c("yhat", "resid")) {
    resid_flag <- type == "resid"
    if (resid_flag && mdist_cat_flag) {
      # categorical data: the expected casewise residuals of the latent
      # responses (a by-product of the Monte Carlo integration)
      out <- lapply(mdist_cat, "[[", "resid")
    } else {
      out <- lav_predict_yhat(
        lavobject = NULL, lavmodel = lavmodel,
        lavdata = lavdata, lavsamplestats = lavsamplestats,
        lavimplied = lavimplied, lavpta = lavpta,
        data_obs = data_obs, exo = exo,
        eta = eta, method = method, optim_method = optim_method,
        fsm = fsm, level = level,
        resid_flag = resid_flag,
        local_independence = local_independence
      )
      if (fsm) {
        fsm_1 <- attr(out, "fsm")
      }
    }

    # label?
    if (label) {
      out <- lav_predict_yhat_label(
        out = out, lavdata = lavdata, lavpta = lavpta, level = level
      )
    }

    # mdist
    if (mdist && !mdist_cat_flag) {
      lavmodel <- lav_predict_exo_dummies(lavmodel = lavmodel, lavpta = lavpta)
      mm_lambda <- lav_predict_yhat_slopes(
        lavmodel = lavmodel, lavsamplestats = lavsamplestats, exo = exo
      )
      ey <- lav_model_ey(lavmodel = lavmodel, lavsamplestats = lavsamplestats)
      # under conditional.x, lavimplied has no joint 'cov'; the relevant Sigma
      # is Cov(y|x) = res.cov (partial matching would wrongly pick cov.x)
      implied_cov <- if (lavmodel@conditional.x) {
        lavimplied$res.cov
      } else {
        lavimplied$cov
      }
      # no latent variables: the predicted values are the observed values, see
      # lav_predict_mdist_path()
      path_idx <- integer(0L)
      if (!lavmodel@conditional.x) {
        path_idx <- which(vapply(seq_len(lavdata@ngroups), function(g) {
          ncol(mm_lambda[[g]]) == length(lavmodel@ov.y.dummy.lv.idx[[g]]) +
            length(lavmodel@ov.x.dummy.lv.idx[[g]])
        }, logical(1L)))
      }
      mdist_1 <- lapply(seq_len(lavdata@ngroups), function(g) {
        sigma <- implied_cov[[g]]
        if (type == "yhat" && g %in% path_idx) {
          # (the predicted values of the other variables are their means)
          ov_idx <- c(lavmodel@ov.y.dummy.ov.idx[[g]],
                      lavmodel@ov.x.dummy.ov.idx[[g]])
          sigma[-ov_idx, ] <- 0
          sigma[, -ov_idx] <- 0
          return(lav_predict_mdist_d2(
            t(t(out[[g]]) - drop(ey[[g]])), sigma
          ))
        }
        if (g %in% path_idx) {
          return(lav_predict_mdist_path(
            y = data_obs[[g]], mean_1 = ey[[g]], sigma = sigma,
            x_idx = lavmodel@ov.x.dummy.ov.idx[[g]]
          ))
        }
        la <- mm_lambda[[g]]
        if (type == "resid") {
          return(lav_predict_mdist_resid(
            resid = out[[g]], sigma = sigma, lambda = la,
            x_idx = lavmodel@ov.x.dummy.ov.idx[[g]]
          ))
        }
        # (the dummies have their observed values)
        fsm_g <- fsm_1[[g]]
        lv_idx <- c(lavmodel@ov.y.dummy.lv.idx[[g]],
                    lavmodel@ov.x.dummy.lv.idx[[g]])
        fsm_g[lv_idx, ] <- 0
        fsm_g[cbind(lv_idx, c(lavmodel@ov.y.dummy.ov.idx[[g]],
                              lavmodel@ov.x.dummy.ov.idx[[g]]))] <- 1
        laa <- la %*% fsm_g
        omega_e <- laa %*% sigma %*% t(laa)
        if (lavmodel@conditional.x) {
          # add the variance of the conditional means E(Y|x)
          slopes <- lavimplied$res.slopes[[g]]
          omega_e <- omega_e +
            slopes %*% lavimplied$cov.x[[g]] %*% t(slopes)
        }
        lav_predict_mdist_d2(t(t(out[[g]]) - drop(ey[[g]])), omega_e)
      })
      if (type == "yhat" && anyNA(unlist(data_obs))) {
        mdist_1 <- lav_predict_mdist_mi(
          mdist = mdist_1, type = type, pred = out,
          lavmodel = lavmodel, lavdata = lavdata,
          lavsamplestats = lavsamplestats, lavimplied = lavimplied,
          lavpta = lavpta, data_obs = data_obs, exo = exo, method = method,
          sigma = implied_cov, mean_1 = ey,
          var_x = if (lavmodel@conditional.x) {
            Map(function(s, v) s %*% v %*% t(s), lavimplied$res.slopes,
                lavimplied$cov.x)
          }
        )
      }
    }


    # density for each observed item, given (estimated) factor scores
  } else if (type == "fy") {
    out <- lav_predict_fy(
      lavobject = NULL, lavmodel = lavmodel,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied, lavpta = lavpta,
      data_obs = data_obs, exo = exo,
      eta = eta, method = method, optim_method = optim_method,
      local_independence = local_independence
    )

    # label?
    if (label) {
      out <- lav_predict_yhat_label(
        out = out, lavdata = lavdata, lavpta = lavpta
      )
    }
  } else {
    lav_msg_stop(gettext("type must be one of: lv yhat fy"))
  }

  # lavaan.matrix
  out <- lapply(out, "class<-", c("lavaan.matrix", "matrix"))

  if (lavdata@ngroups == 1L && drop_list_single_group) {
    res <- out[[1L]]
  } else {
    res <- out
  }

  # assemble multiple groups into a single data.frame? (new in 0.6-4)
  if (assemble && lavdata@nlevels > 1L && level > 1L) {
    res <- lav_predict_2l_assemble(out = out, lavdata = lavdata)
  } else if (lavdata@ngroups > 1L && assemble) {
    if (!is.null(newdata)) {
      lavdata <- new_data
    }
    res <- lav_predict_assemble(
      out = out, lavdata = lavdata, newdata = newdata
    )
  }

  if (fsm && type == "lv") {
    attr(res, "fsm") <- fsm_1
  }

  if (rel && type == "lv") {
    attr(res, "rel") <- rel_1
  }

  if (mdist) {
    attr(res, "mdist") <- mdist_1
  }

  if (se != "none") {
    attr(res, "se") <- se_1
    # return full sampling covariance matrix?
    if (acov == "standard") {
      attr(res, "acov") <- acov_1
    }
  }

  res
}

# assemble the matrices of several groups into a single data.frame, with one row
# for each row of the data; the rows without predictions (deleted cases, groups
# that were not selected by group.label=) are NA
lav_predict_assemble <- function(out = NULL, lavdata = NULL, newdata = NULL) {
  # (nrow: not in objects of older versions)
  nrow_1 <- max(
    unlist(lapply(lavdata@norig, attr, "nrow")),
    sum(unlist(lavdata@norig)), unlist(lavdata@case.idx)
  )
  data_1 <- matrix(as.numeric(NA), nrow = nrow_1, ncol = ncol(out[[1L]]))
  # assume == per g
  colnames(data_1) <- colnames(out[[1L]])
  for (g in seq_len(lavdata@ngroups)) {
    data_1[lavdata@case.idx[[g]], ] <- out[[g]]
  }
  data_1 <- as.data.frame(data_1, stringsAsFactors = FALSE)

  if (!is.null(newdata)) {
    data_1[, lavdata@group] <- newdata[, lavdata@group]
  } else {
    # add group (we will lose the group label of the omitted cases!)
    data_1[, lavdata@group] <- rep(as.character(NA), nrow(data_1))
    data_1[unlist(lavdata@case.idx), lavdata@group] <-
      rep(lavdata@group.label, lengths(lavdata@case.idx))
  }

  data_1
}

# conditional.x: the scores are E(eta | x) + C (y - E(y | x)), and C ('fsm') is
# the coefficient matrix. As a function of all the (centered) observed
# variables, the coefficients of the covariates are Pi_eta - C Pi_y, where
# Pi_eta and Pi_y contain the slopes of E(eta | x) and E(y | x)
lav_predict_fsm_x <- function(fsm = NULL, lavmodel = NULL, lavimplied = NULL,
                              b = 1L) {
  mlist <- lavmodel@GLIST[lav_model_group_mm_indices(lavmodel@nmat)[[b]]]
  lv_idx <- c(lavmodel@ov.y.dummy.lv.idx[[b]], lavmodel@ov.x.dummy.lv.idx[[b]])
  slopes <- lav_lisrel_ibinv(mlist = mlist) %*% mlist$gamma
  slopes <- slopes[setdiff(seq_len(nrow(slopes)), lv_idx), , drop = FALSE]
  slopes - fsm %*% lavimplied$res.slopes[[b]]
}

# map a group index 'g' (and a level) to the corresponding block index 'b'
# in the per-block model matrices (GLIST, veta, eeta, ...). For single-level
# models the block is just the group; for multilevel models the blocks are
# interleaved per group as (g - 1) * nlevels + level.
lav_predict_block_idx <- function(lavdata, g, level = 1L) {
  if (lavdata@nlevels == 1L) {
    g
  } else {
    (g - 1L) * lavdata@nlevels + level
  }
}

# internal function
lav_predict_eta <- function(lavobject = NULL, # for convenience
                            # sub objects
                            lavmodel = NULL, lavdata = NULL,
                            lavsamplestats = NULL,
                            lavimplied = NULL, lavpta = NULL,
                            # new data
                            data_obs = NULL, exo = NULL,
                            # options
                            method = "EBM",
                            fsm = FALSE,
              rel = FALSE,
                            transform = FALSE,
                            se = "none", acov = "none",
                            level = 1L,
                            optim_method = "newton",
                            parallel = "no", ncpus = NULL, cl = NULL,
                            local_independence = FALSE,
                            eap_args = list(), ml_inf = FALSE,
                            fs_cov = FALSE) {
  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavdata <- lavobject@Data
  } else {
    stopifnot(!is.null(lavdata))
  }

  # method
  method <- lav_keyword_canonical(method)

  # alias
  if (method == "regression") {
    method <- "ebm"
  } else if (method == "bartlett" || method == "bartlet") {
    method <- "ml"
  }
  # EAP (posterior means): with continuous indicators the posterior is
  # normal, so its mean is the mode -- the regression scores
  if (method == "eap" && all(lavdata@ov$type == "numeric")) {
    method <- "ebm"
  }

  # at this point, method is "ebm" (= regression/EB), "ml" (= Bartlett) or
  # "eap" (categorical only)
  if (!method %in% c("ebm", "ml", "eap")) {
    lav_msg_stop(gettextf("unknown method: %s.", method))
  }

  if (all(lavdata@ov$type == "numeric")) {
    # normal case: closed-form regression (EBM) or Bartlett (ML) scores
    out <- lav_predict_eta_normal(
      lavobject = lavobject,
      lavmodel = lavmodel, lavdata = lavdata,
      lavimplied = lavimplied, lavpta = lavpta, se = se, acov = acov,
      level = level, lavsamplestats = lavsamplestats,
      data_obs = data_obs, exo = exo, fsm = fsm, rel = rel,
      transform = transform, method = method, fs_cov = fs_cov
    )
  } else {
    # non-normal case: numerical optimisation of the latent scores
    out <- lav_predict_eta_ebm_ml(
      lavobject = lavobject,
      lavmodel = lavmodel, lavdata = lavdata,
      lavsamplestats = lavsamplestats, lavpta = lavpta,
      se = se, acov = acov,
      level = level, data_obs = data_obs, exo = exo,
      ml = (method == "ml"), eap = (method == "eap"),
      eap_args = eap_args, transform = transform,
      optim_method = optim_method,
      parallel = parallel, ncpus = ncpus, cl = cl,
      local_independence = local_independence, ml_inf = ml_inf
    )
  }

  out
}


# is the value of a latent variable known (up to rounding errors)? Then, there
# is no standard error. error_var: the prediction-error variances (a vector, or a
# matrix with one row per case), veta: the covariance matrix of the latent
# variables. (The threshold is relative: these variances can be very small, or
# very large, depending on the units of the observed variables)
lav_predict_known <- function(error_var = NULL, veta = NULL) {
  var_lv <- abs(diag(veta))
  if (is.matrix(error_var)) {
    var_lv <- rep(var_lv, each = nrow(error_var))
  }
  error_var <= 1e-10 * var_lv
}

# (pseudo-)inverse used in the factor-score machinery.
# For a converged model the model-implied Sigma is positive definite, and
# (lambda' Sigma.inv lambda) is invertible in all but a few "by construction"
# singular settings (e.g. a single-indicator construct with a fixed zero
# residual variance). In particular, for models with composites both matrices
# are well-conditioned, so we use an exact (and fast) solve() here; we only fall
# back to the Moore-Penrose pseudo-inverse for the genuinely singular cases that
# originally motivated MASS::ginv(). This keeps the common path exact and avoids
# relying on ginv() for composites.
# If solve() fails because the variables have very different scales, and not
# because the matrix is singular, use the standardized matrix (without the rows
# and columns that only contain zeroes: these are zero in the pseudo-inverse).
lav_predict_solve <- function(x) {
  out <- try(solve(x), silent = TRUE)
  if (inherits(out, "try-error")) {
    out <- lav_predict_solve_scaled(x)
  }
  if (is.null(out)) {
    out <- MASS::ginv(x)
  }
  # drop dimnames so the result behaves exactly like MASS::ginv() downstream
  dimnames(out) <- NULL
  out
}

# the inverse of a covariance (or information) matrix, see lav_predict_solve();
# NULL if the standardized matrix is singular as well
lav_predict_solve_scaled <- function(x) {
  zero <- rowSums(x != 0) == 0 & colSums(x != 0) == 0
  if (anyNA(zero) || all(zero) || any(diag(x)[!zero] <= 0)) {
    return(NULL)
  }
  sd1 <- sqrt(diag(x)[!zero])
  tmp <- try(
    solve(x[!zero, !zero, drop = FALSE] / tcrossprod(sd1), tol = 1e-12),
    silent = TRUE
  )
  if (inherits(tmp, "try-error")) {
    return(NULL)
  }
  out <- matrix(0, nrow(x), ncol(x))
  out[!zero, !zero] <- tmp / tcrossprod(sd1)
  out
}

# factor scores - normal case
# NOTE: this is the classic 'regression' method; for the linear/continuous
#       case, this is equivalent to both EB and EBM
# factor scores - normal (continuous) case - closed-form
#
# Two methods are supported, differing only in the factor-score coefficient
# matrix 'C' (mapping centered data to latent scores) and in the corresponding
# conditional covariance used for standard errors:
#
#  - method = "regression" (aka EB/EBM/Thurstone): C = Psi Lambda' Sigma.inv
#       For the linear/continuous case this is equivalent to both EB and EBM.
#
#  - method = "bartlett" (aka ML): C = (Lambda' Sigma.inv Lambda).inv Lambda'
#                                      Sigma.inv
#       The usual formula uses Theta.inv, but to deal with a singular THETA
#       (zeroes on the diagonal) we use the 'GLS' version with Sigma.inv
#       instead (Bentler & Yuan, 1997, 'Optimal Conditionally Unbiased
#       Equivariant Factor Score Estimators', in Berkane (Ed) 'Latent variable
#       modeling with applications to causality', Springer-Verlag).
#
# NOTE: instead of solve(), we use lav_predict_solve() (a pseudo-inverse
#       fallback) for the special settings where -by construction-
#       (Lambda' Sigma.inv Lambda) is singular. For Bartlett scores this
#       destroys the conditionally-unbiased property.
lav_predict_eta_normal <- function(lavobject = NULL, # for convenience
                                   # sub objects
                                   lavmodel = NULL, lavdata = NULL,
                                   lavsamplestats = NULL,
                                   lavimplied = NULL, lavpta = NULL,
                                   # optional new data
                                   data_obs = NULL, exo = NULL,
                                   se = "none", acov = "none", level = 1L,
                                   fsm = FALSE, rel = FALSE,
                                   transform = FALSE,
                                   method = "regression",
                                   # two-level models only
                                   fs_cov = FALSE) {
  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavmodel <- lav_model_delta_absorb(lavobject@Model)
    lavdata <- lavobject@Data
    lavsamplestats <- lavobject@SampleStats
    lavimplied <- lavobject@implied
    lavpta <- lavobject@pta
  } else {
    stopifnot(
      !is.null(lavmodel), !is.null(lavdata),
      !is.null(lavsamplestats), !is.null(lavimplied)
    )
  }

  # Bartlett (ML) or regression (EB/EBM) scores?
  bartlett <- tolower(method) %in% c("ml", "bartlett", "bartlet")

  # method-specific factor-score coefficient matrix 'C' (maps centered data to
  # latent scores), as a function of Lambda, Sigma.inv and Psi (= veta_g)
  #
  # higher-order factors (Bartlett only): a higher-order factor has no
  # observed indicators, so its column in Lambda is empty, and the
  # (pseudo-inverse based) Bartlett mapping returns all-zero scores for this
  # factor; if lambda_star (the 'collapsed' loadings, see below) is provided,
  # the rows for the higher-order factors are taken from the Bartlett mapping
  # based on lambda_star instead (the other rows are left untouched)
  compute_fsc <- function(lambda, sigma_inv, veta_g, lambda_star = NULL,
                          fixes = NULL) {
    if (bartlett) {
      fsc <- lav_predict_solve(t(lambda) %*% sigma_inv %*% lambda) %*%
        t(lambda) %*% sigma_inv
      if (!is.null(lambda_star)) {
        for (fx in fixes) {
          ls_t <- lambda_star[, fx$tcols, drop = FALSE]
          fsc_star <- lav_predict_solve(
            t(ls_t) %*% sigma_inv %*% ls_t) %*% t(ls_t) %*% sigma_inv
          fsc[fx$cols, ] <- fsc_star[match(fx$cols, fx$tcols), ,
                                     drop = FALSE]
        }
      }
      fsc
    } else {
      veta_g %*% t(lambda) %*% sigma_inv
    }
  }

  # prediction-error covariance matrix Var(fs - eta) of the factor scores
  # fs = C (y - mu) + E(eta), used for the standard errors and the full
  # sampling covariance matrix (acov). For any factor-score coefficient
  # matrix C:
  #
  #   Var(fs - eta) = C Sigma C' - C Lambda Psi - Psi Lambda' C' + Psi
  #
  # For regression scores this reduces to Psi - Psi Lambda' Sigma^-1 Lambda
  # Psi (the conditional variance of eta given y), for Bartlett scores to
  # solve(Lambda' Theta^-1 Lambda). The general expression is used for all
  # scores, because it does not assume C Lambda = I: that assumption fails
  # for the higher-order rows (Bartlett), and for the transformed
  # (correlation-preserving) scores, where C is premultiplied by the
  # transformation matrix. The standard errors then are the root mean
  # squared prediction errors of the scores that are actually returned.
  compute_fscov <- function(fsc, sigma, lambda, veta_g) {
    cl_psi <- fsc %*% lambda %*% veta_g
    fsc %*% sigma %*% t(fsc) - cl_psi - t(cl_psi) + veta_g
  }

  if (is.null(data_obs)) {
    data_obs <- lavdata@X
    newdata_flag <- FALSE
  } else {
    newdata_flag <- TRUE
  }
  # eXo not needed

  # missings? and missing = "ml"?
  if (lavdata@missing %in% c("ml", "ml.x")) {
    if (newdata_flag) {
      mp_1 <- vector("list", lavdata@ngroups)
      for (g in seq_len(lavdata@ngroups)) {
        mp_1[[g]] <- lav_data_mi_patterns(data_obs[[g]])
      }
    } else {
      mp_1 <- lavdata@Mp
    }
  }

  # (observed dependent variables: given all the latent variables)
  mm_lambda <- lapply(
    lav_predict_ov_y(lavmodel = lavmodel, ml = bartlett), "[[", "lambda"
  )
  # mm_lambda_cov %*% V(ETA) = Cov(Y, ETA)
  mm_lambda_cov <- mm_lambda
  if (bartlett) {
    mm_lambda_cov <- lapply(
      lav_predict_ov_y(lavmodel = lavmodel, ml = FALSE), "[[", "lambda"
    )
  }

  # conditional.x: the model-implied Sigma/means refer to the residual y|x
  # system, and the exogenous x-part is handled separately (per case). We
  # therefore use the *conditional* (given-x) model-implied quantities:
  #  - Sigma      = Cov(y|x) = res.cov (NOT the joint 'cov', which under
  #                 conditional.x does not exist in lavimplied)
  #  - V(ETA)     = Cov(eta|x) = (I-B)^-1 Psi (I-B)^-T (no Gamma cov.x Gamma'
  #                 term), keeping the dummy latent variables so that it stays
  #                 conformable with the full LAMBDA
  #  - E(ETA|x_i) and E(Y|x_i) are per-case quantities (computed in the loop)
  cond_x <- lavmodel@conditional.x
  if (cond_x) {
    # exo may be NULL when called via the 'lavobject' convenience path
    if (is.null(exo)) {
      exo <- lavdata@eXo
    }
    sigma_hat <- lavimplied$res.cov
    veta <- lav_model_vetax(lavmodel = lavmodel, remove_dummy_lv = FALSE)
    if (rel) {
      veta_all <- lav_model_veta(lavmodel = lavmodel)
    }
    eetax <- lav_model_eetax(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      exo = exo, nobs = lapply(data_obs, NROW)
    )
    res_int <- lavimplied$res.int
    res_slopes <- lavimplied$res.slopes
  } else {
    sigma_hat <- lavimplied$cov
    veta <- lav_model_veta(lavmodel = lavmodel)
    eeta <- lav_model_eeta(lavmodel = lavmodel,
                           lavsamplestats = lavsamplestats)
    ey <- lav_model_ey(lavmodel = lavmodel, lavsamplestats = lavsamplestats)
  }
  sigma_inv <- lapply(sigma_hat, lav_predict_solve)

  # Bartlett + higher-order factors (new in 0.7-1): see
  # lav_predict_collapse()
  mm_lambda_star <- vector("list", length = length(mm_lambda))
  ho_fixes <- vector("list", length = length(mm_lambda))
  lambda_mm_idx <- which(names(lavmodel@GLIST) == "lambda")
  empty_names <- character(0L) # transform + factors without indicators
  if (bartlett && !is.null(lavpta) && !is.null(lavpta$vnames$lv.ind)) {
    collapsed <- lav_predict_collapse(
      lavmodel = lavmodel, lavpta = lavpta, mm_lambda = mm_lambda
    )
    mm_lambda_star <- lapply(collapsed, "[[", "lambda_star")
    ho_fixes <- lapply(collapsed, "[[", "fixes")
  }

  # Bartlett + observed dependent variables with an effect on a latent variable
  # ('always' = TRUE), or missing covariates (only used for these cases)
  # (two-level models: see lav_predict_2l_ml())
  y_effect <- vector("list", length = length(mm_lambda))
  if (bartlett && lavdata@nlevels == 1L) {
    y_effect <- lapply(seq_along(mm_lambda), function(b) {
      tmp <- lav_predict_ml_y_effect(lavmodel = lavmodel, b = b)
      always <- length(unlist(tmp)) > 0L
      if (!always &&
            !anyNA(data_obs[[b]][, lavmodel@ov.x.dummy.ov.idx[[b]]])) {
        return(NULL)
      }
      list(always = always, args = list(
        mom = lav_predict_ml_moments(
          lavmodel = lavmodel, b = b, sigma = sigma_hat[[b]], veta = veta[[b]],
          lambda = mm_lambda[[b]], cut_lv_idx = tmp$cut_lv_idx
        ),
        layers = lav_predict_ml_layers(
          lavmodel = lavmodel, b = b, lambda = mm_lambda[[b]],
          lambda_star = mm_lambda_star[[b]], fixes = ho_fixes[[b]]
        ),
        x_idx = c(lavmodel@ov.x.dummy.ov.idx[[b]], tmp$ov_idx),
        x_lv_idx = lavmodel@ov.x.dummy.lv.idx[[b]],
        x_ov_idx = lavmodel@ov.x.dummy.ov.idx[[b]],
        cut_flag = length(tmp$cut_lv_idx) > 0L
      ))
    })
  }

  fs <- vector("list", length = lavdata@ngroups)
  if (fsm) {
    fsm_1 <- vector("list", length = lavdata@ngroups)
  }
  if (rel) {
    rel_1 <- vector("list", length = lavdata@ngroups)
  }
  if (fs_cov) {
    fs_cov_1 <- vector("list", length = lavdata@ngroups)
  }
  partial_n <- 0L # transform + two-level models
  # transform, and two-level models: the scores (or a part of them) are
  # conditional on all the exogenous covariates
  lavmodel_x <- lavmodel
  if (transform || lavdata@nlevels > 1L) {
    lavmodel_x <- lav_predict_exo_dummies(lavmodel = lavmodel, lavpta = lavpta)
  }

  if (acov != "none") {
    se <- acov # acov implies SE
  }
  if (se != "none") {
    se_1 <- vector("list", length = lavdata@ngroups)
    # return full sampling covariance matrix?
    if (acov != "none") {
      acov_1 <- vector("list", length = lavdata@ngroups)
    }
  }

  for (g in 1:lavdata@ngroups) {
    # determine block
    b <- lav_predict_block_idx(lavdata, g, level)

    veta_g <- veta[[b]]
    lambda_g <- mm_lambda[[b]]
    lambda_cov_g <- mm_lambda_cov[[b]]
    sigma_inv_g <- sigma_inv[[b]]
    if (!cond_x) {
      eeta_g <- eeta[[b]]
      ey_g <- ey[[b]]
    }
    # higher-order factors (Bartlett only; NULL otherwise)
    lambda_star_g <- mm_lambda_star[[b]]
    ho_fixes_g <- ho_fixes[[b]]
    # factors without observed indicators (transform only); the covariates are
    # not indicators
    empty_idx_g <- integer(0L)
    if (transform) {
      x_lv_idx <- lavmodel_x@ov.x.dummy.lv.idx[[b]]
      x_ov_idx <- lavmodel_x@ov.x.dummy.ov.idx[[b]]
      y_idx <- setdiff(seq_len(nrow(lambda_g)), x_ov_idx)
      empty_idx_g <- setdiff(
        which(colSums(lambda_g[y_idx, , drop = FALSE] != 0) == 0), x_lv_idx
      )
      lv_names_g <- lavmodel@dimNames[[lambda_mm_idx[b]]][[2L]]
      # (for the warning: the dummies of the observed dependent variables are
      # not factors)
      empty_names_g <- lv_names_g[
        setdiff(empty_idx_g, lavmodel@ov.y.dummy.lv.idx[[b]])
      ]
    }

    if (lavdata@nlevels > 1L) {
      out <- lav_predict_2l_group(
        lavmodel = lavmodel_x, lavdata = lavdata, lavimplied = lavimplied,
        y = data_obs[[g]], g = g, level = level,
        m = list(
          sigma = sigma_hat[[b]], sigma_inv = sigma_inv_g, veta = veta_g,
          eeta = drop(eeta_g), ey = drop(ey_g), lambda = lambda_g,
          lambda_cov = lambda_cov_g, lambda_star = lambda_star_g,
          fixes = ho_fixes_g
        ),
        bartlett = bartlett, transform = transform,
        moments = se != "none" || rel || fs_cov
      )
      fs[[g]] <- out$fs
      if (transform) {
        empty_names <- union(empty_names, lv_names_g[out$empty_lv])
        partial_n <- partial_n + out$partial
      }
      if (fsm && !is.null(out$fsm)) {
        fsm_1[[g]] <- out$fsm
      }
      if (fs_cov) {
        fs_cov_1[[g]] <- out[c("var", "idx")]
      }
      # these depend on the size of the cluster and on the missing values: one
      # row for every case (level = 1) or cluster (level = 2)
      if (rel) {
        var_eta <- diag(veta_g)
        rel_g <- do.call(rbind, lapply(seq_along(out$var), function(i) {
          var_f <- diag(out$var[[i]])
          tmp <- diag(out$cov[[i]])^2 / (var_f * var_eta)
          tmp[which(var_f <= 1e-12 * var_eta)] <- 0 # no information
          tmp
        }))
        rel_1[[g]] <- rel_g[out$idx, , drop = FALSE]
      }
      if (se == "standard") {
        cov_list <- lapply(seq_along(out$var), function(i) {
          out$var[[i]] - t(out$cov[[i]]) - out$cov[[i]] + veta_g
        })
        tmp_d <- do.call(rbind, lapply(cov_list, diag))
        tmp_d[lav_predict_known(tmp_d, veta_g)] <- as.numeric(NA)
        se_1[[g]] <- sqrt(tmp_d)[out$idx, , drop = FALSE]
        if (acov == "standard") {
          acov_1[[g]] <- cov_list[out$idx]
        }
      }
      next
    }
    data_obs_g <- data_obs[[b]]

    nfac <- ncol(veta_g)
    if (nfac == 0L) {
      fs[[g]] <- matrix(0, nrow(data_obs_g), nfac)
      next
    }

    # center data and set up the per-case latent means (eeta_case_g); under
    # conditional.x both the observed centering means E(Y|x_i) and the latent
    # means E(ETA|x_i) vary per case (as a function of x_i)
    if (cond_x) {
      exo_g <- exo[[g]]
      # E(Y|x_i) = res.int + res.slopes %*% x_i
      eyx_g <- matrix(res_int[[b]], nrow = nrow(data_obs_g),
                      ncol = length(res_int[[b]]), byrow = TRUE)
      if (!is.null(exo_g) && ncol(exo_g) > 0L) {
        eyx_g <- eyx_g + exo_g %*% t(res_slopes[[b]])
      }
      yc <- data_obs_g - eyx_g
      eeta_case_g <- eetax[[b]] # [nobs x nfac]
    } else {
      yc <- t(t(data_obs_g) - ey_g)
      eeta_case_g <- matrix(eeta_g, nrow = nrow(data_obs_g),
                            ncol = length(eeta_g), byrow = TRUE)
    }

    # NOTE: do NOT scale yc by the sampling weights here. Factor scores are
    # per-case predictions; a case's score must not depend on its own
    # sampling weight. Weights already enter via the (weighted) parameter
    # estimates and the weighted mean used for centering above.

    # global factor score coefficient matrix 'C'
    effect_g <- isTRUE(y_effect[[b]]$always)
    if (!effect_g) {
      fsc <- compute_fsc(lambda_g, sigma_inv_g, veta_g,
        lambda_star = lambda_star_g, fixes = ho_fixes_g
      )
    } else {
      fsc <- do.call(lav_predict_ml_fsc, c(
        y_effect[[b]]$args, list(obs = seq_len(nrow(lambda_g)))
      ))
    }

    # transform? (correlation-preserving factor scores)
    if (transform) {
      fsc <- lav_predict_transform_fsc(
        fsc = fsc, sigma = sigma_hat[[b]], sigma_inv = sigma_inv_g,
        lambda = lambda_g, veta = veta_g, x_lv_idx = x_lv_idx,
        x_pos = x_ov_idx, empty_idx = empty_idx_g, bartlett = bartlett,
        use_fsc = effect_g
      )
      empty_names <- union(empty_names, empty_names_g)
    }

    # store fsm?
    if (fsm) {
      fsm_g <- fsc
    }

    # reliability?
    if (rel) {
      var_f <- fsc %*% sigma_hat[[b]] %*% t(fsc)  # or S?
      cov_f_eta <- fsc %*% lambda_cov_g %*% veta_g
      var_eta <- veta_g
      if (cond_x) {
        # add the variance of the conditional means E(ETA|x)
        var_eta <- veta_all[[b]]
        var_f <- var_f + var_eta - veta_g
        cov_f_eta <- cov_f_eta + var_eta - veta_g
      }
      # FS.determinacy <- diag( diag(1/sqrt(diag(Var.f))) %*%
      #                         Cov.f.eta %*%
      #                         diag(1/sqrt(diag(Var.eta)))
      #                       )
      fs_determinacy <- (diag(cov_f_eta) /
                          (sqrt(diag(var_f)) * sqrt(diag(var_eta))))
      rel_g <- fs_determinacy * fs_determinacy
    }

    # compute factor scores
    if (lavdata@missing %in% c("ml", "ml.x")) {
      # missing patterns for this group
      mp <- mp_1[[g]]

      # factor scores container
      fs_g <- matrix(as.numeric(NA), nrow(yc), ncol = nfac)

      if (se == "standard") {
        se_g <- matrix(as.numeric(NA), nrow(yc), ncol = nfac)
      }

      if (acov == "standard") {
        acov_g <- vector("list", length = mp$npatterns)
      }

      if (transform) {
        # keep track of the patterns where ALL the indicators of a factor
        # are missing: for these patterns, the (pseudo-inverse based)
        # transformation can only restore the model-implied (co)variances
        # on the subspace of the remaining factors (a warning is issued
        # below); factors without indicators in the complete data (e.g.,
        # higher-order factors) do not count
        # (and covariates are not factors)
        obs_fac <- apply(lambda_g != 0, 2L, any)
        obs_fac[x_lv_idx] <- FALSE
        empty_fac_idx <- integer(0L)
        empty_fac_ncases <- 0L
      }

      # compute FSC per pattern
      for (p in seq_len(mp$npatterns)) {
        var_idx <- mp$pat[p, ] # observed
        na_idx <- which(!var_idx) # missing

        # extract observed data for these (centered) cases
        oc <- yc[mp$case.idx[[p]], mp$pat[p, ], drop = FALSE]

        # invert sigma (Sigma_22, observed part only) for this pattern
        sigma_22_inv <- try(lav_mat_sym_inverse_update(
          s_inv = sigma_inv_g, rm_idx = na_idx, logdet = FALSE
        ), silent = TRUE)
        if (inherits(sigma_22_inv, "try-error")) {
          lav_msg_stop(gettext("Sigma_22.inv cannot be inverted"))
        }

        lambda <- lambda_g[var_idx, , drop = FALSE]
        lambda_star_p <- NULL
        if (!is.null(lambda_star_g)) {
          lambda_star_p <- lambda_star_g[var_idx, , drop = FALSE]
        }
        effect_p <- effect_g || (!is.null(y_effect[[b]]) &&
          any(lavmodel@ov.x.dummy.ov.idx[[b]] %in% na_idx))
        if (!effect_p) {
          fsc <- compute_fsc(lambda, sigma_22_inv, veta_g,
            lambda_star = lambda_star_p, fixes = ho_fixes_g
          )
        } else {
          fsc <- do.call(lav_predict_ml_fsc, c(
            y_effect[[b]]$args, list(obs = which(var_idx))
          ))
        }

        # factors without any observed indicator in this pattern: use the
        # loadings to find them, because the corresponding rows of FSC are not
        # always exactly zero (e.g., if there is also a general factor)
        zero_idx <- integer(0L)
        if (bartlett) {
          zero_col <- colSums(lambda != 0) == 0
          if (!is.null(lambda_star_p)) {
            # higher-order factors: indirect indicators (the collapsed
            # loadings may contain rounding errors)
            ho_idx <- unlist(lapply(ho_fixes_g, "[[", "cols"))
            tmp <- abs(lambda_star_p[, ho_idx, drop = FALSE])
            zero_col[ho_idx] <- colSums(tmp > 1e-12) == 0
          }
          zero_idx <- which(zero_col)
        }

        # transform? compute the transformation matrix for this pattern.
        # transform = TRUE means the factor scores get covariance matrix
        # VETA. under missing = "ml" the scores are computed from the
        # observed indicators only, so their covariance differs per
        # pattern, and a single complete data tmat cannot fix all
        # patterns at once.
        #
        # the covariance matrix of the scores depends on the pattern only
        # through t(lambda) %*% sigma_22_inv %*% lambda, computed from the
        # observed indicators of this pattern, see lav_predict_transform_fsc()
        if (transform) {
          # all indicators of a factor missing in this pattern?
          this_empty <- which(obs_fac & !apply(lambda != 0, 2L, any))
          if (length(this_empty) > 0L) {
            empty_fac_idx <- union(empty_fac_idx, this_empty)
            empty_fac_ncases <- empty_fac_ncases + length(mp$case.idx[[p]])
          }

          fsc <- lav_predict_transform_fsc(
            fsc = fsc, sigma = sigma_hat[[b]][var_idx, var_idx, drop = FALSE],
            sigma_inv = sigma_22_inv, lambda = lambda, veta = veta_g,
            x_lv_idx = x_lv_idx, x_pos = match(x_ov_idx, which(var_idx)),
            empty_idx = empty_idx_g, bartlett = bartlett, use_fsc = effect_p
          )
        }

        # if all the indicators of a single factor are missing, this column
        # in lambda only contains zeroes, and therefore the corresponding row
        # in FSC contains only zeroes, leading to factor score 0: replace
        # this row by NA
        #
        # showing 'NA' is better than getting 0
        #
        # (Note that this is not needed for the 'regression' method,
        #  only for Bartlett)
        if (bartlett) {
          fsc_nona <- fsc # keep a NA-free copy for the SEs below
          if (length(zero_idx) > 0L) {
            fsc[zero_idx, ] <- NA
          }
        }

        # factor scores for this pattern
        fs_g[mp$case.idx[[p]], ] <- t(fsc %*% t(oc)) +
          eeta_case_g[mp$case.idx[[p]], , drop = FALSE]

        # SE? (of the scores as returned: for this pattern, and transformed
        # if transform = TRUE)
        if (se == "standard") {
          tmp <- compute_fscov(
            fsc = if (bartlett) fsc_nona else fsc,
            sigma = sigma_hat[[b]][var_idx, var_idx, drop = FALSE],
            lambda = lambda_cov_g[var_idx, , drop = FALSE], veta_g = veta_g
          )
          tmp_d <- diag(tmp)
          tmp_d[lav_predict_known(tmp_d, veta_g)] <- as.numeric(NA)
          # factors whose indicators are all missing in this pattern: the
          # (Bartlett) scores are NA, and so are their standard errors
          tmp_d[zero_idx] <- as.numeric(NA)

          # all cases in this pattern get the same SEs
          se_g[mp$case.idx[[p]], ] <- matrix(sqrt(tmp_d),
            nrow = length(mp$case.idx[[p]]),
            ncol = ncol(se_g), byrow = TRUE
          )

          # acov?
          if (acov == "standard") {
            tmp[zero_idx, ] <- as.numeric(NA)
            tmp[, zero_idx] <- as.numeric(NA)
            acov_g[[p]] <- tmp # for this pattern
          }
        }
      } # p

      # transform: for some patterns, ALL the indicators of one or more
      # factors were missing; for these patterns, the (pseudo-inverse
      # based) transformation cannot fully restore the model-implied
      # (co)variances -> warn
      if (transform && empty_fac_ncases > 0L) {
        lambda_mm_idx <- which(names(lavmodel@GLIST) == "lambda")
        lv_names <- lavmodel@dimNames[[lambda_mm_idx[b]]][[2L]]
        if (is.null(lv_names)) {
          empty_fac_names <- as.character(empty_fac_idx)
        } else {
          empty_fac_names <- lv_names[empty_fac_idx]
        }
        if (lavdata@ngroups > 1L) {
          lav_msg_warn(gettextf(
            "transform = TRUE with missing = \"ml\" in group %1$s: for %2$s
            case(s), all the indicators of the following factor(s) are
            missing: %3$s. For these missing-data patterns, the
            transformation is based on a pseudo-inverse, and the
            model-implied (co)variances involving these factors are only
            partially restored.",
            g, empty_fac_ncases, lav_msg_view(empty_fac_names, "none")))
        } else {
          lav_msg_warn(gettextf(
            "transform = TRUE with missing = \"ml\": for %1$s case(s), all
            the indicators of the following factor(s) are missing: %2$s.
            For these missing-data patterns, the transformation is based on
            a pseudo-inverse, and the model-implied (co)variances involving
            these factors are only partially restored.",
            empty_fac_ncases, lav_msg_view(empty_fac_names, "none")))
        }
      }
    } else {
      # compute factor scores
      fs_g <- t(fsc %*% t(yc)) + eeta_case_g
    }

    # replace values in dummy lv's by their observed counterpart
    if (length(lavmodel@ov.y.dummy.lv.idx[[b]]) > 0L) {
      fs_g[, lavmodel@ov.y.dummy.lv.idx[[b]]] <-
        data_obs_g[, lavmodel@ov.y.dummy.ov.idx[[b]], drop = FALSE]
    }
    if (length(lavmodel@ov.x.dummy.lv.idx[[b]]) > 0L) {
      fs_g[, lavmodel@ov.x.dummy.lv.idx[[b]]] <-
        data_obs_g[, lavmodel@ov.x.dummy.ov.idx[[b]], drop = FALSE]
    }

    fs[[g]] <- fs_g

    # FSM
    if (fsm) {
      fsm_1[[g]] <- fsm_g
    }

    # REL
    if (rel) {
      rel_1[[g]] <- rel_g
    }

    # standard error
    if (se == "standard") {
      if (lavdata@missing %in% c("ml", "ml.x")) {
        se_1[[g]] <- se_g
        if (acov == "standard") {
          acov_1[[g]] <- acov_g
        }
      } else { # complete data
        # fsc is the coefficient matrix of the returned scores (transformed
        # if transform = TRUE)
        tmp <- compute_fscov(fsc = fsc, sigma = sigma_hat[[b]],
                             lambda = lambda_cov_g, veta_g = veta_g)
        tmp_d <- diag(tmp)
        tmp_d[lav_predict_known(tmp_d, veta_g)] <- as.numeric(NA)
        se_1[[g]] <- matrix(sqrt(tmp_d), nrow = 1L)

        # return full sampling covariance matrix?
        if (acov == "standard") {
          acov_1[[g]] <- tmp
        }
      }
    } # se = "standard"
  } # g

  if (length(empty_names) > 0L) {
    lav_msg_warn(gettextf(
      "transform = TRUE: the factor scores of %s (no observed indicators)
      are an exact linear function of the factor scores of the factors with
      observed indicators, and their variances can not be restored. The
      model-implied (co)variances are restored for the factors with observed
      indicators; the factor scores of %s are the model-implied conditional
      means given these (transformed) factor scores, and have a smaller
      variance than the model-implied one.",
      lav_msg_view(empty_names, "none"), lav_msg_view(empty_names, "none")))
  }

  if (partial_n > 0L) {
    lav_msg_warn(gettextf(
      "transform = TRUE: for %1$s %2$s, the scores of the latent variables are
      linearly dependent (for example, because all the indicators of a latent
      variable are missing). The transformation is based on a pseudo-inverse,
      and the model-implied (co)variances are only partially restored.",
      partial_n, if (level == 1L) gettext("case(s)") else gettext("cluster(s)")
    ))
  }

  if (fsm) {
    attr(fs, "fsm") <- fsm_1
  }
  if (rel) {
    attr(fs, "rel") <- rel_1
  }
  if (fs_cov) {
    attr(fs, "fs_cov") <- fs_cov_1
  }
  if (se != "none") {
    attr(fs, "se") <- se_1
    # return full sampling covariance matrix?
    if (acov == "standard") {
      attr(fs, "acov") <- acov_1
    }
  }

  fs
}

# decide whether (and how) to parallelise the per-case factor-score
# optimisation for a given number of independent tasks 'n_tasks'.
#  - "no"        : always serial
#  - "multicore" : fork-based (unix only), as requested by the user
#  - "snow"      : PSOCK cluster, as requested by the user
#  - "auto"      : fork-based, but only when it is clearly worthwhile, i.e.
#                  enough independent optimisations to amortise the overhead
#                  (the dedup step often leaves only a handful of unique cases)
# returns one of "no", "multicore", "snow".
# settings for the EAP integration (lav_predict_eap_i): the number of
# Gauss-Hermite nodes per dimension (default: 21, 11 or 7 for one, two,
# or more latent variables -- the product grid stays small either way),
# the maximal size of the product grid (default 5000 nodes; beyond it,
# importance sampling takes over), and the number of importance-sampling
# draws (default 2000)
#
# adaptive = TRUE: the number of nodes and draws is not given by the user, and
# is chosen for each case, see lav_predict_batch_eap(); then, 'max_nodes' is the
# maximal number of nodes per case (max_grid, or 50000 if it is not given)
lav_predict_eap_args <- function(eap_args = list()) {
  if (!is.list(eap_args)) {
    lav_msg_stop(gettext("eap_args must be a list."))
  }
  names(eap_args) <- gsub(".", "_", tolower(names(eap_args)), fixed = TRUE)
  defaults <- list(nodes = NA_integer_, max_grid = 5000L, draws = 2000L)
  bad <- setdiff(names(eap_args), names(defaults))
  if (length(bad) > 0L) {
    lav_msg_stop(gettextf("unknown element(s) in eap_args: %s.",
                          lav_msg_view(bad, "none")))
  }
  out <- modifyList(defaults, eap_args)
  out$adaptive <- length(out$nodes) == 1L && is.na(out$nodes) &&
    is.null(eap_args$draws)
  for (nm in names(defaults)) {
    v <- out[[nm]]
    if (nm == "nodes" && length(v) == 1L && is.na(v)) {
      next # resolved per dimension in lav_predict_eap_i
    }
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1) {
      lav_msg_stop(gettextf("eap_args$%s must be a single positive number.",
                            nm))
    }
    out[[nm]] <- as.integer(round(v))
  }
  out$max_nodes <- 50000L
  if (!is.null(eap_args$max_grid)) {
    out$max_nodes <- max(1000L, out$max_grid)
  }
  out
}

# posterior mean and covariance matrix of the latent scores of one case
# (EAP; Bock & Mislevy 1982), by numerical integration of the posterior
# exp(-f_obj(eta)) over the latent space. The integration is adaptive: it
# is centred at the posterior mode and scaled by the Laplace covariance
# (the inverse Hessian at the mode; the prior covariance when that is not
# available). With eta = mode + sqrt(2) L z, where scale_cov = L L', the
# product Gauss-Hermite rule gives
#
#   E(eta | y) = sum_k p_k eta_k,  p_k propto w_k exp(z_k' z_k - f(eta_k))
#
# (the constant 2^(d/2) |L| cancels in the ratio). When the product grid
# nodes^d exceeds max_grid, importance sampling from the same normal
# approximation replaces the grid: p_k propto exp(-f(eta_k) + z_k' z_k / 2),
# with a fixed seed (reproducible scores; the RNG state of the session is
# left untouched)
lav_predict_eap_i <- function(f_obj = NULL, mode = NULL, scale_cov = NULL,
                              prior_cov = NULL, eap_args = list(), ...) {
  d <- length(mode)
  # scale: a (regularized) Cholesky factor of the Laplace covariance
  l_mat <- NULL
  if (!is.null(scale_cov)) {
    cs <- try(chol((scale_cov + t(scale_cov)) / 2), silent = TRUE)
    if (!inherits(cs, "try-error")) {
      l_mat <- t(cs)
    }
  }
  if (is.null(l_mat)) {
    l_mat <- t(chol((prior_cov + t(prior_cov)) / 2))
  }

  nodes <- eap_args$nodes
  if (is.na(nodes)) {
    nodes <- if (d == 1L) 21L else if (d == 2L) 11L else 7L
  }
  if (nodes^d <= eap_args$max_grid) {
    # product Gauss-Hermite grid
    gh <- lav_integration_gauss_hermite(n = nodes, ndim = d, revert = TRUE)
    z <- gh$x
    log_w <- log(gh$w) + rowSums(z * z)
    eta_k <- sweep(sqrt(2) * z %*% t(l_mat), 2L, mode, "+")
  } else {
    # importance sampling from N(mode, scale_cov) with a fixed seed
    seed_old <- NULL
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      seed_old <- get(".Random.seed", envir = globalenv())
    }
    set.seed(20261029L)
    z <- matrix(rnorm(eap_args$draws * d), ncol = d)
    if (!is.null(seed_old)) {
      assign(".Random.seed", seed_old, envir = globalenv())
    } else {
      rm(".Random.seed", envir = globalenv())
    }
    log_w <- 0.5 * rowSums(z * z)
    eta_k <- sweep(z %*% t(l_mat), 2L, mode, "+")
  }
  log_f <- vapply(seq_len(nrow(eta_k)), function(k) {
    -f_obj(eta_k[k, ], ...)
  }, numeric(1L))
  lw <- log_w + log_f
  ok <- is.finite(lw)
  if (!any(ok)) {
    return(list(eta = mode, acov = matrix(as.numeric(NA), d, d)))
  }
  lw <- lw - max(lw[ok])
  p <- exp(lw)
  p[!ok] <- 0
  p <- p / sum(p)
  eta_mean <- colSums(p * eta_k)
  dev <- sweep(eta_k, 2L, eta_mean)
  acov <- crossprod(sqrt(p) * dev)
  list(eta = eta_mean, acov = acov)
}

# identify identical rows: a number per row of the (numeric) matrix 'x', where
# two rows have the same number if and only if they are identical. The columns
# are combined into a single (exact) integer; as soon as all the rows are known
# to be unique (for example, if there is a continuous variable), we can stop
lav_predict_row_id <- function(x = NULL) {
  n <- nrow(x)
  id <- numeric(n)
  size <- 1 # id is in 0, ..., size - 1
  for (j in seq_len(ncol(x))) {
    values <- unique(x[, j])
    nval <- as.numeric(length(values))
    if (nval == n) {
      return(seq_len(n))
    }
    if (nval == 1) next
    if (size * nval > 2^53) { # largest exact integer: renumber first
      id_values <- unique(id)
      size <- as.numeric(length(id_values))
      if (size == n) {
        return(seq_len(n))
      }
      id <- match(id, id_values) - 1
    }
    id <- id * nval + (match(x[, j], values) - 1)
    size <- size * nval
  }
  id
}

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

# a PSOCK cluster on the local machine. The nodes must use the same version of
# lavaan: also if it was loaded from a library that is not on the default
# library path (the lib.loc= argument of library()), where the nodes would find
# another version of lavaan, or none at all
lav_predict_make_cluster <- function(ncpus = 2L) {
  cl <- parallel::makePSOCKcluster(rep("localhost", ncpus))
  lib <- .libPaths()
  pkg <- getNamespaceInfo("lavaan", "path")
  if (file.exists(file.path(pkg, "Meta", "package.rds"))) { # installed
    lib <- unique(c(dirname(pkg), lib))
  }
  # by name: a function from this namespace would load lavaan in the nodes
  parallel::clusterCall(cl, ".libPaths", lib)
  cl
}

lav_predict_parallel_mode <- function(parallel = "no", ncpus = NULL,
                                      n_tasks = 1L) {
  # number of unique optimisations above which "auto" switches on forking
  auto_threshold <- 1000L

  if (is.null(ncpus) || ncpus < 2L || n_tasks < 2L || parallel == "no") {
    return("no")
  }
  unix <- .Platform$OS.type != "windows"
  if (parallel == "multicore") {
    if (unix) "multicore" else "no"
  } else if (parallel == "snow") {
    "snow"
  } else if (parallel == "auto") {
    # auto only uses fork, and only when there is enough work to gain from it
    if (unix && n_tasks >= auto_threshold) "multicore" else "no"
  } else {
    "no"
  }
}

# observed dependent variables (the dummy ov.y's): their distribution given ALL
# the (regular) latent variables, and the covariates
#
# lav_model_lambda() uses the regression coefficients (BETA) of these variables
# as their factor loadings. This is not sufficient if
# - they have a residual covariance with a latent variable (y ~ f1; f2 ~ f1:
#   sem() adds y ~~ f2 by default), or if they influence a latent variable
# - they depend on another observed dependent variable (y1 ~ f; y2 ~ y1)
# All these variables have a joint normal distribution, so in these cases, use
# the regression of the observed dependent variables on the latent variables
# (and the covariates): the loadings are Cov(y, eta) V(eta)^{-1}, and the
# residuals have covariance matrix V(y) - Cov(y, eta) V(eta)^{-1} Cov(eta, y)
#
# ml = TRUE: the values of the latent variables are the unknown parameters. The
# effects of the observed dependent variables on the latent variables (and the
# corresponding residual covariances) tell us how the latent variables are
# distributed: they are not used
#
# returns a list per block, with the elements 'lambda' (all the loadings, as
# lav_model_lambda()), 'ov_idx' (the dummy ov.y's, empty if BETA is sufficient)
# and 'theta' (their residual covariance matrix, NULL if BETA is sufficient)
lav_predict_ov_y <- function(lavmodel = NULL, ml = FALSE) {
  mm_lambda <- lav_model_lambda(lavmodel = lavmodel, remove_dummy_lv = FALSE,
                                use_wmat = TRUE)
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)

  lapply(seq_along(mm_lambda), function(b) {
    lambda <- mm_lambda[[b]]
    out <- list(lambda = lambda, ov_idx = integer(0L), theta = NULL)
    y_ov_idx <- lavmodel@ov.y.dummy.ov.idx[[b]]
    y_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[b]]
    x_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[b]]
    nlv <- ncol(lambda)
    reg_idx <- setdiff(seq_len(nlv), c(y_lv_idx, x_lv_idx))
    if (length(y_lv_idx) == 0L || length(reg_idx) == 0L) {
      return(out)
    }

    mlist <- lavmodel@GLIST[mm_idx[[b]]]
    if (ml && !is.null(mlist$beta)) {
      # the observed dependent variables with a (direct or indirect) effect on
      # a latent variable
      path <- lav_predict_lv_paths(mlist$beta)
      y_idx <- y_lv_idx[colSums(path[reg_idx, y_lv_idx, drop = FALSE]) > 0]
      mlist$beta[reg_idx, y_idx] <- 0
      mlist$psi[reg_idx, y_idx] <- 0
      mlist$psi[y_idx, reg_idx] <- 0
    }
    veta <- lav_lisrel_vetax(mlist = mlist)
    sd1 <- sqrt(pmax(diag(veta), 0))
    sd1[sd1 == 0] <- 1

    # is BETA sufficient?
    idx <- c(reg_idx, x_lv_idx)
    lambda_y <- lambda[y_ov_idx, , drop = FALSE]
    cov_y <- veta[y_lv_idx, idx, drop = FALSE]
    diff <- (lambda_y %*% veta[, idx, drop = FALSE] - cov_y) /
      tcrossprod(sd1[y_lv_idx], sd1[idx])
    if (all(lambda_y[, y_lv_idx] == 0) && !anyNA(diff) &&
          all(abs(diff) < 1e-10)) {
      return(out)
    }

    cor_x <- veta[idx, idx, drop = FALSE] / tcrossprod(sd1[idx])
    slopes <- (cov_y / tcrossprod(sd1[y_lv_idx], sd1[idx])) %*%
      lav_predict_solve(cor_x)
    slopes[abs(slopes) < 1e-10] <- 0 # no rounding errors
    slopes <- slopes * tcrossprod(sd1[y_lv_idx], 1 / sd1[idx])
    lambda_y[] <- 0
    lambda_y[, idx] <- slopes
    out$lambda[y_ov_idx, ] <- lambda_y
    out$ov_idx <- y_ov_idx
    theta <- veta[y_lv_idx, y_lv_idx, drop = FALSE] - slopes %*% t(cov_y)
    theta <- (theta + t(theta)) / 2
    theta[abs(theta) < 1e-12 * tcrossprod(sd1[y_lv_idx])] <- 0
    out$theta <- unname(theta)
    out
  })
}

# ML scores: the observed dependent variables with a (direct or indirect) effect
# on a latent variable of block 'b' (see lav_predict_ov_y()). Returns
# - ov_idx: those that do not depend on a latent variable themselves: they can
#   be treated as covariates
# - cut_lv_idx: the other ones: (also) indicators of a latent variable
lav_predict_ml_y_effect <- function(lavmodel = NULL, b = 1L) {
  y_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[b]]
  out <- list(ov_idx = integer(0L), cut_lv_idx = integer(0L))
  mlist <- lavmodel@GLIST[lav_model_group_mm_indices(lavmodel@nmat)[[b]]]
  if (length(y_lv_idx) > 0L && !is.null(mlist$beta)) {
    path <- lav_predict_lv_paths(mlist$beta)
    reg_idx <- setdiff(seq_len(ncol(path)),
                       c(y_lv_idx, lavmodel@ov.x.dummy.lv.idx[[b]]))
    effect <- colSums(path[reg_idx, y_lv_idx, drop = FALSE]) > 0
    depends <- rowSums(path[y_lv_idx, reg_idx, drop = FALSE]) > 0
    out$ov_idx <- lavmodel@ov.y.dummy.ov.idx[[b]][effect & !depends]
    out$cut_lv_idx <- y_lv_idx[effect & depends]
  }
  out
}

# ML scores: a list with the model-implied moments of block 'b' ('true'), and
# the moments that are used to compute the scores ('model'), without the effects
# of the observed variables 'cut_lv_idx' on the latent variables. Both contain
# 'sigma' and 'veta', and 'cov': the covariances of the observed with the latent
# variables. lambda: see lav_predict_ov_y(), with ml = TRUE
lav_predict_ml_moments <- function(lavmodel = NULL, b = 1L, sigma = NULL,
                                   veta = NULL, lambda = NULL,
                                   cut_lv_idx = integer(0L)) {
  dummy_lv_idx <- c(lavmodel@ov.y.dummy.lv.idx[[b]],
                    lavmodel@ov.x.dummy.lv.idx[[b]])
  dummy_ov_idx <- c(lavmodel@ov.y.dummy.ov.idx[[b]],
                    lavmodel@ov.x.dummy.ov.idx[[b]])
  lambda[dummy_ov_idx, ] <- 0
  lambda[cbind(dummy_ov_idx, dummy_lv_idx)] <- 1
  true <- list(sigma = sigma, veta = veta, cov = lambda %*% veta)
  if (length(cut_lv_idx) == 0L) {
    return(list(true = true, model = true))
  }

  mlist <- lavmodel@GLIST[lav_model_group_mm_indices(lavmodel@nmat)[[b]]]
  reg_idx <- setdiff(seq_len(ncol(lambda)), dummy_lv_idx)
  mlist$beta[reg_idx, cut_lv_idx] <- 0
  mlist$psi[reg_idx, cut_lv_idx] <- 0
  mlist$psi[cut_lv_idx, reg_idx] <- 0
  # (the variance of a composite does not depend on these effects)
  mlist <- lav_lisrel_comp_set_intresvar(mlist)
  veta <- lav_lisrel_vetax(mlist = mlist)
  list(true = true, model = list(
    sigma = lav_lisrel_sigma(mlist = mlist), veta = veta, cov = lambda %*% veta
  ))
}

# ML scores: the latent variables that are scored together ('tcols'), and their
# loadings ('lambda'; values up to 'tol' are zero): all the factors with
# indicators, and every layer of higher-order factors (see
# lav_predict_collapse()). 'cols': the scores that are used
lav_predict_ml_layers <- function(lavmodel = NULL, b = 1L, lambda = NULL,
                                  lambda_star = NULL, fixes = NULL) {
  reg_idx <- setdiff(seq_len(ncol(lambda)), c(
    lavmodel@ov.y.dummy.lv.idx[[b]], lavmodel@ov.x.dummy.lv.idx[[b]]
  ))
  tcols <- reg_idx[colSums(lambda[, reg_idx, drop = FALSE] != 0) > 0]
  layers <- list(list(lambda = lambda, tol = 0, tcols = tcols, cols = tcols))
  for (fx in fixes) {
    layers <- c(layers, list(list(
      lambda = lambda_star, tol = 1e-12, # (rounding errors)
      tcols = intersect(fx$tcols, reg_idx), cols = fx$cols
    )))
  }
  layers
}

# single-level models, continuous data: the coefficients of the ML (Bartlett)
# scores if an observed dependent variable has an effect on a latent variable,
# or if a covariate is missing. The latent variables are unknown constants:
# - the variables that can be treated as covariates (x_idx: the covariates, and
#   see lav_predict_ml_y_effect()) are conditioned on. If they are missing, they
#   are random, given the observed ones; their effects on the latent variables
#   are not used
# - the effects of the other ones on the latent variables are not used
# (otherwise, the loadings do not agree with Sigma, and these variables are
# used as if they are indicators)
#
# mom: see lav_predict_ml_moments(); layers: see lav_predict_ml_layers();
# x_lv_idx, x_ov_idx: the dummies of the covariates; obs: the observed variables
# Returns the coefficients for the (centered) values of these variables. As for
# the usual Bartlett scores, the rows of the latent variables without indicators
# and of the dummies of the dependent variables are zero
lav_predict_ml_fsc <- function(mom = NULL, layers = NULL, x_idx = integer(0L),
                               x_lv_idx = integer(0L), x_ov_idx = integer(0L),
                               obs = NULL, cut_flag = FALSE) {
  sigma <- mom$true$sigma
  # the expected values of the covariates, given the observed ones
  x_obs <- intersect(x_idx, obs)
  b_x <- matrix(0, length(x_idx), length(x_obs))
  x_cov <- sigma[x_idx, x_idx, drop = FALSE]
  if (length(x_obs) > 0L) {
    b_x <- sigma[x_idx, x_obs, drop = FALSE] %*%
      lav_predict_2l_solve(sigma[x_obs, x_obs, drop = FALSE])
    x_cov <- x_cov - b_x %*% sigma[x_obs, x_idx, drop = FALSE]
  }
  known <- x_idx %in% x_obs
  b_x[known, ] <- diag(length(x_obs))
  x_cov[known, ] <- 0
  x_cov[, known] <- 0
  gx <- lav_predict_2l_given_x(
    true = mom$true, model = mom$model, x_idx = x_idx, x_cov = x_cov,
    cut_flag = cut_flag
  )

  # the other observed variables
  pos <- which(gx$keep %in% obs)
  y_idx <- gx$keep[pos]
  sigma_y <- gx$sigma
  if (cut_flag) {
    sigma_y <- sigma_y + gx$delta
  }

  out <- matrix(0, ncol(mom$true$cov), nrow(sigma))
  for (layer in layers) {
    # (without any observed indicator: zero)
    ind <- abs(layer$lambda[obs, layer$tcols, drop = FALSE]) > layer$tol
    tcols <- layer$tcols[colSums(ind) > 0]
    cols <- intersect(layer$cols, tcols)
    if (length(cols) == 0L) next
    z <- layer$lambda[gx$keep, tcols, drop = FALSE]
    sigma_l <- sigma_y
    if (gx$unknown_x) {
      # y = z eta + direct x + e, where x is not known: remove the covariances
      # of z eta and direct x (the variance of z eta has no influence)
      x <- gx$x_part
      x_lv <- x$cov[, tcols, drop = FALSE]
      direct <- (x$sigma - z %*% t(x_lv)) %*% x$sigma_x_inv
      tmp <- z %*% t(x_lv) %*% x$sigma_x_inv %*% x$x_cov %*% t(direct)
      sigma_l <- sigma_l - tmp - t(tmp)
    }
    z <- z[pos, , drop = FALSE]
    omega <- lav_predict_2l_solve(sigma_l[pos, pos, drop = FALSE])
    fsc <- lav_predict_2l_solve_info(t(z) %*% omega %*% z) %*% t(z) %*% omega
    fsc <- fsc[match(cols, tcols), , drop = FALSE]
    out[cols, y_idx] <- fsc
    out[cols, x_obs] <- (gx$lv_slopes[cols, , drop = FALSE] -
      fsc %*% gx$y_slopes[pos, , drop = FALSE]) %*% b_x
  }
  ok <- x_ov_idx %in% obs
  out[cbind(x_lv_idx, x_ov_idx)[ok, , drop = FALSE]] <- 1
  out[, obs, drop = FALSE]
}

# ML (Bartlett) scores of higher-order factors: collapse the measurement
# chain, just like in sam(): LAMBDA.star = LAMBDA %*% solve(I - B), where B
# only contains the factor loadings of the higher-order factors (the rows
# of the latent indicators); for each higher-order factor, the columns of
# LAMBDA.star for its 'layer' (the factor itself + all factors that are
# neither an ancestor nor a descendant in the measurement chain, keeping
# only the topmost ones) define a collapsed measurement model
# y = LAMBDA.star ETA2 + epsilon.star. For continuous data, the (Sigma.inv
# form of the) Bartlett mapping based on these columns provides the
# mapping-matrix row for that factor; for categorical data, see
# lav_predict_ml_empty(). Factors of the same layer share the same mapping
#
# returns a list per block, with elements ib_inv = solve(I - B), lambda_star
# and fixes (a list per layer, with tcols: the columns of the layer, and cols:
# the higher-order factors); NULL if there are no higher-order factors
lav_predict_collapse <- function(lavmodel = NULL, lavpta = NULL,
                                 mm_lambda = NULL) {
  out <- vector("list", length = length(mm_lambda))
  lambda_mm_idx <- which(names(lavmodel@GLIST) == "lambda")
  mm_idx_block <- lav_model_group_mm_indices(lavmodel@nmat)
  for (b in seq_along(mm_lambda)) {
    lv_ind_names <- lavpta$vnames$lv.ind[[b]]
    if (length(lv_ind_names) == 0L) next
    empty_idx <- which(apply(mm_lambda[[b]], 2L, function(x) all(x == 0)))
    if (length(empty_idx) == 0L) next
    mlist <- lavmodel@GLIST[mm_idx_block[[b]]]
    if (is.null(mlist$beta)) next
    lv_names <- lavmodel@dimNames[[lambda_mm_idx[b]]][[2L]]
    # keep only the rows of the latent indicators; other (structural)
    # regressions must not enter the collapsed loadings
    this_beta <- mlist$beta
    this_beta[is.na(this_beta)] <- 0
    keep_row_idx <- match(lv_ind_names, lv_names)
    bstar <- matrix(0, nrow = nrow(this_beta), ncol = ncol(this_beta))
    bstar[keep_row_idx, ] <- this_beta[keep_row_idx, , drop = FALSE]
    ib_inv <- solve(diag(nrow(bstar)) - bstar)
    lambda_star_b <- mm_lambda[[b]] %*% ib_inv
    # reach[r, j] = TRUE: factor j influences factor r through the
    # measurement chain (r is a latent indicator of j, possibly indirectly)
    reach <- abs(ib_inv) > 1e-12
    diag(reach) <- FALSE
    # the factors we can fix: empty column in LAMBDA, but non-empty
    # column in LAMBDA.star
    fix_idx <- empty_idx[apply(lambda_star_b[, empty_idx, drop = FALSE],
                               2L, function(x) any(x != 0))]
    if (length(fix_idx) == 0L) next
    fixes <- list()
    for (j in fix_idx) {
      # this factor's layer: neither ancestors nor descendants of j, ...
      allowed <- which(!reach[j, ] & !reach[, j])
      # ... keeping only the topmost factors (no ancestor within the set)
      tcols <- allowed[!apply(reach[allowed, allowed, drop = FALSE],
                              1L, any)]
      key <- paste(tcols, collapse = "-")
      if (is.null(fixes[[key]])) {
        fixes[[key]] <- list(tcols = tcols, cols = j)
      } else {
        fixes[[key]]$cols <- c(fixes[[key]]$cols, j)
      }
    }
    out[[b]] <- list(ib_inv = ib_inv, lambda_star = lambda_star_b,
                     fixes = fixes)
  }
  out
}

# two-level models: the posterior covariance matrices (given all the data) of
# the between (level = 2) or within (level = 1) components of the observed
# variables, in the order of the variables of this level. Returns the distinct
# matrices ('cov'), and for every cluster (level = 2) or case (level = 1), the
# index of its matrix ('idx')
lav_predict_2l_post_cov <- function(lp = NULL, implied = NULL, level = 1L,
                                    missing_flag = FALSE, y1 = NULL,
                                    y2 = NULL, mp = NULL) {
  cluster_idx <- lp$cluster.idx[[2]]
  nclusters <- lp$nclusters[[2]]
  ov_idx <- lp$ov.idx
  between_idx <- lp$between.idx[[2]]
  # the variables that are not between-only, in the order of the data
  y_idx <- setdiff(seq_len(length(unique(unlist(ov_idx)))), between_idx)
  ny <- length(y_idx)
  out <- lav_mvn_cl_implied22l(lp = lp, implied = implied)

  # from the order of the data to the order of the variables of this level;
  # the variables that are not in 'x' are observed: no posterior variance
  to_level <- function(x, idx) {
    pos <- match(idx, ov_idx[[level]])
    ok <- which(!is.na(pos))
    v <- matrix(0, length(ov_idx[[level]]), length(ov_idx[[level]]))
    v[pos[ok], pos[ok]] <- x[ok, ok]
    v
  }

  if (!missing_flag) {
    # these only depend on the size of the cluster
    cluster_size <- lav_cl_wt_counts(lp)$cluster_size
    sizes <- unique(cluster_size)
    sigma_1 <- cbind(out$sigma_yz, out$sigma_b)
    cov_list <- lapply(sizes, function(nj) {
      omega_j <- rbind(
        cbind(out$sigma_zz, t(out$sigma_yz)),
        cbind(out$sigma_yz, out$sigma_w / nj + out$sigma_b)
      )
      to_level(out$sigma_b - sigma_1 %*% solve(omega_j, t(sigma_1)), y_idx)
    })
    idx <- match(cluster_size, sizes)
    if (level == 1L) {
      idx <- idx[cluster_idx]
    }
    return(list(cov = cov_list, idx = idx))
  }

  post <- lav_mvn_cl_mi_posterior(
    y1 = y1, y2 = y2, lp = lp, mp = mp, out = out
  )
  nb <- length(post$both_idx)
  if (level == 2L) {
    # the between components, and the missing between-only variables
    cov_list <- lapply(seq_len(nclusters), function(j) {
      z_idx <- integer(0L)
      if (length(between_idx) > 0L) {
        z_idx <- between_idx[post$zmis_q[[post$zpat2j[j]]]]
      }
      to_level(post$c1[[j]], c(lp$both.idx[[2]], z_idx))
    })
    return(list(cov = cov_list, idx = seq_len(nclusters)))
  }

  # level 1: one matrix for every combination of a cluster and a missing data
  # pattern. For the missing values: given the within components of the
  # observed values, they have a (residual) variance of their own
  both_pos <- match(lp$both.idx[[2]], y_idx)
  cov_list <- list()
  idx <- integer(length(cluster_idx))
  for (p in seq_len(mp$npatterns)) {
    o_idx <- which(mp$pat[p, ])
    na_idx <- which(!mp$pat[p, ])
    case_idx <- mp$case.idx[[p]]
    b <- matrix(0, ny, length(o_idx))
    b[cbind(o_idx, seq_along(o_idx))] <- 1
    resid <- matrix(0, ny, ny)
    if (length(na_idx) > 0L) {
      b[na_idx, ] <- post$breg[[p]]
      resid[na_idx, na_idx] <- post$ccond[[p]]
    }
    j_idx <- unique(cluster_idx[case_idx])
    idx[case_idx] <- length(cov_list) + match(cluster_idx[case_idx], j_idx)
    cov_list <- c(cov_list, lapply(j_idx, function(j) {
      v <- matrix(0, ny, ny)
      v[both_pos, both_pos] <- post$c1[[j]][seq_len(nb), seq_len(nb)]
      to_level(b %*% v[o_idx, o_idx, drop = FALSE] %*% t(b) + resid, y_idx)
    }))
  }
  # cases without any observed value: nothing is known
  if (length(mp$empty.idx) > 0L) {
    cov_list <- c(cov_list, list(to_level(out$sigma_w, y_idx)))
    idx[mp$empty.idx] <- length(cov_list)
  }

  list(cov = cov_list, idx = idx)
}

# factor scores - EBM or ML
lav_predict_eta_ebm_ml <- function(lavobject = NULL, # for convenience
                                   # sub objects
                                   lavmodel = NULL, lavdata = NULL,
                                   lavsamplestats = NULL, lavpta = NULL,
                                   # optional new data
                                   data_obs = NULL, exo = NULL,
                                   se = "none", acov = "none", level = 1L,
                                   ml = FALSE, eap = FALSE,
                                   eap_args = list(), transform = FALSE,
                                   optim_method = "newton",
                                   parallel = "no", ncpus = NULL, cl = NULL,
                                   local_independence = FALSE,
                                   ml_inf = FALSE) {
  optim_method <- tolower(optim_method)

  if (!optim_method %in% c("newton", "bfgs", "nlminb")) {
    lav_msg_stop(gettext(
      "optim_method must be \"newton\", \"bfgs\" or \"nlminb\"."))
  }

  # EAP (posterior means by numerical integration): the posterior mode and
  # its Laplace covariance (computed below for every case) centre and scale
  # the integration; see lav_predict_eap_i() for the settings
  if (eap) {
    ml <- FALSE
    eap_args <- lav_predict_eap_args(eap_args)
  }

  # parallelisation: the per-case optimisation below is embarrassingly parallel
  # and fully deterministic (no RNG handling needed). Resolve the number of
  # cores now; the actual serial/parallel decision is made per group, once the
  # number of unique cases to optimise is known (see lav_predict_parallel_mode).
  parallel <- parallel[1L]
  own_cl <- NULL
  on.exit(if (!is.null(own_cl)) parallel::stopCluster(own_cl), add = TRUE)
  if (parallel != "no" && is.null(ncpus)) {
    # CRAN policy: never use more than 2 cores by default; users may request
    # more explicitly via ncpus=.
    ncpus <- min(2L, max(1L, parallel::detectCores() - 2L, na.rm = TRUE))
  }
  if (parallel != "no") {
    loadNamespace("parallel")
  }

  ### FIXME: if all indicators of a factor are normal, can we not
  ###        just use the `classic' regression method??
  ###        (perhaps after whitening, to get uncorrelated factors...)

  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavmodel <- lav_model_delta_absorb(lavobject@Model)
    lavdata <- lavobject@Data
    lavsamplestats <- lavobject@SampleStats
    lavpta <- lavobject@pta
  } else {
    stopifnot(
      !is.null(lavmodel), !is.null(lavdata),
      !is.null(lavsamplestats)
    )
  }

  # new data?
  if (is.null(data_obs)) {
    data_obs <- lavdata@X
  }
  if (is.null(exo)) {
    exo <- lavdata@eXo
  }

  # se?
  if (acov != "none") {
    se <- acov # acov implies SE
  }
  # For categorical data the factor scores are posterior-mode (EBM) or ML
  # estimates obtained by numerical optimisation. Their standard errors are
  # based on the curvature of the objective at the optimum: the (co)variance
  # matrix is the inverse of the Hessian of the negative log-posterior (EBM) or
  # negative log-likelihood (ML), i.e. a Laplace/observed-information
  # approximation. Unlike the linear-Gaussian case, this curvature depends on
  # the response pattern, so the standard errors differ from one (pattern of)
  # observation(s) to the next.
  se_flag <- (se != "none")
  acov_flag <- (acov != "none")
  if (se_flag) {
    se_1 <- vector("list", length = lavdata@ngroups)
    if (acov_flag) {
      acov_1 <- vector("list", length = lavdata@ngroups)
    }
  }

  # exogenous covariates as ov.x dummies (conditional.x = FALSE): there is
  # no eXo; the values of the covariates are in the data (and are needed as
  # 'exo' values for the dummy lv's)
  x_dummy_flag <- vapply(lavmodel@ov.x.dummy.ov.idx, length, integer(1L)) > 0L
  if (any(x_dummy_flag)) {
    if (is.null(exo)) {
      exo <- vector("list", length = lavdata@ngroups)
    }
    for (g in which(x_dummy_flag)) {
      if (is.null(exo[[g]])) {
        exo[[g]] <- data_obs[[g]][, lavmodel@ov.x.dummy.ov.idx[[g]],
                                  drop = FALSE]
      }
    }
  }

  vetax <- lav_model_vetax(lavmodel = lavmodel)
  # ov.x dummies: the prior of the (regular) latent variables is their
  # distribution GIVEN the covariates: remove the (co)variances of the
  # covariates (in PSI) before propagating through (I-B)^-1
  for (g in which(x_dummy_flag)) {
    mm_idx_g <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    mlist_g <- lavmodel@GLIST[mm_idx_g]
    x_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[g]]
    mlist_g$psi[x_lv_idx, ] <- 0
    mlist_g$psi[, x_lv_idx] <- 0
    vetax[[g]] <- lav_lisrel_vetax(
      mlist = mlist_g,
      lv_dummy_idx = c(lavmodel@ov.y.dummy.lv.idx[[g]], x_lv_idx)
    )
  }
  vetax_inv <- vetax
  for (g in seq_len(lavdata@ngroups)) {
    if (nrow(vetax[[g]]) > 0L) {
      vetax_inv[[g]] <- solve(vetax[[g]])
    }
  }
  vague_prior <- lapply(vetax, lav_predict_vague_prior)
  eetax <- lav_model_eetax(
    lavmodel = lavmodel, lavsamplestats = lavsamplestats,
    exo = exo, nobs = lapply(data_obs, NROW),
    remove_dummy_lv = TRUE
  ) ## FIXME?
  mm_theta <- lav_model_theta(lavmodel = lavmodel)

  # transform: the transformation is conditional on all the exogenous covariates
  if (transform) {
    given_x <- lav_predict_eta_given_x(
      lavmodel = lavmodel, lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavpta = lavpta, data_obs = data_obs, exo = exo, eetax = eetax,
      vetax = vetax
    )
  }

  # observed dependent variables: given all the latent variables, see
  # lav_predict_ov_y(). Only used if their regression coefficients are not
  # sufficient (ov_idx is empty otherwise)
  ov_y <- lav_predict_ov_y(lavmodel = lavmodel, ml = ml)
  mean_y <- vector("list", length = lavdata@ngroups)
  if (any(vapply(ov_y, function(x) length(x$ov_idx), integer(1L)) > 0L)) {
    eetax_all <- lav_model_eetax(
      lavmodel = lavmodel, lavsamplestats = lavsamplestats,
      exo = exo, nobs = lapply(data_obs, NROW), remove_dummy_lv = FALSE
    )
    for (g in seq_len(lavdata@ngroups)) {
      ov_idx <- ov_y[[g]]$ov_idx
      if (length(ov_idx) == 0L) next
      mm_theta[[g]][ov_idx, ov_idx] <- ov_y[[g]]$theta
      # their means, for every case
      mean_y[[g]] <- unname(
        eetax_all[[g]][, lavmodel@ov.y.dummy.lv.idx[[g]], drop = FALSE]
      )
    }
  }

  # composites: the indicators are not independent given the composite, see
  # lav_predict_comp_scores(). For these models, only the default optimization
  # method is available
  comp_g <- lapply(lav_model_group_mm_indices(lavmodel@nmat), function(idx) {
    lav_predict_comp_setup(lavmodel@GLIST[idx])
  })
  comp_idx_g <- lapply(comp_g, function(x) unlist(lapply(x, "[[", "idx")))
  if (length(unlist(comp_g)) > 0L && optim_method != "newton") {
    lav_msg_warn(gettextf(
      "for models with composites, only %s is available.",
      "optim_method = \"newton\""))
    optim_method <- "newton"
  }

  # check for zero entries in THETA (new in 0.6-4)
  for (g in seq_len(lavdata@ngroups)) {
    if (any(diag(mm_theta[[g]]) == 0)) {
      lav_msg_stop(gettext(
        "(residual) variance matrix THETA contains zero elements
        on the diagonal."))
    }
  }

  # residual covariances (issue #650): if THETA is diagonal, the conditional
  # density P(y_i | eta_i) is the product of the univariate (item) densities.
  # Otherwise, the indicators fall apart in blocks (the connected components
  # of THETA); the density is the product of the joint (multivariate normal)
  # block densities. The (exogenous) ov.x dummies are conditioned on, and
  # never part of a block. If local_independence = TRUE, the residual
  # covariances are ignored (the old behavior, before issue #650).
  theta_blocks_g <- lapply(seq_len(lavdata@ngroups), function(gg) {
    if (local_independence) {
      return(NULL)
    }
    lav_predict_theta_blocks(
      theta = mm_theta[[gg]],
      var_type = lav_predict_ov_type(lavdata, g = gg),
      exclude = c(lavmodel@ov.x.dummy.ov.idx[[gg]], comp_idx_g[[gg]])
    )
  })

  # Model matrices per group, used by the conditional-density evaluation. They
  # are loop-invariant within a group, so we extract them once here instead of
  # rebuilding them on every objective evaluation (the objective is called many
  # times per case by the optimiser).
  fy_mlist_g <- lapply(seq_len(lavdata@ngroups), function(gg) {
    mm_idx <- 1:lavmodel@nmat[gg] + cumsum(c(0, lavmodel@nmat))[gg]
    lavmodel@GLIST[mm_idx]
  })

  # RAW thresholds per group, interleaved with zeros for the numeric
  # variables. The conditional density evaluation below uses the full
  # linear predictor E(y*|eta_i, x_i) = NU + LAMBDA eta_i
  # (lav_lisrel_eyetax), with eta_i the FULL latent score (including any
  # latent means and exogenous effects). The thresholds must therefore be
  # the raw tau parameters: the model-implied thresholds of
  # lav_model_th() already absorb (NU + LAMBDA (I-B)^-1 ALPHA), and using
  # them together with the full linear predictor would remove the mean
  # structure twice (visible with multigroup latent means/intercepts, or
  # exogenous covariates; for a single group without covariates both
  # versions coincide).
  th_1 <- lapply(seq_len(lavdata@ngroups), function(gg) {
    th_idx_gg <- lavmodel@th.idx[[gg]]
    tau_gg <- fy_mlist_g[[gg]]$tau
    th_gg <- numeric(length(th_idx_gg))
    if (!is.null(tau_gg)) {
      th_gg[th_idx_gg > 0L] <- tau_gg[, 1L]
    }
    th_gg
  })

  # local objective function: x = lv values. The per-case dummy ov.y values are
  # passed in (rather than read via a case index 'i') so the objective does not
  # depend on the enclosing loop variable -- this lets us evaluate cases via
  # lapply()/mclapply() instead of a for() loop.
  f_eta_i <- function(x, y_i, x_i, mu_i, dummy_y, mean_y_i) {
    # the full latent score 'x' is passed to the conditional density
    # (evaluated against the RAW thresholds; see th_1 above); only the
    # prior term below uses the deviation from the conditional mean mu_i
    # add 'dummy' values (if any) for ov.y
    if (x_dummy_flag[g]) {
      # full latent vector: regular lv's, ov.y dummies, ov.x dummies
      x2 <- numeric(ncol(fy_mlist_g[[g]]$lambda))
      x2[seq_along(x)] <- x
      x2[lavmodel@ov.y.dummy.lv.idx[[g]]] <- dummy_y
      x2[lavmodel@ov.x.dummy.lv.idx[[g]]] <- x_i
    } else if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
      x2 <- c(x, dummy_y)
    } else {
      x2 <- x
    }

    # conditional density of y, given eta.i(=x)
    log_fy <- lav_predict_fy_eta_i(
      lavmodel = lavmodel,
      lavdata = lavdata,
      lavsamplestats = lavsamplestats,
      y_i = y_i,
      x_i = x_i,
      eta_i = matrix(x2, nrow = 1L), # <---- eta!
      theta_sd = theta_sd,
      th = th,
      th_idx = th_idx,
      g = g,
      log = TRUE,
      mlist = fy_mlist_g[[g]],
      theta_blocks = theta_blocks_g[[g]],
      ov_y_idx = ov_y[[g]]$ov_idx,
      ov_y_hat = if (!is.null(mean_y_i)) {
        mean_y_i + (x - as.numeric(mu_i)) %*% t(ov_y[[g]]$lambda[
          ov_y[[g]]$ov_idx, seq_along(x), drop = FALSE
        ])
      }
    )

    if (ml) {
      # NOTE: 'true' ML is simply  -1*sum(log.fy)
      #  - but there is no upper/lower bound for the extrema:
      #    a pattern of all (in)correct drives the 'theta' parameter
      #    towards +/- Inf
      # - therefore, we add a vague prior, just to stabilize; see
      #   lav_predict_vague_prior()
      #
      diff <- t(x) - mu_i
      v <- vague_prior[[g]]
      tmp <- as.numeric(0.5 * diff %*% v %*% t(diff))
      out <- 1 + tmp - sum(log_fy, na.rm = TRUE)
    } else {
      diff <- t(x) - mu_i
      v <- vetax_inv[[g]]
      tmp <- as.numeric(0.5 * diff %*% v %*% t(diff))
      out <- tmp - sum(log_fy, na.rm = TRUE)
    }
    out
  }

  # ML: factors without observed indicators
  if (ml && ml_inf) {
    mm_lambda <- lapply(ov_y, "[[", "lambda") # (including the composites)
    collapsed <- vector("list", length = lavdata@ngroups)
    if (!is.null(lavpta) && !is.null(lavpta$vnames$lv.ind)) {
      collapsed <- lav_predict_collapse(
        lavmodel = lavmodel, lavpta = lavpta, mm_lambda = mm_lambda
      )
    }
    empty_names <- character(0L) # only if transform = TRUE
  }

  fs <- vector("list", length = lavdata@ngroups)
  for (g in seq_len(lavdata@ngroups)) {
    nfac <- ncol(vetax[[g]])
    nfac2 <- nfac
    if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
      nfac2 <- nfac2 + length(lavmodel@ov.y.dummy.lv.idx[[g]])
    }
    fs[[g]] <- matrix(as.numeric(NA), nrow(data_obs[[g]]), nfac2)

    # special case: no regular lv's
    if (nfac == 0) {
      # impute dummy ov.y (if any)
      fs[[g]][, lavmodel@ov.y.dummy.ov.idx[[g]]] <-
        data_obs[[g]][, lavmodel@ov.y.dummy.ov.idx[[g]], drop = FALSE]
      next
    }

    ## FIXME: factor scores not identical (but close) to Mplus
    #         if delta elements not equal to 1??
    # mm_in_group <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    # mlist <- lavmodel@GLIST[mm_in_group]

    # check for negative values
    neg_var_idx <- which(diag(mm_theta[[g]]) < 0)
    if (length(neg_var_idx) > 0) {
      lav_msg_warn(
        gettext("factor scores could not be computed due to at least
                one negative (residual) variance"))
      next
    }

    # common values
    theta_sd <- sqrt(diag(mm_theta[[g]]))
    th <- th_1[[g]]
    th_idx <- lavmodel@th.idx[[g]]

    # Casewise optimisation. Two cases that share the same inputs -- the data
    # row y_i, the exogenous covariates x_i, and the conditional mean mu_i --
    # define exactly the same objective function and starting value; since the
    # optimiser is deterministic, they yield identical factor scores. We
    # therefore optimise once per unique combination and copy the result to all
    # matching cases. For categorical data many cases share the same response
    # pattern, so this can reduce the number of optimisations by an order of
    # magnitude.
    n <- nrow(data_obs[[g]])

    # key each case by everything the objective depends on; only identical rows
    # are ever merged. If there are no identical rows, this takes little time
    # compared to the optimisation (see lav_predict_row_id())
    key_cols <- list(data_obs[[g]], eetax[[g]])
    if (!is.null(exo[[g]])) {
      key_cols <- c(key_cols, list(exo[[g]]))
    }
    case_key <- lav_predict_row_id(do.call(cbind, key_cols))
    rep_idx <- which(!duplicated(case_key)) # one representative case / pattern
    case_map <- rep_idx[match(case_key, case_key[rep_idx])] # case -> rep row

    # optimise the latent scores for a single (representative) case 'i'.
    # Returns a list with the score 'eta' (incl. any dummy ov.y values) and,
    # when requested, the standard errors 'se' and sampling covariance 'acov'
    # of the (regular) latent scores.
    solve_i <- function(i) {
      # eXo?
      if (!is.null(exo[[g]])) {
        x_i <- exo[[g]][i, , drop = FALSE]
      } else {
        x_i <- NULL
      }
      mu_i <- eetax[[g]][i, , drop = FALSE]
      mean_y_i <- mean_y[[g]][i, , drop = FALSE]
      y_i <- data_obs[[g]][i, , drop = FALSE]

      # dummy ov.y values for this case (passed to the objective and appended
      # to the score below)
      if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
        dummy_y <- data_obs[[g]][i, lavmodel@ov.y.dummy.ov.idx[[g]],
          drop = FALSE
        ]
      } else {
        dummy_y <- NULL
      }

      start_1 <- numeric(nfac) # initial values for eta
      se_i <- rep(as.numeric(NA), nfac)
      acov_i <- matrix(as.numeric(NA), nfac, nfac)

      if (!all(is.na(y_i)) && length(comp_g[[g]]) == 0L) {
        # find best values for eta.i
        if (optim_method == "nlminb") {
          out <- nlminb(
            start = start_1, objective = f_eta_i,
            gradient = NULL, # for now
            control = list(rel.tol = 1e-8),
            y_i = y_i, x_i = x_i, mu_i = mu_i, dummy_y = dummy_y,
            mean_y_i = mean_y_i
          )
        } else { # "bfgs", or fallback for "newton"
          out <- optim(
            par = start_1, fn = f_eta_i,
            gr = NULL,
            control = list(reltol = 1e-8, fnscale = 1.1),
            method = "BFGS",
            y_i = y_i, x_i = x_i, mu_i = mu_i, dummy_y = dummy_y,
            mean_y_i = mean_y_i
          )
        }
        if (out$convergence == 0L) {
          eta_reg <- out$par

          # standard errors from the curvature of the objective at the
          # optimum: f_eta_i is the negative log-posterior (EBM) or negative
          # log-likelihood (ML), so its Hessian at the mode is the inverse of
          # the (Laplace) sampling covariance of the latent scores.
          if (se_flag || eap) {
            hess <- try(stats::optimHess(eta_reg, f_eta_i,
              y_i = y_i, x_i = x_i, mu_i = mu_i, dummy_y = dummy_y,
            mean_y_i = mean_y_i
            ), silent = TRUE)
            if (!inherits(hess, "try-error")) {
              tmp_acov <- try(solve(hess), silent = TRUE)
              if (!inherits(tmp_acov, "try-error")) {
                acov_i <- tmp_acov
                tmp_d <- diag(tmp_acov)
                tmp_d[tmp_d < 0] <- as.numeric(NA) # catch non-pd Hessians
                se_i <- sqrt(tmp_d)
              }
            }
          }

          # EAP: integrate the posterior (centred at the mode, scaled by
          # the Laplace covariance; the prior covariance when the latter is
          # not available); the "se" and "acov" are then the posterior
          # standard deviations and the posterior covariance matrix
          if (eap) {
            post <- NULL
            if (eap_args$adaptive) {
              post <- eap_batch_i(i, mode = eta_reg, acov = acov_i)
            }
            if (is.null(post)) {
              post <- lav_predict_eap_i(
                f_obj = f_eta_i, mode = eta_reg,
                scale_cov = if (all(is.finite(acov_i))) acov_i else NULL,
                prior_cov = vetax[[g]], eap_args = eap_args,
                y_i = y_i, x_i = x_i, mu_i = mu_i, dummy_y = dummy_y,
                mean_y_i = mean_y_i
              )
            }
            eta_reg <- post$eta
            if (se_flag) {
              acov_i <- post$acov
              se_i <- sqrt(pmax(diag(post$acov), 0))
            }
          }
        } else {
          eta_reg <- rep(as.numeric(NA), nfac)
        }
      } else {
        eta_reg <- rep(as.numeric(NA), nfac)
      }

      # add dummy ov.y lv values
      eta_i <- eta_reg
      if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
        eta_i <- c(eta_i, dummy_y)
      }

      list(eta = eta_i, se = se_i, acov = acov_i)
    }

    # the input for the computations for all unique cases at once
    batch_dat <- function() {
      y_u <- unname(data_obs[[g]][rep_idx, , drop = FALSE])
      x_u <- NULL
      if (!is.null(exo[[g]])) {
        x_u <- exo[[g]][rep_idx, , drop = FALSE]
      }
      # the linear predictor is a linear function of the (regular) latent
      # scores x: yhat_i = offset_i + Lambda x_i
      eta_0 <- matrix(0, nrow(y_u), max(nfac2,
        if (x_dummy_flag[g]) ncol(fy_mlist_g[[g]]$lambda) else 0L))
      y_dummy_idx <- lavmodel@ov.y.dummy.lv.idx[[g]]
      if (length(y_dummy_idx) > 0L) {
        eta_0[, y_dummy_idx] <- y_u[, lavmodel@ov.y.dummy.ov.idx[[g]]]
      }
      if (x_dummy_flag[g]) {
        eta_0[, lavmodel@ov.x.dummy.lv.idx[[g]]] <- x_u
      }
      offset <- unname(lav_lisrel_eyetax(
        mlist = fy_mlist_g[[g]], exo = x_u, eta = eta_0,
        n = nrow(y_u), sample_mean = lavsamplestats@mean[[g]],
        ov_y_dummy_ov_idx = lavmodel@ov.y.dummy.ov.idx[[g]],
        ov_x_dummy_ov_idx = lavmodel@ov.x.dummy.ov.idx[[g]],
        ov_y_dummy_lv_idx = y_dummy_idx,
        ov_x_dummy_lv_idx = lavmodel@ov.x.dummy.lv.idx[[g]],
        delta = FALSE, direct_x = TRUE
      ))
      # Lambda: directly from the model matrices, as in lav_lisrel_eyetax() (a
      # difference of two linear predictors is not accurate if an intercept is
      # large). The latent variables also have an effect through the observed
      # dependent variables (that may have effects on each other)
      lambda_g <- unname(fy_mlist_g[[g]]$lambda)
      lambda_u <- lambda_g[, seq_len(nfac), drop = FALSE]
      if (length(y_dummy_idx) > 0L && !is.null(fy_mlist_g[[g]]$beta)) {
        beta_g <- unname(fy_mlist_g[[g]]$beta)[y_dummy_idx, , drop = FALSE]
        beta_yy <- beta_g[, y_dummy_idx, drop = FALSE]
        lambda_u <- lambda_u + lambda_g[, y_dummy_idx, drop = FALSE] %*%
          solve(diag(nrow(beta_yy)) - beta_yy,
                beta_g[, seq_len(nfac), drop = FALSE])
      }
      # the scale of the latent variables (ML scores do not need a positive
      # variance)
      var_eta <- unname(diag(vetax[[g]]))
      var_eta[!(var_eta > 0)] <- 1
      ov_idx <- ov_y[[g]]$ov_idx
      if (length(ov_idx) > 0L) {
        lambda_y <- unname(
          ov_y[[g]]$lambda[ov_idx, seq_len(nfac), drop = FALSE]
        )
        lambda_u[ov_idx, ] <- lambda_y
        offset[, ov_idx] <- mean_y[[g]][rep_idx, , drop = FALSE] -
          tcrossprod(unname(eetax[[g]][rep_idx, , drop = FALSE]), lambda_y)
      }
      var_type <- lav_predict_ov_type(lavdata, g = g)[seq_len(ncol(y_u))]
      ord_idx <- which(var_type == "ordered")
      bounds <- lav_predict_batch_bounds(
        y = y_u, ord_idx = ord_idx, th = th, th_idx = th_idx
      )
      list(
        y = y_u, offset = offset, lower = bounds$lower, upper = bounds$upper,
        mu = unname(eetax[[g]][rep_idx, , drop = FALSE]),
        lambda = lambda_u,
        lambda2 = lambda_u[, rep(seq_len(nfac), nfac), drop = FALSE] *
          lambda_u[, rep(seq_len(nfac), each = nfac), drop = FALSE],
        v_inv = if (ml) vague_prior[[g]] else unname(vetax_inv[[g]]),
        scale = sqrt(var_eta),
        theta_sd = unname(theta_sd),
        ord_idx = setdiff(ord_idx, comp_idx_g[[g]]),
        num_idx = setdiff(which(var_type == "numeric"), comp_idx_g[[g]]),
        na_idx = which(is.na(y_u)),
        blocks = theta_blocks_g[[g]], cache = new.env(parent = emptyenv()),
        observed = matrix(rowSums(!is.na(y_u)) > 0L),
        comp = comp_g[[g]], ord_idx_comp = intersect(ord_idx, comp_idx_g[[g]])
      )
    }
    # EAP for a single (representative) case, where the nodes depend on the
    # case: use the same code as for all cases at once. Returns NULL if the
    # result is not finite
    eap_batch_i <- function(i, mode, acov) {
      if (anyNA(lav_predict_batch_chol(matrix(acov, 1L), nfac))) {
        acov <- vetax[[g]]
      }
      post <- lav_predict_batch_eap(
        dat = lav_predict_batch_subset(eap_dat, match(i, rep_idx)),
        mode = matrix(mode, 1L), acov = matrix(acov, 1L), eap_args = eap_args
      )
      if (!all(is.finite(post$eta), is.finite(post$acov))) {
        return(NULL)
      }
      list(eta = post$eta[1L, ], acov = matrix(post$acov, nfac, nfac))
    }
    # Newton-Raphson for all unique cases at once
    batch_run <- function(dat, parts = NULL) {
      # ML: scores that are -Inf or +Inf (otherwise, the size of these scores
      # only depends on the vague prior; see f_eta_i() above)
      if (ml && ml_inf) {
        dat <- lav_predict_comp_extreme(dat)
      }
      if (is.null(parts)) {
        # "auto": only if the computations are expensive (EAP scores, or
        # simulated block probabilities)
        batch_mode <- lav_predict_parallel_mode(parallel, ncpus, nrow(dat$y))
        if (parallel == "auto" && !eap &&
              !any(vapply(dat$blocks, function(b) {
                length(b$o_idx) > 2L
              }, logical(1L)))) {
          batch_mode <- "no"
        }
        if (batch_mode == "snow" && is.null(cl)) {
          # also used for the remaining cases, and for the other groups
          cl <<- own_cl <<- lav_predict_make_cluster(ncpus)
        }
        nr <- lav_predict_batch_parallel(dat,
          run_mode = batch_mode, ncpus = ncpus, cl = cl,
          acov = se_flag, eap = eap, eap_args = eap_args
        )
      } else {
        nr <- lav_predict_batch_layer(dat, parts = parts, acov = se_flag)
      }
      if (ml && ml_inf) {
        nlv <- ncol(nr$eta)
        pos <- matrix(seq_len(nlv * nlv), nlv, nlv)
        special <- dat$infinite != 0 | dat$undetermined
        nr$no_curvature[rowSums(special) > 0] <- FALSE
        nr$eta[dat$undetermined] <- as.numeric(NA)
        inf_idx <- which(dat$infinite != 0)
        nr$eta[inf_idx] <- dat$infinite[inf_idx] * Inf
        if (se_flag) {
          for (j in seq_len(nlv)) {
            nr$acov[special[, j], c(pos[j, ], pos[, j])] <- as.numeric(NA)
          }
        }
      }
      nr
    }

    # newton: all unique cases at once. Cases without any observed data, and
    # cases where Newton-Raphson did not converge, are left to solve_i()
    todo_idx <- seq_along(rep_idx)
    batch_list <- vector("list", length(rep_idx))
    if (optim_method == "newton") {
      nr <- batch_run(batch_dat())
      ok <- which(nr$done)
      if (length(comp_g[[g]]) > 0L) {
        nbad <- sum(rowSums(!is.na(data_obs[[g]])) > 0L & !nr$done[
          match(case_key, case_key[rep_idx])
        ])
        if (nbad > 0L) {
          lav_msg_warn(gettextf(
            "the factor scores of %s case(s) could not be computed: no
            convergence.", nbad))
        }
        if (se_flag && any(nr$no_curvature)) {
          lav_msg_warn(gettextf(
            "no standard errors for %1$s case(s) (NA): the likelihood is not a
            smooth function at the score of a composite with one or two ordered
            indicators. Use %2$s for the posterior standard deviations.",
            sum(nr$no_curvature[match(case_key, case_key[rep_idx])]),
            "method = \"EAP\""))
        }
      } else {
        # do not hide that BFGS is used: it may stop at the starting values if
        # the response pattern is extremely improbable
        n_bfgs <- sum(!nr$done & rowSums(!is.na(
          data_obs[[g]][rep_idx, , drop = FALSE]
        )) > 0L)
        if (n_bfgs > 0L) {
          lav_msg_warn(gettextf(
            "%1$s did not find the factor scores of %2$s response pattern(s).
            These scores are computed with %3$s, and may be inaccurate.",
            "optim_method = \"newton\"", n_bfgs, "\"bfgs\""))
        }
      }
      if (length(ok) > 0L) {
        eta_ok <- nr$eta[ok, , drop = FALSE]
        acov_ok <- NULL
        if (se_flag) {
          acov_ok <- nr$acov[ok, , drop = FALSE]
        }
        if (length(lavmodel@ov.y.dummy.lv.idx[[g]]) > 0L) {
          eta_ok <- cbind(
            eta_ok, unname(data_obs[[g]][
              rep_idx[ok], lavmodel@ov.y.dummy.ov.idx[[g]], drop = FALSE
            ])
          )
        }
        batch_list[ok] <- lapply(seq_along(ok), function(u) {
          acov_u <- matrix(as.numeric(NA), nfac, nfac)
          if (se_flag) {
            acov_u <- matrix(acov_ok[u, ], nfac, nfac)
          }
          tmp_d <- diag(acov_u)
          tmp_d[tmp_d < 0] <- as.numeric(NA)
          if (length(comp_g[[g]]) > 0L) {
            tmp_d[tmp_d == 0] <- as.numeric(NA) # known, as for numeric data
          }
          list(eta = eta_ok[u, ], se = sqrt(tmp_d), acov = acov_u)
        })
        todo_idx <- todo_idx[-ok]
      }
    }

    # optimise once per unique case, serially or in parallel
    todo_rep <- rep_idx[todo_idx]
    if (eap && eap_args$adaptive && length(todo_rep) > 0L) {
      eap_dat <- batch_dat() # see eap_batch_i()
    }
    run_mode <- lav_predict_parallel_mode(parallel, ncpus, length(todo_rep))
    if (run_mode == "multicore") {
      res_list <- parallel::mclapply(todo_rep, solve_i,
        mc.cores = min(ncpus, length(todo_rep))
      )
    } else if (run_mode == "snow") {
      if (is.null(cl)) {
        cl0 <- lav_predict_make_cluster(min(ncpus, length(todo_rep)))
        on.exit(parallel::stopCluster(cl0), add = TRUE)
        res_list <- parallel::parLapply(cl0, todo_rep, solve_i)
      } else {
        res_list <- parallel::parLapply(cl, todo_rep, solve_i)
      }
    } else {
      res_list <- lapply(todo_rep, solve_i)
    }
    batch_list[todo_idx] <- res_list
    res_list <- batch_list

    # ML: the scores of the factors without any observed indicator (for this
    # case) only depend on the vague prior: use NA. For the higher-order
    # factors, use the collapsed measurement model
    if (ml && ml_inf) {
      res_list <- lav_predict_ml_empty(
        res_list = res_list, dat = batch_dat(), collapsed = collapsed[[g]],
        theta = mm_theta[[g]], veta = unname(vetax[[g]]),
        batch_run = batch_run
      )
    }
    for (u in seq_along(rep_idx)) {
      fs[[g]][rep_idx[u], ] <- res_list[[u]]$eta
    }

    # copy each representative's factor scores to all cases in its pattern
    fs[[g]] <- fs[[g]][case_map, , drop = FALSE]

    # transform? (correlation-preserving factor scores)
    #
    # for discrete data, the factor scores are a nonlinear function of the
    # response pattern, and no closed-form expression for their covariance
    # matrix exists (it depends on the distribution of the response
    # patterns); note that the continuous (linear) expressions based on
    # Lambda' Sigma.inv Lambda overstate the score covariance, because
    # discretization loses information. We therefore use the *empirical*
    # covariance matrix of the factor scores, plugged into the same
    # sandwich expressions as in the continuous case (Green for EBM,
    # Krijnen/McDonald for ML); both solve T S T' = V(ETA|x) exactly, so
    # the sample covariance matrix of the transformed scores matches the
    # model-implied V(ETA|x) exactly. The transformation is applied to the
    # deviations from the (per-case) latent means E(ETA|x_i), so that
    # under conditional.x the total (marginal) covariance of the
    # transformed scores matches the unconditional V(ETA). The dummy ov.y
    # columns (if any) are left untouched. Covariates that are dummy ov.y's
    # (their variance is part of the model syntax) are conditioned on too,
    # see lav_predict_eta_given_x().
    tmat_g <- NULL
    if (transform && ml && ml_inf) {
      # no information (except for the other factors) in any of the cases
      empty_idx <- which(colSums(mm_lambda[[g]] != 0)[seq_len(nfac)] == 0)
      tr <- lav_predict_ml_transform(
        eta = fs[[g]][, seq_len(nfac), drop = FALSE], mu = given_x$eeta[[g]],
        veta = unname(given_x$veta[[g]]), empty_idx = empty_idx,
        rep_idx = rep_idx,
        acov = if (se_flag) lapply(res_list, "[[", "acov")
      )
      if (is.null(tr)) {
        lav_msg_warn(gettext(
          "transform = TRUE: not enough complete factor scores to compute
          their empirical covariance matrix; returning the original
          (untransformed) factor scores."))
      } else {
        fs[[g]][, seq_len(nfac)] <- tr$eta
        if (se_flag) {
          for (u in seq_along(res_list)) {
            res_list[[u]]$acov <- tr$acov[[u]]
            res_list[[u]]$se <- sqrt(pmax(diag(tr$acov[[u]]), 0))
          }
        }
        lambda_mm_idx <- which(names(lavmodel@GLIST) == "lambda")
        empty_names <- union(
          empty_names, lavmodel@dimNames[[lambda_mm_idx[g]]][[2L]][empty_idx]
        )
      }
    } else if (transform && nfac > 0L) {
      reg_idx <- seq_len(nfac)
      eeta_g <- given_x$eeta[[g]]
      veta_g <- given_x$veta[[g]]
      dc <- fs[[g]][, reg_idx, drop = FALSE] - eeta_g
      # (infinite ML scores cannot be used here)
      ok_idx <- which(rowSums(!is.finite(dc)) == 0L)
      if (length(ok_idx) <= nfac) {
        lav_msg_warn(gettext(
          "transform = TRUE: not enough complete factor scores to compute
          their empirical covariance matrix; returning the original
          (untransformed) factor scores."))
      } else {
        fs_cov <- cov(dc[ok_idx, , drop = FALSE])
        if (ml) {
          # Bartlett/ML: Krijnen/McDonald determinacy form, with the
          # empirical inverse score covariance in the role of
          # Lambda' Sigma.inv Lambda
          tmat_g <- lav_predict_tmat_det_cov(fs_cov = fs_cov, veta = veta_g)
        } else {
          # EBM/regression: Green form, with the empirical score
          # covariance in the role of V(ETA) Lambda' Sigma.inv Lambda V(ETA)
          tmat_g <- lav_predict_tmat_green_cov(fs_cov = fs_cov, veta = veta_g)
        }
        fs_t <- dc %*% t(tmat_g) + eeta_g
        # infinite scores stay infinite; the transformed scores of the other
        # latent variables are not defined for these cases
        inf_idx <- which(rowSums(is.infinite(dc)) > 0L)
        if (length(inf_idx) > 0L) {
          tmp <- dc[inf_idx, , drop = FALSE]
          tmp[is.finite(tmp)] <- as.numeric(NA)
          fs_t[inf_idx, ] <- tmp
        }
        fs[[g]][, reg_idx] <- fs_t
      }
    }

    # expand the (per-pattern) standard errors / sampling covariances to all
    # cases. The se/acov refer to the nfac regular factors; they are placed in
    # the leading columns of an nfac2-wide structure (dummy ov.y columns left
    # as NA) so that the dummy-lv handling in lav_predict_internal() applies
    # identically to the scores and to their standard errors.
    #
    # transform: the transformed scores are T (eta_i - E(ETA|x_i)) +
    # E(ETA|x_i), a linear function of the untransformed scores, so their
    # (Laplace) sampling covariance is T acov T' (delta method)
    if (se_flag) {
      u_of_case <- match(case_key, case_key[rep_idx]) # case -> unique index
      if (!is.null(tmat_g)) {
        res_list <- lapply(res_list, function(r) {
          r$acov <- tmat_g %*% r$acov %*% t(tmat_g)
          tmp_d <- diag(r$acov)
          tmp_d[tmp_d < 0] <- as.numeric(NA)
          r$se <- sqrt(tmp_d)
          r
        })
      }
      se_rep <- do.call(rbind, lapply(res_list, "[[", "se")) # n_unique x nfac
      se_g <- matrix(as.numeric(NA), n, nfac2)
      se_g[, seq_len(nfac)] <- se_rep[u_of_case, , drop = FALSE]
      se_1[[g]] <- se_g
      if (acov_flag) {
        acov_rep <- lapply(res_list, "[[", "acov") # list: nfac x nfac
        acov_1[[g]] <- lapply(u_of_case, function(u) {
          m <- matrix(as.numeric(NA), nfac2, nfac2)
          m[seq_len(nfac), seq_len(nfac)] <- acov_rep[[u]]
          m
        })
      }
    }
  }

  if (ml && ml_inf && length(empty_names) > 0L) {
    lav_msg_warn(gettextf(
      "transform = TRUE: the variances of the factor scores of %s (no observed
      indicators) can not be restored: these factor scores are the
      model-implied conditional means given the (transformed) factor scores of
      the other factors, and have a smaller variance than the model-implied
      one.", lav_msg_view(empty_names, "none")))
  }

  if (se_flag) {
    attr(fs, "se") <- se_1
    if (acov_flag) {
      attr(fs, "acov") <- acov_1
    }
  }

  fs
}

# categorical data, transform = TRUE: the means (one row per case, 'eetax') and
# the covariance matrices ('vetax') of the latent variables given the
# covariates. If the variance or the mean of a covariate is part of the model
# syntax, it is a dummy ov.y (see lav_predict_exo_dummies()), and these moments
# are not conditional on this covariate. Returns the moments given all the
# exogenous covariates (but not if such a covariate has missing values)
lav_predict_eta_given_x <- function(lavmodel = NULL, lavdata = NULL,
                                    lavsamplestats = NULL, lavpta = NULL,
                                    data_obs = NULL, exo = NULL, eetax = NULL,
                                    vetax = NULL) {
  new <- lav_predict_exo_dummies(lavmodel = lavmodel, lavpta = lavpta)
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  eetax_all <- NULL
  for (g in seq_len(lavdata@ngroups)) {
    old_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[g]]
    keep <- !new@ov.x.dummy.lv.idx[[g]] %in% old_lv_idx
    x_lv_idx <- new@ov.x.dummy.lv.idx[[g]][keep]
    x <- data_obs[[g]][, new@ov.x.dummy.ov.idx[[g]][keep], drop = FALSE]
    complete <- colSums(is.na(x)) == 0
    x_lv_idx <- x_lv_idx[complete]
    x <- x[, complete, drop = FALSE]
    if (length(x_lv_idx) == 0L || ncol(vetax[[g]]) == 0L) next

    # the moments of the latent variables and these covariates
    mlist <- lavmodel@GLIST[mm_idx[[g]]]
    mlist$psi[old_lv_idx, ] <- 0
    mlist$psi[, old_lv_idx] <- 0
    veta <- lav_lisrel_vetax(mlist = mlist)
    if (is.null(eetax_all)) {
      eetax_all <- lav_model_eetax(
        lavmodel = lavmodel, lavsamplestats = lavsamplestats, exo = exo,
        nobs = lapply(data_obs, NROW), remove_dummy_lv = FALSE
      )
    }
    reg_idx <- seq_len(ncol(vetax[[g]]))
    cov_x <- veta[reg_idx, x_lv_idx, drop = FALSE]
    slopes <- cov_x %*%
      lav_predict_solve(veta[x_lv_idx, x_lv_idx, drop = FALSE])
    eetax[[g]] <- eetax[[g]] +
      (x - eetax_all[[g]][, x_lv_idx, drop = FALSE]) %*% t(slopes)
    vetax[[g]] <- vetax[[g]] - slopes %*% t(cov_x)
  }

  list(eeta = eetax, veta = vetax)
}

# categorical data, ML scores: the factors without any observed indicators
# - higher-order factors: the likelihood of the observed data given ALL the
#   latent variables does not depend on them. As for continuous data (see
#   lav_predict_collapse()), use the likelihood given the latent variables of
#   their layer only: the disturbances of the lower-order factors become part
#   of the residuals, and the indicators of the same lower-order factor have
#   correlated residuals
# - otherwise, or if all the indicators are missing for this case: NA
#
# 'dat' contains the unique cases, and 'res_list' their results (eta, se and
# acov); 'batch_run' computes the scores for (a changed version of) 'dat'.
# The covariances between the score of a higher-order factor and the scores of
# the factors in the other layers are not available (NA)
lav_predict_ml_empty <- function(res_list = NULL, dat = NULL,
                                 collapsed = NULL, theta = NULL, veta = NULL,
                                 batch_run = NULL) {
  nfac <- ncol(dat$lambda)
  observed <- !is.na(dat$y)
  comp_flag <- length(dat$comp) > 0L
  if (comp_flag) {
    dat <- lav_predict_comp_items(dat)
    theta <- dat$theta
  }
  lambda_star <- dat$lambda
  if (!is.null(collapsed)) {
    ib_inv <- collapsed$ib_inv[seq_len(nfac), seq_len(nfac), drop = FALSE]
    lambda_star <- dat$lambda %*% ib_inv
  }
  # by case: no observed indicators?
  empty <- observed %*% (dat$lambda != 0) == 0

  replace <- function(idx, u, eta, acov) {
    res <- res_list[[u]]
    res$eta[idx] <- eta
    res$acov[idx, ] <- as.numeric(NA)
    res$acov[, idx] <- as.numeric(NA)
    res$acov[idx, idx] <- acov
    tmp_d <- diag(res$acov)[idx]
    tmp_d[tmp_d < 0] <- as.numeric(NA)
    res$se[idx] <- sqrt(tmp_d)
    res
  }

  for (fx in collapsed$fixes) {
    cols <- fx$cols
    tcols <- fx$tcols[fx$tcols <= nfac] # not the dummies
    from_layer <- ib_inv[, tcols, drop = FALSE]
    # the residuals of the latent variables, given this layer
    a <- diag(nfac)
    a[, tcols] <- a[, tcols] - from_layer
    a <- dat$lambda %*% a
    extra <- unname(a %*% veta %*% t(a))
    # (no rounding errors)
    sd1 <- sqrt(diag(theta) + diag(extra))
    extra[abs(extra) < 1e-12 * tcrossprod(sd1)] <- 0

    dat1 <- dat
    dat1$lambda <- lambda_star[, tcols, drop = FALSE]
    dat1$lambda[abs(dat1$lambda) < 1e-12 * max(abs(dat1$lambda))] <- 0
    d <- length(tcols)
    dat1$lambda2 <- dat1$lambda[, rep(seq_len(d), d), drop = FALSE] *
      dat1$lambda[, rep(seq_len(d), each = d), drop = FALSE]
    dat1$mu <- dat$mu[, tcols, drop = FALSE]
    dat1$offset <- dat$offset +
      tcrossprod(dat$mu - tcrossprod(dat1$mu, from_layer), dat$lambda)
    dat1$v_inv <- lav_predict_vague_prior(veta[tcols, tcols, drop = FALSE])
    dat1$scale <- dat$scale[tcols]
    dat1$theta_sd <- sd1
    dat1$blocks <- NULL
    if (comp_flag) {
      # the residual covariance matrix of the indicators of a composite is only
      # singular given the composite itself: use blocks, without integration
      type <- rep("numeric", nrow(extra))
      type[dat$ord_idx] <- "ordered"
      dat1$blocks <- lav_predict_theta_blocks(
        theta = theta + extra, var_type = type
      )
      dat1$cache <- new.env(parent = emptyenv())
      nr <- batch_run(dat1)
    } else {
      nr <- batch_run(dat1, parts = lav_predict_layer_parts(
        extra = extra, theta_sd = dat$theta_sd, blocks = dat$blocks
      ))
    }
    nr$eta[!nr$done, ] <- as.numeric(NA)

    pos <- match(cols, tcols)
    empty[, cols] <- observed %*% (dat1$lambda[, pos, drop = FALSE] != 0) == 0
    for (u in seq_along(res_list)) {
      acov <- matrix(as.numeric(NA), d, d)
      if (!is.null(nr$acov) && nr$done[u]) {
        acov <- matrix(nr$acov[u, ], d, d)
      }
      res_list[[u]] <- replace(
        cols, u, nr$eta[u, pos], acov[pos, pos, drop = FALSE]
      )
    }
  }

  for (u in which(rowSums(empty) > 0L)) {
    res_list[[u]] <- replace(which(empty[u, ]), u, as.numeric(NA),
                             as.numeric(NA))
  }

  res_list
}

# the independent parts for lav_predict_batch_layer(): two items belong to the
# same part if they are connected by the residuals of the lower-order factors
# ('extra': their contribution to the covariance matrix of the items), or by a
# residual covariance ('blocks')
lav_predict_layer_parts <- function(extra = NULL, theta_sd = NULL,
                                    blocks = NULL) {
  nvar <- nrow(extra)
  adj <- extra != 0
  for (block in blocks) {
    adj[block$idx, block$idx] <- TRUE
  }
  diag(adj) <- TRUE
  # connected components
  comp <- seq_len(nvar)
  repeat {
    new <- vapply(seq_len(nvar), function(i) min(comp[adj[i, ]]), integer(1L))
    if (all(new == comp)) break
    comp <- new
  }
  # the items without such residuals do not need integration: a single part
  # (an item with a residual, but not connected to other items, does)
  comp[comp %in% setdiff(comp, comp[diag(extra) > 0])] <- 0L
  lapply(unname(split(seq_len(nvar), comp)), function(items) {
    eig <- eigen(extra[items, items, drop = FALSE], symmetric = TRUE)
    keep <- which(eig$values > 1e-10 * max(eig$values, 0))
    list(
      items = items, theta_sd = theta_sd[items],
      loadings = eig$vectors[, keep, drop = FALSE] *
        rep(sqrt(eig$values[keep]), each = length(items)),
      blocks = Filter(function(x) all(x$idx %in% items), blocks)
    )
  })
}

# categorical data, transform = TRUE, ML scores: as for the EBM scores (based on
# the empirical covariance matrix of the scores, see lav_predict_eta_ebm_ml()),
# but some scores may be infinite or missing:
# - if some of the scores of a case are missing, only the other scores are
#   transformed (using their part of the covariance matrices)
# - infinite scores stay infinite; the transformed scores of the other latent
#   variables are not defined for these cases
# - 'empty_idx': the factors without observed indicators. Their scores are
#   (almost) a function of the scores of the other factors, and are replaced
#   by the model-implied conditional means given the transformed scores
#
# 'acov' is a list with the sampling covariance matrices for the cases in
# 'rep_idx'. Returns NULL if there are not enough complete scores
lav_predict_ml_transform <- function(eta = NULL, mu = NULL, veta = NULL,
                                     empty_idx = integer(0L),
                                     rep_idx = NULL, acov = NULL) {
  nfac <- ncol(eta)
  obs_idx <- setdiff(seq_len(nfac), empty_idx)
  dc <- unname(eta - mu)
  ok_idx <- which(rowSums(!is.finite(dc[, obs_idx, drop = FALSE])) == 0L)
  if (length(obs_idx) == 0L || length(ok_idx) <= length(obs_idx)) {
    return(NULL)
  }
  fs_cov <- matrix(as.numeric(NA), nfac, nfac)
  fs_cov[obs_idx, obs_idx] <- cov(dc[ok_idx, obs_idx, drop = FALSE])

  out <- matrix(as.numeric(NA), nrow(dc), nfac)
  available <- !is.na(dc)
  available[, empty_idx] <- FALSE
  id <- lav_predict_row_id(available + 0)
  for (rows in split(seq_len(nrow(dc)), match(id, unique(id)))) {
    sub <- which(available[rows[1L], ])
    if (length(sub) == 0L) next
    veta_sub <- veta[sub, sub, drop = FALSE]
    tmat <- lav_predict_tmat_det_cov(
      fs_cov = fs_cov[sub, sub, drop = FALSE], veta = veta_sub
    )
    out[rows, sub] <- dc[rows, sub, drop = FALSE] %*% t(tmat)
    reg <- veta[empty_idx, sub, drop = FALSE] %*% lav_predict_solve(veta_sub)
    out[rows, empty_idx] <- out[rows, sub, drop = FALSE] %*% t(reg)
    if (!is.null(acov)) {
      for (u in which(rep_idx %in% rows)) {
        acov_sub <- tmat %*% acov[[u]][sub, sub, drop = FALSE] %*% t(tmat)
        tmp <- matrix(as.numeric(NA), nfac, nfac)
        tmp[sub, sub] <- acov_sub
        tmp[empty_idx, sub] <- reg %*% acov_sub
        tmp[sub, empty_idx] <- t(tmp[empty_idx, sub])
        # (including the variance of these factors, given the others)
        tmp[empty_idx, empty_idx] <- reg %*% acov_sub %*% t(reg) +
          veta[empty_idx, empty_idx] - reg %*% veta[sub, empty_idx]
        acov[[u]] <- tmp
      }
    }
  }
  out <- out + mu
  inf_idx <- which(rowSums(is.infinite(dc)) > 0L)
  if (length(inf_idx) > 0L) {
    tmp <- dc[inf_idx, , drop = FALSE]
    tmp[is.finite(tmp)] <- as.numeric(NA)
    tmp[, empty_idx] <- as.numeric(NA)
    out[inf_idx, ] <- tmp
    if (!is.null(acov)) {
      acov[rep_idx %in% inf_idx] <- list(matrix(as.numeric(NA), nfac, nfac))
    }
  }

  list(eta = out, acov = acov)
}

# predicted value for response y*_i, conditional on the predicted latent
# variable scores
# `measurement part':
#     y*_i = nu + lambda eta_i + K x_i + epsilon_i
#
#    where eta_i = latent variable value for i (either given or from predict)
#
# Two types: 1) nrow(eta) = nrow(X) (factor scores)
#            2) nrow(eta) = 1L (given values)
#
# in both cases, we return [nobs x nvar] matrix per group
#
# (level: two-level models only)
lav_predict_yhat <- function(lavobject = NULL, # for convience
                             # sub objects
                             lavmodel = NULL, lavdata = NULL,
                             lavsamplestats = NULL,
                             lavimplied = NULL, lavpta = NULL,
                             # new data
                             data_obs = NULL, exo = NULL,
                             # eta values
                             eta = NULL,
                             # options
                             method = "EBM",
                             duplicate = FALSE,
                             optim_method = "newton",
                             fsm = FALSE, level = 1L,
                             resid_flag = FALSE,
                             local_independence = FALSE,
                             delta = TRUE) {
  # full object?
  if (inherits(lavobject, "lavaan")) {
    tmp <- lav_predict_2l_uncond(
      lavmodel = lav_model_delta_absorb(lavobject@Model),
      lavdata = lavobject@Data, lavimplied = lavobject@implied,
      lavpta = lavobject@pta
    )
    lavmodel <- tmp$lavmodel
    lavdata <- tmp$lavdata
    lavsamplestats <- lavobject@SampleStats
    lavimplied <- tmp$lavimplied
    lavpta <- lavobject@pta
  } else {
    stopifnot(
      !is.null(lavmodel), !is.null(lavdata),
      !is.null(lavsamplestats), !is.null(lavimplied)
    )
  }

  # new data?
  if (is.null(data_obs)) {
    data_obs <- lavdata@X
  }
  if (is.null(exo)) {
    exo <- lavdata@eXo
  }

  # two-level models (no user-specified values for eta)
  if (lavdata@nlevels > 1L) {
    return(lav_predict_yhat_2l(
      lavmodel = lavmodel, lavdata = lavdata,
      lavsamplestats = lavsamplestats, lavimplied = lavimplied,
      lavpta = lavpta, data_obs = data_obs, exo = exo, method = method,
      level = level, resid_flag = resid_flag
    ))
  }

  # do we get values for eta? If not, use `predict' to get plausible values
  if (is.null(eta)) {
    eta <- lav_predict_eta(
      lavobject = NULL, lavmodel = lavmodel,
      lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied,
      data_obs = data_obs, exo = exo, method = method,
      optim_method = optim_method, fsm = fsm,
      local_independence = local_independence,
      # ordered data, ML: some scores are infinite or NA, as for type = "lv".
      # (Without 'lavpta', the scores of higher-order factors are NA; they do
      # not have observed indicators)
      ml_inf = TRUE
    )
    fsm_1 <- attr(eta, "fsm")
  } else {
    # user-specified values: a matrix or a vector is converted to a list
    # (one matrix per group); lav_predict_internal() has already done this
    # (using the case indices of newdata, if needed)
    eta <- lav_predict_eta_user(eta = eta, case_idx = lavdata@case.idx)
  }

  # exogenous dummies: use their observed values (also if the values of eta are
  # specified by the user)
  y_lv_idx <- lavmodel@ov.y.dummy.lv.idx
  lavmodel <- lav_predict_exo_dummies(lavmodel = lavmodel, lavpta = lavpta)
  for (g in seq_len(lavdata@ngroups)) {
    idx <- which(lavmodel@ov.x.dummy.lv.idx[[g]] %in% y_lv_idx[[g]])
    if (length(idx) == 0L || !is.matrix(eta[[g]])) next
    if (nrow(eta[[g]]) == 1L) {
      eta[[g]] <- eta[[g]][rep(1L, nrow(data_obs[[g]])), , drop = FALSE]
    }
    eta[[g]][, lavmodel@ov.x.dummy.lv.idx[[g]][idx]] <-
      data_obs[[g]][, lavmodel@ov.x.dummy.ov.idx[[g]][idx], drop = FALSE]
  }

  # ov.x dummies (conditional.x = FALSE): the factor scores do not contain
  # the dummy lv's of the exogenous covariates; add the observed values
  for (g in seq_len(lavdata@ngroups)) {
    x_lv_idx <- lavmodel@ov.x.dummy.lv.idx[[g]]
    if (length(x_lv_idx) == 0L || !is.matrix(eta[[g]])) next
    mm_idx_g <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    nlv <- ncol(lavmodel@GLIST[mm_idx_g]$lambda)
    if (ncol(eta[[g]]) < nlv) {
      eta_full <- matrix(0, nrow(eta[[g]]), nlv)
      eta_full[, seq_len(ncol(eta[[g]]))] <- eta[[g]]
      eta_full[, x_lv_idx] <-
        data_obs[[g]][, lavmodel@ov.x.dummy.ov.idx[[g]], drop = FALSE]
      eta[[g]] <- eta_full
    }
  }

  yhat <- lav_model_yhat(
    lavmodel = lavmodel, glist = NULL,
    lavsamplestats = lavsamplestats, exo = exo,
    nobs = lapply(data_obs, NROW),
    eta = eta, duplicate = duplicate, delta = delta
  )
  # the contributions of infinite scores may not have the same sign: Inf - Inf
  yhat <- lapply(yhat, function(x) {
    x[is.nan(x)] <- as.numeric(NA)
    x
  })

  # if conditional.x, paste exo
  if (lavmodel@categorical && lavmodel@conditional.x && !is.null(exo)) {
    yhat <- lapply(seq_len(lavdata@ngroups), function(g) {
      ret <- cbind(yhat[[g]], exo[[g]])
      ret
    })
  }

  # residuals? compute y - yhat
  if (resid_flag) {
    res <- lapply(seq_len(lavdata@ngroups), function(g) {
      ret <- data_obs[[g]] - yhat[[g]]
      ret
    })
  } else {
    res <- yhat
  }

  # fsm?
  if (fsm) {
    attr(res, "fsm") <- fsm_1
  }

  res
}

# the predicted values of the observed variables (and the residuals) are their
# expected values, given the latent variables and the exogenous covariates. But
# an exogenous covariate is an ordinary variable (a dummy ov.y) if its variance
# or its mean is part of the model syntax. This function changes the model: all
# the (numeric) exogenous variables in the regressions are covariates (dummy
# ov.x's). 'Exogenous' is defined by the model syntax: a variable with a
# regression coefficient that is fixed to zero is a dependent variable
lav_predict_exo_dummies <- function(lavmodel = NULL, lavpta = NULL) {
  if (is.null(lavpta)) {
    return(lavmodel)
  }
  lambda_idx <- which(names(lavmodel@GLIST) == "lambda")
  for (b in seq_len(lavmodel@nblocks)) {
    y_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[b]]
    y_ov_idx <- lavmodel@ov.y.dummy.ov.idx[[b]]
    if (length(y_lv_idx) == 0L) next
    y_names <- lavmodel@dimNames[[lambda_idx[b]]][[2L]][y_lv_idx]
    vnames <- lapply(lavpta$vnames[c("eqs.y", "eqs.x", "ov.ind", "ov.cind")],
                     "[[", b)
    exo <- y_names %in% vnames$eqs.x &
      !y_names %in% c(vnames$eqs.y, vnames$ov.ind, vnames$ov.cind)
    if (lavmodel@categorical) {
      exo <- exo & y_ov_idx %in% lavmodel@num.idx[[b]]
    }
    if (!any(exo)) next
    lavmodel@ov.x.dummy.lv.idx[[b]] <- c(y_lv_idx[exo],
                                         lavmodel@ov.x.dummy.lv.idx[[b]])
    lavmodel@ov.x.dummy.ov.idx[[b]] <- c(y_ov_idx[exo],
                                         lavmodel@ov.x.dummy.ov.idx[[b]])
    lavmodel@ov.y.dummy.lv.idx[[b]] <- y_lv_idx[!exo]
    lavmodel@ov.y.dummy.ov.idx[[b]] <- y_ov_idx[!exo]
  }

  lavmodel
}

# two-level models: the predicted values (or the residuals) of the observed
# variables, on the scale of the data. A block (a level of a group) only
# contains the variables of that level:
# - level = 1: a row per case. The sum of the predicted values of both levels
#   (the between part: given the level-2 scores of the cluster of the case)
# - level = 2: a row per cluster, for the variables of the between level. The
#   model-implied means of the within part are added: they are not zero if there
#   are within covariates with a non-zero mean. The residuals are the (observed)
#   cluster means minus these values
# returns a list with a matrix per group; the columns are in the order of the
# columns of the data
lav_predict_yhat_2l <- function(lavmodel = NULL, lavdata = NULL,
                                lavsamplestats = NULL, lavimplied = NULL,
                                lavpta = NULL, data_obs = NULL, exo = NULL,
                                method = "EBM", level = 1L,
                                resid_flag = FALSE) {
  if (!level %in% 1:2) {
    lav_msg_stop(gettext("only 2 levels are supported"))
  }
  if (lav_model_rs_flag(lavmodel)) {
    lav_msg_stop(gettext(
      "the predicted values of the observed variables are not available (yet)
      for models with random slopes."))
  }

  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  ey <- lav_model_ey(lavmodel = lavmodel, lavsamplestats = lavsamplestats)
  # (the scores contain the values of the dummies)
  lavmodel <- lav_predict_exo_dummies(lavmodel = lavmodel, lavpta = lavpta)
  eta <- vector("list", length = 2L)
  for (l in level:2) {
    eta[[l]] <- lav_predict_eta(
      lavmodel = lavmodel, lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied,
      data_obs = data_obs, exo = exo, method = method, level = l
    )
  }

  lapply(seq_len(lavdata@ngroups), function(g) {
    lp <- lavdata@Lp[[g]]
    cluster_idx <- lp$cluster.idx[[2]]
    y <- data_obs[[g]]
    if (level == 1L) {
      rows <- cluster_idx
    } else {
      rows <- seq_along(lp$cluster.size[[2]])
    }

    yhat <- matrix(0, length(rows), ncol(y))
    for (l in 1:2) {
      b <- lav_predict_block_idx(lavdata, g, l)
      if (l < level) {
        yhat_l <- matrix(ey[[b]], length(rows), length(ey[[b]]), byrow = TRUE)
      } else {
        yhat_l <- lav_lisrel_eyetax3(
          mlist = lavmodel@GLIST[mm_idx[[b]]], eta = eta[[l]][[g]],
          ov_y_dummy_ov_idx = lavmodel@ov.y.dummy.ov.idx[[b]],
          ov_x_dummy_ov_idx = lavmodel@ov.x.dummy.ov.idx[[b]],
          ov_y_dummy_lv_idx = lavmodel@ov.y.dummy.lv.idx[[b]],
          ov_x_dummy_lv_idx = lavmodel@ov.x.dummy.lv.idx[[b]],
          direct_x = TRUE, use_wmat = TRUE
        )
        if (l == 2L) {
          yhat_l <- yhat_l[rows, , drop = FALSE]
        }
      }
      ov_idx <- lp$ov.idx[[l]]
      yhat[, ov_idx] <- yhat[, ov_idx, drop = FALSE] + yhat_l
    }

    if (level == 2L) {
      if (resid_flag) {
        # the means of the available values, see also lav_predict_eta_normal()
        wt <- lp$unit_weights
        if (is.null(wt) || length(wt) != nrow(y)) {
          wt <- rep(1, nrow(y))
        }
        sum_wt <- rowsum.default(wt * !is.na(y), group = cluster_idx,
                                 reorder = FALSE)
        y <- rowsum.default(wt * y, group = cluster_idx, reorder = FALSE,
                            na.rm = TRUE) / sum_wt
        y[sum_wt == 0] <- as.numeric(NA)
      }
      ov_idx <- sort(lp$ov.idx[[2]])
      y <- y[, ov_idx, drop = FALSE]
      yhat <- yhat[, ov_idx, drop = FALSE]
    }

    if (resid_flag) unname(y - yhat) else yhat
  })
}

# label the columns of the predicted values (or residuals, or densities) of the
# observed variables
lav_predict_yhat_label <- function(out = NULL, lavdata = NULL, lavpta = NULL,
                                   level = 1L) {
  for (g in seq_len(lavdata@ngroups)) {
    if (lavdata@nlevels > 1L) {
      ov_idx <- seq_along(lavdata@ov.names[[g]])
      if (level == 2L) {
        ov_idx <- sort(lavdata@Lp[[g]]$ov.idx[[2]])
      }
      colnames(out[[g]]) <- lavdata@ov.names[[g]][ov_idx]
    } else if (ncol(out[[g]]) == length(lavpta$vnames$ov[[g]])) {
      colnames(out[[g]]) <- lavpta$vnames$ov[[g]]
    } else {
      # conditional.x: the columns only cover the non-exogenous ov's
      colnames(out[[g]]) <- lavpta$vnames$ov.nox[[g]]
    }
  }
  # (as for type = "lv")
  if (lavdata@nlevels > 1L && lavdata@ngroups > 1L) {
    names(out) <- lavdata@group.label
  }

  out
}

# user-specified values for the latent variables (the eta= argument):
# return a list with a matrix per group
#
# - a list is returned as is (one element per group)
# - a vector is a single row: the same values are used for all the cases
# - a matrix has either a single row, or a row for every case that is used
#   in the analysis (so after listwise deletion), in the order of the rows
#   of the data; case_idx contains (per group) the row numbers of these
#   cases in the (original) data; they are converted to positions among the
#   used cases, as rows may have been removed (issue #667)
lav_predict_eta_user <- function(eta = NULL, case_idx = NULL) {
  ngroups <- length(case_idx)
  if (is.list(eta) && !is.data.frame(eta)) {
    if (length(eta) != ngroups) {
      lav_msg_stop(gettextf(
        "eta is a list with %1$s elements, but the number of groups is %2$s.",
        length(eta), ngroups))
    }
    return(eta)
  }
  if (is.data.frame(eta)) {
    eta <- as.matrix(eta)
  }
  if (!is.numeric(eta)) {
    lav_msg_stop(gettext(
      "eta must be a numeric matrix, a numeric vector, or a list with a
      matrix per group."))
  }
  if (!is.matrix(eta)) {
    eta <- matrix(eta, nrow = 1L)
  }

  all_idx <- sort(unlist(case_idx))
  ntotal <- length(all_idx)
  if (nrow(eta) == 1L) {
    eta <- eta[rep(1L, ntotal), , drop = FALSE]
  } else if (nrow(eta) != ntotal) {
    lav_msg_stop(gettextf(
      "eta has %1$s rows, but the number of rows must be 1, or the number
      of cases that are used in the analysis (%2$s).", nrow(eta), ntotal))
  }

  lapply(case_idx, function(idx) eta[match(idx, all_idx), , drop = FALSE])
}

# check the number of columns of the user-specified values for the latent
# variables (a list with one matrix per group): one column for every (regular)
# latent variable, as in the output of lavPredict(); the columns for the
# observed variables that are treated as latent variables (dummy lv's) are
# optional. The values of the ov.y dummies are never used, but if they are the
# only dummies, lav_model_yhat() needs their columns
lav_predict_eta_check <- function(eta = NULL, lavmodel = NULL,
                                  lv_names = NULL) {
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  for (g in seq_along(eta)) {
    x <- eta[[g]]
    if (is.data.frame(x)) {
      x <- as.matrix(x)
    }
    if (!is.matrix(x)) {
      lav_msg_stop(gettext(
        "if eta is a list, it must contain a matrix for every group."))
    }
    nall <- ncol(lavmodel@GLIST[mm_idx[[g]]]$lambda)
    ny <- length(lavmodel@ov.y.dummy.lv.idx[[g]])
    nx <- length(lavmodel@ov.x.dummy.lv.idx[[g]])
    nreg <- nall - ny - nx
    if (!ncol(x) %in% c(nreg, nreg + ny, nall)) {
      lav_msg_stop(gettextf(
        "eta has %1$s column(s), but the number of latent variables is
        %2$s (%3$s).", ncol(x), nreg,
        lav_msg_view(lv_names[[g]], "none")))
    }
    if (ny > 0L && nx == 0L && ncol(x) == nreg) {
      x <- cbind(unname(x), matrix(0, nrow(x), ny))
    }
    eta[[g]] <- x
  }
  eta
}

# conditional density y -- assuming independence!!
# f(y_i | eta_i, x_i) for EACH item
#
# (two-level models: level = 1 only)
lav_predict_fy <- function(lavobject = NULL, # for convience
                           # sub objects
                           lavmodel = NULL, lavdata = NULL,
                           lavsamplestats = NULL,
                           lavimplied = NULL, lavpta = NULL,
                           # new data
                           data_obs = NULL, exo = NULL,
                           # eta values
                           eta = NULL,
                           # options
                           method = "EBM",
                           log_1 = FALSE,
                           optim_method = "newton",
                           local_independence = FALSE) {
  # full object?
  if (inherits(lavobject, "lavaan")) {
    lavmodel <- lav_model_delta_absorb(lavobject@Model)
    lavdata <- lavobject@Data
    lavsamplestats <- lavobject@SampleStats
    lavimplied <- lavobject@implied
    lavpta <- lavobject@pta
  } else {
    stopifnot(
      !is.null(lavmodel), !is.null(lavdata),
      !is.null(lavsamplestats), !is.null(lavimplied)
    )
  }

  # new data?
  if (is.null(data_obs)) {
    data_obs <- lavdata@X
  }
  if (is.null(exo)) {
    exo <- lavdata@eXo
  }

  # we need the YHATs (per group)
  yhat <- lav_predict_yhat(
    lavobject = NULL, lavmodel = lavmodel,
    lavdata = lavdata, lavsamplestats = lavsamplestats,
    lavimplied = lavimplied, lavpta = lavpta,
    data_obs = data_obs, exo = exo, eta = eta, method = method,
    duplicate = FALSE, optim_method = optim_method,
    local_independence = local_independence,
    delta = FALSE # raw scale, matching the raw thresholds and THETA
  )

  # (the covariates are not dependent variables)
  lavmodel <- lav_predict_exo_dummies(lavmodel = lavmodel, lavpta = lavpta)

  # (the indicators of a composite: their variances given the composite)
  mm_theta <- lav_model_theta(lavmodel = lavmodel, use_wmat = TRUE)

  # observed dependent variables that depend on each other (y1 ~ f; y2 ~ y1):
  # yhat contains their expected values given the latent variables and the
  # covariates only, so the variances must include the residuals of the other
  # observed dependent variables
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  zero_idx <- vector("list", length(mm_theta))
  for (b in seq_along(mm_theta)) {
    mlist <- lavmodel@GLIST[mm_idx[[b]]]
    if (!is.null(mlist$wmat)) {
      # a composite with a single indicator (no rounding errors)
      zero_idx[[b]] <- which(rowSums(mlist$wmat != 0) > 0 &
        diag(mm_theta[[b]]) < 1e-10 * diag(mlist$theta))
      diag(mm_theta[[b]])[zero_idx[[b]]] <- 0
    }
    y_lv_idx <- lavmodel@ov.y.dummy.lv.idx[[b]]
    y_ov_idx <- lavmodel@ov.y.dummy.ov.idx[[b]]
    if (is.null(mlist$beta) || all(mlist$beta[y_lv_idx, y_lv_idx] == 0)) next
    ib_inv <- solve(
      diag(length(y_lv_idx)) - mlist$beta[y_lv_idx, y_lv_idx, drop = FALSE]
    )
    psi_y <- mlist$psi[y_lv_idx, y_lv_idx, drop = FALSE]
    diag(mm_theta[[b]])[y_ov_idx] <- diag(ib_inv %*% psi_y %*% t(ib_inv))
  }

  # two-level models: the residuals of both levels are not conditioned on
  if (lavdata@nlevels > 1L) {
    return(lapply(seq_len(lavdata@ngroups), function(g) {
      theta_var <- numeric(ncol(data_obs[[g]]))
      comp_idx <- integer(0L)
      for (l in 1:2) {
        b <- lav_predict_block_idx(lavdata, g, l)
        ov_idx <- lavdata@Lp[[g]]$ov.idx[[l]]
        theta_var[ov_idx] <- theta_var[ov_idx] + diag(mm_theta[[b]])
        comp_idx <- c(comp_idx, ov_idx[zero_idx[[b]]])
      }
      theta_var[comp_idx[theta_var[comp_idx] == 0]] <- as.numeric(NA)
      lav_predict_fy_internal(
        x = data_obs[[g]], yhat = yhat[[g]],
        mm_theta = diag(theta_var, nrow = length(theta_var)),
        num_idx = seq_along(theta_var), log_1 = log_1
      )
    }))
  }

  # RAW thresholds per group (interleaved with zeros for the numeric
  # variables): yhat is the full linear predictor NU + LAMBDA eta_i, so the
  # model-implied thresholds of lav_model_th() (which already absorb
  # NU + LAMBDA (I-B)^-1 ALPHA) would remove the mean structure twice (see
  # also lav_predict_eta_ebm_ml())
  th <- lapply(seq_len(lavdata@ngroups), function(g) {
    mm_idx <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    tau_g <- lavmodel@GLIST[mm_idx]$tau
    th_idx_g <- lavmodel@th.idx[[g]]
    th_g <- numeric(length(th_idx_g))
    if (!is.null(tau_g)) {
      th_g[th_idx_g > 0L] <- tau_g[, 1L]
    }
    th_g
  })

  # link: the 'link' option is only resolved for estimator = "MML"; for all
  # other estimators, the model for the ordered variables is a probit model
  # (the option value may still be "default", or "logit" after a warning)
  link <- "probit"
  if (lavmodel@link == "logit" && lavmodel@estimator == "MML") {
    link <- "logit"
  }

  fy <- vector("list", length = lavdata@ngroups)
  for (g in seq_len(lavdata@ngroups)) {
    # numeric variables without residual variance do not have a density
    comp_idx <- intersect(zero_idx[[g]], lavmodel@num.idx[[g]])
    diag(mm_theta[[g]])[comp_idx] <- as.numeric(NA)
    fy[[g]] <- lav_predict_fy_internal(
      x = data_obs[[g]], yhat = yhat[[g]],
      th = th[[g]], mm_theta = mm_theta[[g]],
      num_idx = lavmodel@num.idx[[g]],
      th_idx = lavmodel@th.idx[[g]],
      link = link, log_1 = log_1
    )
    # an ordered variable without residual variance (a composite with a single
    # indicator): zero or one. The score can be equal to a threshold
    for (v in setdiff(zero_idx[[g]], comp_idx)) {
      bounds <- lav_predict_batch_bounds(
        y = data_obs[[g]], ord_idx = v, th = th[[g]],
        th_idx = lavmodel@th.idx[[g]]
      )
      inside <- yhat[[g]][, v] >= bounds$lower[, v] - 1e-08 &
        yhat[[g]][, v] <= bounds$upper[, v] + 1e-08
      fy[[g]][, v] <- if (log_1) log(inside) else as.numeric(inside)
    }
  }

  fy
}


# single group, internal function
lav_predict_fy_internal <- function(x = NULL, yhat = NULL,
                                    th = NULL, mm_theta = NULL,
                                    num_idx = NULL, th_idx = NULL,
                                    link = NULL, log_1 = FALSE) {
  # shortcuts
  theta_var <- diag(mm_theta)

  # check size yhat (either 1L or Nobs rows)
  if (!(nrow(yhat) == 1L || nrow(yhat) == nrow(x))) {
    lav_msg_stop(gettext("nrow(yhat[[g]]) not 1L and not nrow(X))"))
  }

  fy_group <- matrix(0, nrow(x), ncol(x))
  # if(NORMAL) {
  #    if(nrow(yhat) == nrow(X)) {
  #        tmp <- (X - yhat)^2
  #    } else {
  #        tmp <- sweep(X, MARGIN=2, STATS=yhat, FUN="-")^2
  #    }
  #    tmp1 <- sweep(tmp, MARGIN=2, theta.var, "/")
  #    tmp2 <- exp( -0.5 * tmp1 )
  #    tmp3 <- sweep(tmp2, MARGIN=2, sqrt(2*pi*theta.var), "/")
  #    if(log.) {
  #        FY.group <- log(tmp3)
  #    } else {
  #        FY.group <- tmp3
  #    }
  # } else {
  # mixed items

  ord_idx <- unique(th_idx[th_idx > 0L])

  # first, NUMERIC variables
  if (length(num_idx) > 0L) {
    for (v in num_idx) {
      fy_group[, v] <- dnorm(x[, v],
        # yhat may change or not per case
        mean = yhat[, v],
        sd   = sqrt(theta_var[v]),
        log  = log_1
      )
    }
  }

  # second, ORDERED variables
  for (v in ord_idx) {
    th_y <- th[th_idx == v]
    th_y_1 <- c(-Inf, th_y, Inf)
    ncat <- length(th_y) + 1L
    fy <- numeric(ncat)
    theta_v <- sqrt(theta_var[v])
    yhat_v <- yhat[, v]

    # two cases: yhat.v is a scalar, or has length = nobs
    fy <- matrix(0, nrow = length(yhat_v), ncol = ncat)

    # (the first and the last threshold are infinite, also if yhat is infinite)
    z_value <- function(tau, yhat) {
      if (is.infinite(tau)) tau else (tau - yhat) / theta_v
    }

    # for each category
    for (k in seq_len(ncat)) {
      if (link == "probit") {
        fy[, k] <- pnorm(z_value(th_y_1[k + 1], yhat_v)) -
          pnorm(z_value(th_y_1[k], yhat_v))
      } else if (link == "logit") {
        fy[, k] <- plogis(z_value(th_y_1[k + 1], yhat_v)) -
          plogis(z_value(th_y_1[k], yhat_v))
      } else {
        lav_msg_stop(gettext("link must be probit or logit"))
      }
    }

    if (log_1) {
      # underflow (used by estimator MML)
      idx <- which(fy < .Machine$double.eps)
      if (length(idx) > 0L) {
        fy[idx] <- .Machine$double.eps
      }
      fy <- log(fy)
    } else {
      # small probabilities: if the interval is in the upper tail, the
      # difference has lost its accuracy; use the upper tail probabilities
      cdf <- if (link == "probit") pnorm else plogis
      idx <- which(fy < sqrt(.Machine$double.eps), arr.ind = TRUE)
      zl <- (th_y_1[idx[, 2L]] - yhat_v[idx[, 1L]]) / theta_v
      zu <- (th_y_1[idx[, 2L] + 1L] - yhat_v[idx[, 1L]]) / theta_v
      up <- which(zl > 0)
      fy[idx[up, , drop = FALSE]] <- cdf(zl[up], lower.tail = FALSE) -
        cdf(zu[up], lower.tail = FALSE)
    }

    # case-wise expansion/selection
    if (length(yhat_v) == 1L) {
      # expand category probabilities for all observations
      fy_group[, v] <- fy[1L, x[, v]]
    } else {
      # select correct category probability per observation
      fy_group[, v] <- fy[cbind(seq_len(nrow(fy)), x[, v])]
    }
  } # ord

  fy_group
}



# conditional density y -- assuming independence!!
# f(y_i | eta_i, x_i)
#
# but for a SINGLE observation y_i (and x_i), for given values of eta_i
#
lav_predict_fy_eta_i <- function(lavmodel = NULL, lavdata = NULL,
                                 lavsamplestats = NULL,
                                 y_i = NULL, x_i = NULL,
                                 eta_i = NULL, theta_sd = NULL, g = 1L,
                                 th = NULL, th_idx = NULL, log = TRUE,
                                 mlist = NULL, theta_blocks = NULL,
                                 ov_y_idx = integer(0L), ov_y_hat = NULL) {
  # ov_y_hat: if not NULL, the expected values of the observed dependent
  # variables 'ov_y_idx' (see lav_predict_ov_y())
  # theta_blocks: if not NULL, the blocks of indicators with residual
  # covariances (see lav_predict_theta_blocks()); the joint density of each
  # block replaces the univariate densities of its items
  # model matrices for this group; loop-invariant, so callers in a tight loop
  # may pass a precomputed 'mlist' to avoid rebuilding it on every call
  if (is.null(mlist)) {
    mm_in_group <- 1:lavmodel@nmat[g] + cumsum(c(0, lavmodel@nmat))[g]
    mlist <- lavmodel@GLIST[mm_in_group]
  }

  # linear predictor for all items
  yhat <-
    lav_lisrel_eyetax(
      mlist = mlist,
      exo = x_i,
      eta = eta_i,
      sample_mean = lavsamplestats@mean[[g]],
      ov_y_dummy_ov_idx = lavmodel@ov.y.dummy.ov.idx[[g]],
      ov_x_dummy_ov_idx = lavmodel@ov.x.dummy.ov.idx[[g]],
      ov_y_dummy_lv_idx = lavmodel@ov.y.dummy.lv.idx[[g]],
      ov_x_dummy_lv_idx = lavmodel@ov.x.dummy.lv.idx[[g]],
      delta = FALSE, direct_x = TRUE
    )

  if (!is.null(ov_y_hat)) {
    yhat[ov_y_idx] <- ov_y_hat
  }

  # P(y_i | eta_i, x_i) for all items
  if (all(lavdata@ov$type == "numeric")) {
    # NORMAL case
    fy <- dnorm(y_i, mean = yhat, sd = theta_sd, log = log)
  } else {
    nvar_g <- lavmodel@nvar[g]
    var_type <- lav_predict_ov_type(lavdata, g = g)[seq_len(nvar_g)]
    fy <- numeric(nvar_g)

    # numeric variables: vectorised normal density
    num_idx <- which(var_type == "numeric")
    if (length(num_idx) > 0L) {
      fy[num_idx] <- dnorm(y_i[num_idx],
        mean = yhat[num_idx], sd = theta_sd[num_idx], log = log
      )
    }

    # ordered variables: P(y = k) = Phi((tau_k - yhat)/sd) -
    # Phi((tau_{k-1} - yhat)/sd), with tau_0 = -Inf and tau_{ncat} = +Inf.
    # Computed for all ordered items at once (two vectorised pnorm calls
    # instead of a per-item loop with two scalar pnorm calls each).
    ord_idx <- which(var_type == "ordered")
    if (length(ord_idx) > 0L) {
      # missing responses -> NA density
      na_mask <- is.na(y_i[ord_idx])
      if (any(na_mask)) {
        fy[ord_idx[na_mask]] <- as.numeric(NA)
      }
      obs <- ord_idx[!na_mask]
      if (length(obs) > 0L) {
        k <- y_i[obs] # observed category (1-based)
        # number of categories per variable, and the 0-based offset of each
        # variable's thresholds within 'th' (match() locates the first
        # threshold, which is robust to placeholder entries for the
        # numeric variables, i.e. th.idx == 0)
        ncat <- tabulate(th_idx, nbins = nvar_g)[obs] + 1L
        th_off <- match(obs, th_idx) - 1L

        # upper threshold tau_k (Inf for the top category)
        upper <- th[th_off + k]
        upper[k == ncat] <- Inf
        # lower threshold tau_{k-1} (-Inf for the first category)
        lower <- rep(-Inf, length(obs))
        nz <- k > 1L
        lower[nz] <- th[th_off[nz] + k[nz] - 1L]

        sd_obs <- theta_sd[obs]
        yhat_obs <- yhat[obs]
        if (log) {
          # no floor at .Machine$double.eps: the objective would be flat in
          # eta (see lav_predict_log_prob_interval())
          fy[obs] <- lav_predict_log_prob_interval(
            zl = (lower - yhat_obs) / sd_obs, zu = (upper - yhat_obs) / sd_obs
          )
        } else {
          prob <- pnorm((upper - yhat_obs) / sd_obs) -
            pnorm((lower - yhat_obs) / sd_obs)
          prob[prob < .Machine$double.eps] <- .Machine$double.eps
          fy[obs] <- prob
        }
      }
    }

    # guard against unexpected variable types
    bad_idx <- which(!var_type %in% c("numeric", "ordered"))
    if (length(bad_idx) > 0L) {
      v <- bad_idx[1L]
      lav_msg_stop(gettextf("unknown type: `%1$s' for variable: %2$s",
        var_type[v], lavdata@ov.names[[g]][v])
      )
    }
  }

  # blocks of indicators with residual covariances: the (log) joint density
  # of the block is stored in the first (observed) item of the block, and
  # zero (log) or one (no log) in the remaining items
  if (length(theta_blocks) > 0L) {
    yhat <- as.numeric(yhat)
    y_i <- as.numeric(y_i)
    for (b in theta_blocks) {
      obs <- !is.na(y_i[b$idx])
      if (sum(obs) < 2L) {
        next # zero or one observed item: univariate density is exact
      }
      if (all(obs)) {
        block <- b
      } else {
        # marginal density of the observed items of this block
        block <- lav_predict_theta_block_prep(
          theta = b$theta[obs, obs, drop = FALSE],
          idx = b$idx[obs], ord = b$ord[obs]
        )
      }
      logp <- lav_predict_theta_block_logp(
        block = block, y = y_i[block$idx], yhat = yhat[block$idx],
        th = th, th_idx = th_idx
      )
      fy[block$idx] <- if (log) 0 else 1
      fy[block$idx[1L]] <- if (log) logp else exp(logp)
    }
  }

  fy
}

# the precision matrix of the vague prior that is added to the likelihood, to
# stabilize the ML scores: 1e-05 for a latent variable with a variance of (at
# most) 1. For larger variances, the precision is relative to the variance:
# otherwise, the 'vague' prior is informative (its standard deviation is 316),
# and the ML scores are shrunken towards the mean
lav_predict_vague_prior <- function(vetax = NULL) {
  var_lv <- unname(diag(as.matrix(vetax)))
  var_lv[!is.finite(var_lv)] <- 1
  diag(1e-05 / pmax(1, var_lv), nrow = length(var_lv))
}

# the type ("numeric" or "ordered") of the observed variables of group 'g', in
# the order of the columns of the data of this group. The rows of lavdata@ov
# are in the order of the first group, and contain the variables of all the
# groups: always match by name, never by position
lav_predict_ov_type <- function(lavdata = NULL, g = 1L) {
  lavdata@ov$type[match(lavdata@ov.names[[g]], lavdata@ov$name)]
}

# the blocks of indicators that are connected by residual covariances (the
# connected components of the non-zero pattern of THETA), excluding the
# indices in 'exclude' (the ov.x dummies). Only blocks with two or more
# items are returned; NULL if THETA is diagonal (conditional independence).
# Each block contains the ingredients that do not depend on eta (see
# lav_predict_theta_block_prep()).
lav_predict_theta_blocks <- function(theta = NULL, var_type = NULL,
                                     exclude = integer(0L)) {
  nvar <- nrow(theta)
  adj <- theta != 0
  diag(adj) <- FALSE
  adj[exclude, ] <- FALSE
  adj[, exclude] <- FALSE
  if (!any(adj)) {
    return(NULL)
  }

  # connected components (breadth-first search)
  comp <- integer(nvar)
  ncomp <- 0L
  for (i in seq_len(nvar)) {
    if (comp[i] > 0L) next
    ncomp <- ncomp + 1L
    todo <- i
    while (length(todo) > 0L) {
      j <- todo[1L]
      todo <- todo[-1L]
      if (comp[j] == 0L) {
        comp[j] <- ncomp
        todo <- c(todo, which(adj[j, ] & comp == 0L))
      }
    }
  }
  comp_size <- tabulate(comp, nbins = ncomp)

  out <- lapply(which(comp_size > 1L), function(k) {
    idx <- which(comp == k)
    theta_k <- theta[idx, idx, drop = FALSE]
    # the joint density requires a positive definite THETA block
    if (inherits(try(chol(theta_k), silent = TRUE), "try-error")) {
      return(NULL)
    }
    lav_predict_theta_block_prep(
      theta = theta_k, idx = idx, ord = var_type[idx] == "ordered"
    )
  })
  if (any(vapply(out, is.null, logical(1L)))) {
    lav_msg_warn(gettext(
      "The (residual) variance matrix THETA is not positive definite; for
      the indicators involved, the factor scores ignore the residual
      covariances (and assume conditional independence)."))
    out <- out[!vapply(out, is.null, logical(1L))]
  }
  if (length(out) == 0L) {
    return(NULL)
  }

  out
}

# the parts of the joint density of a block of items that do not depend on
# eta: y_c (numeric items) is normal, with covariance theta_cc; given y_c, the
# latent responses y*_o of the ordered items are normal with mean
# yhat_o + b_oc (y_c - yhat_c) and covariance s_oo = theta_oo - b_oc theta_co,
# where b_oc = theta_oc theta_cc^{-1}
lav_predict_theta_block_prep <- function(theta = NULL, idx = NULL,
                                         ord = NULL) {
  c_idx <- which(!ord)
  o_idx <- which(ord)
  out <- list(idx = idx, ord = ord, theta = theta,
              c_idx = c_idx, o_idx = o_idx)

  if (length(c_idx) > 0L) {
    theta_cc <- theta[c_idx, c_idx, drop = FALSE]
    out$chol_cc <- chol(theta_cc)
    if (length(o_idx) > 0L) {
      b_oc <- theta[o_idx, c_idx, drop = FALSE] %*% chol2inv(out$chol_cc)
      out$b_oc <- b_oc
      s_oo <- theta[o_idx, o_idx, drop = FALSE] -
        b_oc %*% theta[c_idx, o_idx, drop = FALSE]
    }
  } else {
    s_oo <- theta
  }

  if (length(o_idx) > 0L) {
    out$s_oo <- s_oo
    out$sd_oo <- sqrt(diag(s_oo))
    if (length(o_idx) == 2L) {
      out$rho <- s_oo[1L, 2L] / prod(out$sd_oo)
    } else if (length(o_idx) > 2L) {
      out$l_oo <- t(chol(s_oo))
      out$ghk_u <- lav_predict_ghk_points(ndim = length(o_idx) - 1L)
    }
  }

  out
}

# log of the joint density of the items in a block, given the linear
# predictor yhat (for these items)
lav_predict_theta_block_logp <- function(block = NULL, y = NULL, yhat = NULL,
                                         th = NULL, th_idx = NULL) {
  c_idx <- block$c_idx
  o_idx <- block$o_idx
  logp <- 0

  # numeric items: multivariate normal density
  m_o <- yhat[o_idx]
  if (length(c_idx) > 0L) {
    res_c <- y[c_idx] - yhat[c_idx]
    z <- backsolve(block$chol_cc, res_c, transpose = TRUE)
    logp <- -0.5 * sum(z * z) - sum(log(diag(block$chol_cc))) -
      0.5 * length(c_idx) * log(2 * pi)
    if (length(o_idx) > 0L) {
      m_o <- m_o + as.numeric(block$b_oc %*% res_c)
    }
  }

  # ordered items: probability of the rectangle [lower, upper] for y*_o
  if (length(o_idx) > 0L) {
    bounds <- lav_predict_ord_bounds(
      y = y[o_idx], var_idx = block$idx[o_idx], th = th, th_idx = th_idx
    )
    if (length(o_idx) == 1L) {
      return(logp + lav_predict_log_prob_interval(
        zl = (bounds$lower - m_o) / block$sd_oo,
        zu = (bounds$upper - m_o) / block$sd_oo
      ))
    } else if (length(o_idx) == 2L) {
      zl <- (bounds$lower - m_o) / block$sd_oo
      zu <- (bounds$upper - m_o) / block$sd_oo
      prob <- pbinorm(
        upper_x = zu[1L], upper_y = zu[2L],
        lower_x = zl[1L], lower_y = zl[2L], rho = block$rho
      )
      if (!is.finite(prob) || prob < sqrt(.Machine$double.eps)) {
        # small probability: the difference of the four cdf values has lost
        # its accuracy if the rectangle is in an upper tail; reflect these
        # variables (z -> -z), so that only lower tails are needed
        flip <- zl > 0
        sgn <- 1 - 2 * flip
        a <- ifelse(flip, -zu, zl)
        b <- ifelse(flip, -zl, zu)
        prob <- pbinorm(
          upper_x = b[1L], upper_y = b[2L],
          lower_x = a[1L], lower_y = a[2L], rho = block$rho * prod(sgn)
        )
        if (!is.finite(prob) || prob < .Machine$double.xmin) {
          prob <- .Machine$double.xmin
        }
      }
      return(logp + log(prob))
    } else {
      prob <- lav_predict_ghk_prob(
        lower = bounds$lower - m_o, upper = bounds$upper - m_o,
        l_chol = block$l_oo, u = block$ghk_u
      )
    }
    if (!is.finite(prob) || prob < .Machine$double.eps) {
      prob <- .Machine$double.eps
    }
    logp <- logp + log(prob)
  }

  logp
}

# log(pnorm(zu) - pnorm(zl)), elementwise, for zl < zu. If the probability is
# small, the difference is computed in the lower tail (after a reflection, if
# zl > 0) and on the log scale, so that the result is still accurate (and not
# constant) far in the tails: with a floor (at .Machine$double.eps) on the
# probability, the objective of lav_predict_eta_ebm_ml() is flat in eta if
# the starting values are far from the data, and the optimizer does not
# move. For probabilities above sqrt(.Machine$double.eps), the result is the
# plain log of the difference (as before).
lav_predict_log_prob_interval <- function(zl = NULL, zu = NULL) {
  prob <- pnorm(zu) - pnorm(zl)
  small_idx <- which(!(prob >= sqrt(.Machine$double.eps)))
  if (length(small_idx) == 0L) {
    return(log(prob))
  }
  out <- prob
  out[-small_idx] <- log(prob[-small_idx])

  a <- zl[small_idx]
  b <- zu[small_idx]
  flip <- which(a > 0)
  if (length(flip) > 0L) {
    tmp <- a[flip]
    a[flip] <- -b[flip]
    b[flip] <- -tmp
  }
  log_b <- pnorm(b, log.p = TRUE)
  log_a <- pnorm(a, log.p = TRUE)
  tmp <- log_b + log1p(-exp(log_a - log_b))
  # zl == zu (or not a number): smallest (log) probability
  tmp[!is.finite(tmp)] <- log(.Machine$double.xmin)
  out[small_idx] <- tmp

  out
}

# lower and upper thresholds of the observed categories 'y' (1-based) of the
# ordered variables 'var_idx'; -Inf/+Inf for the first/last category
lav_predict_ord_bounds <- function(y = NULL, var_idx = NULL, th = NULL,
                                   th_idx = NULL) {
  ncat <- tabulate(th_idx, nbins = max(var_idx))[var_idx] + 1L
  th_off <- match(var_idx, th_idx) - 1L
  upper <- th[th_off + y]
  upper[y == ncat] <- Inf
  lower <- rep(-Inf, length(y))
  nz <- y > 1L
  lower[nz] <- th[th_off[nz] + y[nz] - 1L]
  list(lower = lower, upper = upper)
}

# the predicted values of the observed variables (type = "yhat") are a linear
# function of the latent variables (including the dummy lv's): get the slopes,
# one [nvar x nlv] matrix per group
lav_predict_yhat_slopes <- function(lavmodel = NULL, lavsamplestats = NULL,
                                    exo = NULL) {
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  exo_1 <- lapply(exo, function(x) {
    if (is.null(x)) NULL else x[1L, , drop = FALSE]
  })
  lapply(seq_len(lavsamplestats@ngroups), function(g) {
    nlv <- ncol(lavmodel@GLIST[mm_idx[[g]]]$lambda)
    yhat_at <- function(x) {
      eta <- lapply(mm_idx, function(idx) {
        matrix(0, 1L, ncol(lavmodel@GLIST[idx]$lambda))
      })
      eta[[g]][1L, ] <- x
      lav_model_yhat(
        lavmodel = lavmodel, lavsamplestats = lavsamplestats,
        exo = exo_1, eta = eta
      )[[g]][1L, ]
    }
    origin <- yhat_at(numeric(nlv))
    slopes <- vapply(seq_len(nlv), function(j) {
      yhat_at(as.numeric(seq_len(nlv) == j)) - origin
    }, numeric(length(origin)))
    matrix(slopes, ncol = nlv)
  })
}

# squared Mahalanobis distances of the rows of 'dev' (deviations from the mean).
# 'sigma' may be singular (for example, the scores of a higher-order factor are
# an exact linear function of the scores of its indicators): the distances are
# computed in the space where the deviations vary. (The variables are
# standardized first: the rank should not depend on their scale.)
lav_predict_mdist_d2 <- function(dev = NULL, sigma = NULL) {
  dev <- unclass(dev)
  if (ncol(dev) == 0L) {
    return(numeric(nrow(dev)))
  }
  rowSums((dev %*% lav_predict_mdist_root(sigma))^2)
}

# a matrix R with as many columns as the rank of the covariance matrix 'sigma',
# such that the squared distance of d is sum((d R)^2)
lav_predict_mdist_root <- function(sigma = NULL) {
  sd1 <- sqrt(pmax(diag(sigma), 0))
  sd1[sd1 == 0] <- 1
  eig <- eigen(sigma / tcrossprod(sd1), symmetric = TRUE)
  keep <- which(eig$values > 1e-10 * max(eig$values, 0))
  eig$vectors[, keep, drop = FALSE] / sd1 /
    rep(sqrt(eig$values[keep]), each = length(sd1))
}

# the (squared) distances of the residuals r = y - E(y) - lambda (eta - E(eta)).
# 'lambda' contains the slopes of the predicted values on the latent variables
# (including the dummies of the covariates).
#
# The residuals of the ML (Bartlett) scores only vary in the directions that do
# not depend on the latent variables: their rank is the number of variables
# minus the rank of lambda. The residuals of the EBM (regression) scores also
# vary (a little) in the other directions, but only because these scores are
# shrunken towards their means. Therefore, use the combinations N'r, where the
# columns of N are a basis of the null space of lambda': as N'lambda = 0,
# N'r = N'(y - E(y)). The distances do not depend on the scale of the variables,
# or on the method that is used to compute the scores.
#
# If some residuals are missing, only the available ones are used. NA if there
# are none (the covariates 'x_idx', that do not have a residual, do not count)
lav_predict_mdist_resid <- function(resid = NULL, sigma = NULL, lambda = NULL,
                                    x_idx = integer(0L)) {
  resid <- unname(unclass(resid))
  not_x <- setdiff(seq_len(ncol(resid)), x_idx)
  d2 <- rep(as.numeric(NA), nrow(resid))
  id <- lav_predict_row_id(is.na(resid) + 0)
  for (rows in split(seq_along(id), match(id, unique(id)))) {
    ok <- which(!is.na(resid[rows[1L], ]))
    if (!any(ok %in% not_x)) next
    basis <- lav_predict_mdist_null(
      lambda = lambda[ok, , drop = FALSE], sd1 = sqrt(diag(sigma)[ok])
    )
    d2[rows] <- lav_predict_mdist_d2(
      resid[rows, ok, drop = FALSE] %*% basis,
      t(basis) %*% sigma[ok, ok, drop = FALSE] %*% basis
    )
  }
  d2
}

# a basis of the null space of t(lambda); sd1: the standard deviations of the
# variables (the rank should not depend on the scales)
lav_predict_mdist_null <- function(lambda = NULL, sd1 = NULL) {
  sd1[sd1 == 0] <- 1
  lambda <- lambda / sd1
  size <- sqrt(colSums(lambda^2))
  lambda <- lambda[, size > 0, drop = FALSE] /
    rep(size[size > 0], each = nrow(lambda))
  qr_1 <- qr(lambda)
  basis <- qr.Q(qr_1, complete = TRUE)
  basis[, seq_len(nrow(lambda)) > qr_1$rank, drop = FALSE] / sd1
}

# models without latent variables (conditional.x = FALSE): the (squared)
# distances of the residuals of the dependent variables, given the covariates
# ('x_idx'). They are based on the covariance matrix of (the available)
# residuals, so the expected value is the number of dependent variables. A
# residual is missing if the variable itself, or a covariate with an effect on
# this variable, is missing
lav_predict_mdist_path <- function(y = NULL, mean_1 = NULL, sigma = NULL,
                                   x_idx = integer(0L)) {
  dev <- t(t(unname(y)) - drop(mean_1))
  y_idx <- setdiff(seq_len(ncol(dev)), x_idx)
  resid <- dev[, y_idx, drop = FALSE]
  omega <- sigma[y_idx, y_idx, drop = FALSE]
  if (length(x_idx) > 0L) {
    sigma_yx <- sigma[y_idx, x_idx, drop = FALSE]
    slopes <- sigma_yx %*% lav_predict_solve(sigma[x_idx, x_idx, drop = FALSE])
    sd_x <- sqrt(diag(sigma)[x_idx])
    # (no rounding errors)
    slopes[abs(slopes) * rep(sd_x, each = length(y_idx)) <
             1e-10 * sqrt(diag(omega))] <- 0
    resid <- resid -
      lav_lisrel_eta_slopes(dev[, x_idx, drop = FALSE], slopes)
    omega <- omega - slopes %*% t(sigma_yx)
  }

  d2 <- rep(as.numeric(NA), nrow(dev))
  id <- lav_predict_row_id(is.na(resid) + 0)
  for (rows in split(seq_along(id), match(id, unique(id)))) {
    ok <- which(!is.na(resid[rows[1L], ]))
    if (length(ok) > 0L) {
      d2[rows] <- lav_predict_mdist_d2(
        resid[rows, ok, drop = FALSE], omega[ok, ok, drop = FALSE]
      )
    }
  }
  d2
}

# continuous data: the (squared) distances of the cases with missing values.
# The factor scores and the predicted values of the observed variables are a
# linear function of the (centered) observed values: A (y - E(y)). A depends on
# the missing-data pattern, because the factor scores are based on the observed
# values only. The distance is based on the covariance matrix A Sigma A' of the
# available values, as for the complete cases. (For type = "resid", see
# lav_predict_mdist_resid().)
# - type = "lv": NA if the score of a latent variable is missing
# mdist: a list with the distances of all the cases, only the values of the
# cases with missing values are replaced
# pred: the scores or the predicted values; mean_1: their means; var_x: the
# variance of their conditional means given the covariates
# (conditional.x = TRUE only)
lav_predict_mdist_mi <- function(mdist = NULL, type = "lv", pred = NULL,
                                 lavmodel = NULL, lavdata = NULL,
                                 lavsamplestats = NULL,
                                 lavimplied = NULL, lavpta = NULL,
                                 data_obs = NULL, exo = NULL,
                                 method = "EBM", transform = FALSE,
                                 sigma = NULL, mean_1 = NULL, var_x = NULL) {
  groups <- seq_len(lavdata@ngroups)
  # the missing-data patterns
  mp <- lapply(groups, function(g) {
    obs <- !is.na(unname(data_obs[[g]]))
    idx <- which(rowSums(obs) < ncol(obs))
    key <- apply(obs[idx, , drop = FALSE] + 0L, 1L, paste, collapse = "")
    first <- idx[!duplicated(key)]
    list(obs = obs[first, , drop = FALSE],
         case_idx = lapply(unique(key), function(x) idx[key == x]))
  })

  # to find A: for every pattern, the values of a case with zero values, and
  # of cases with a value of one standard deviation for one of the variables
  y <- lapply(groups, function(g) {
    nvar <- ncol(data_obs[[g]])
    obs <- mp[[g]]$obs
    if (nrow(obs) == 0L) {
      return(matrix(0, 1L, nvar))
    }
    steps <- rbind(0, diag(sqrt(diag(sigma[[g]])), nrow = nvar))
    out <- steps[rep(seq_len(nvar + 1L), times = nrow(obs)), , drop = FALSE]
    out[!obs[rep(seq_len(nrow(obs)), each = nvar + 1L), ]] <- as.numeric(NA)
    out
  })
  exo_1 <- lapply(groups, function(g) {
    if (is.null(exo[[g]])) {
      NULL
    } else {
      exo[[g]][rep(1L, nrow(y[[g]])), , drop = FALSE]
    }
  })
  if (type == "lv") {
    # (the warnings were already given for the real data)
    res <- suppressWarnings(lav_predict_eta(
      lavmodel = lavmodel, lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied, lavpta = lavpta, data_obs = y, exo = exo_1,
      method = method, transform = transform
    ))
    res <- lapply(groups, function(g) {
      res[[g]][, seq_len(ncol(pred[[g]])), drop = FALSE] # no dummies
    })
  } else {
    res <- lav_predict_yhat(
      lavmodel = lavmodel, lavdata = lavdata, lavsamplestats = lavsamplestats,
      lavimplied = lavimplied, lavpta = lavpta, data_obs = y, exo = exo_1,
      method = method
    )
  }

  for (g in groups) {
    nvar <- ncol(data_obs[[g]])
    sd1 <- sqrt(diag(sigma[[g]]))
    cor1 <- sigma[[g]] / tcrossprod(sd1)
    not_x <- setdiff(seq_len(nvar), lavmodel@ov.x.dummy.ov.idx[[g]])
    for (p in seq_len(nrow(mp[[g]]$obs))) {
      case_idx <- mp[[g]]$case_idx[[p]]
      res_p <- res[[g]][(p - 1L) * (nvar + 1L) + seq_len(nvar + 1L), ,
                        drop = FALSE]
      ok <- !is.na(res_p[1L, ])
      if ((type == "lv" && !all(ok)) || (type != "lv" && !any(ok[not_x]))) {
        mdist[[g]][case_idx] <- as.numeric(NA)
        next
      }
      obs <- which(mp[[g]]$obs[p, ])
      ok <- which(ok)
      a_sd <- t(res_p[1L + obs, ok, drop = FALSE]) - res_p[1L, ok]
      omega <- a_sd %*% cor1[obs, obs, drop = FALSE] %*% t(a_sd)
      pred_p <- unclass(pred[[g]])[case_idx, ok, drop = FALSE]
      if (!is.null(var_x)) {
        omega <- omega + var_x[[g]][ok, ok, drop = FALSE]
      }
      mdist[[g]][case_idx] <- lav_predict_mdist_d2(
        t(t(pred_p) - mean_1[[g]][ok]), omega
      )
    }
  }

  mdist
}

# P(lower < z < upper), z ~ N(0, l_chol l_chol'), using the GHK simulator
# with fixed (quasi-random) points 'u': no random numbers are used, and the
# result is a smooth function of lower/upper (as needed by the optimizer)
lav_predict_ghk_prob <- function(lower = NULL, upper = NULL, l_chol = NULL,
                                 u = NULL) {
  ndim <- length(lower)
  npoints <- nrow(u)
  z <- matrix(0, npoints, ndim - 1L)
  prob <- rep(1, npoints)
  for (k in seq_len(ndim)) {
    if (k > 1L) {
      shift <- as.numeric(z[, seq_len(k - 1L), drop = FALSE] %*%
                            l_chol[k, seq_len(k - 1L)])
    } else {
      shift <- 0
    }
    pa <- pnorm((lower[k] - shift) / l_chol[k, k])
    pb <- pnorm((upper[k] - shift) / l_chol[k, k])
    pk <- pb - pa
    prob <- prob * pk
    if (k < ndim) {
      p_draw <- pa + u[, k] * pk
      p_draw <- pmin(pmax(p_draw, 1e-15), 1 - 1e-15)
      z[, k] <- qnorm(p_draw)
    }
  }
  mean(prob)
}

# fixed (deterministic) quasi-random points in (0,1)^ndim: a Richtmyer
# (Kronecker) sequence based on the square roots of the first primes
lav_predict_ghk_points <- function(ndim = 1L, npoints = 2000L) {
  primes <- c(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
              59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113)
  if (ndim > length(primes)) {
    # more primes, if needed
    cand <- seq_len(ndim * 20L) + 1L
    is_prime <- vapply(cand, function(n) {
      n < 4L || all(n %% 2:floor(sqrt(n)) != 0L)
    }, logical(1L))
    primes <- cand[is_prime]
  }
  r <- seq_len(npoints)
  vapply(sqrt(primes[seq_len(ndim)]), function(a) (r * a) %% 1,
         numeric(npoints))
}

# transform = TRUE, single-level models, continuous data: the coefficients of
# the transformed (correlation-preserving) factor scores
#
# The transformation is conditional on the (observed) exogenous covariates x: if
# the scores are C_y (y - E(y | x)) + E(eta | x), the transformed scores are
#
#   T C_y (y - E(y | x)) + E(eta | x)
#
# and T gives the first part the covariance matrix V(eta | x). The covariance
# matrix of the transformed scores is then V(eta), and their covariances with
# the covariates are Cov(eta, x)
#
# fsc: the coefficients of the scores, for the observed variables; sigma: the
# covariance matrix of these variables, sigma_inv: its inverse; lambda: their
# loadings; veta: V(eta), including the dummies. x_lv_idx: the dummies of the
# covariates, x_pos: their positions among the observed variables (NA if a
# covariate is missing: it is not used). conditional.x = TRUE: all the moments
# are already conditional on the other covariates
# empty_idx: the factors without indicators, see lav_predict_tmat_empty()
# use_fsc = TRUE: the scores of lav_predict_ml_fsc(); their covariance matrix is
# not a function of Lambda' Sigma.inv Lambda. (This also holds if a covariate
# with a direct effect is missing)
lav_predict_transform_fsc <- function(fsc = NULL, sigma = NULL,
                                      sigma_inv = NULL, lambda = NULL,
                                      veta = NULL, x_lv_idx = integer(0L),
                                      x_pos = integer(0L),
                                      empty_idx = integer(0L),
                                      bartlett = FALSE, use_fsc = FALSE) {
  lv <- setdiff(seq_len(ncol(veta)), x_lv_idx)
  known <- !is.na(x_pos)
  x <- x_pos[known]
  y <- setdiff(seq_len(nrow(sigma)), x)

  # the moments given x
  veta_x <- veta[lv, lv, drop = FALSE]
  sigma_x <- sigma[y, y, drop = FALSE]
  if (length(x) > 0L) {
    x_inv <- lav_predict_solve(sigma[x, x, drop = FALSE])
    x_lv <- veta[x_lv_idx[known], lv, drop = FALSE]
    lv_slopes <- t(x_lv) %*% x_inv
    y_slopes <- sigma[y, x, drop = FALSE] %*% x_inv
    veta_x <- veta_x - lv_slopes %*% x_lv
    sigma_x <- sigma_x - y_slopes %*% sigma[x, y, drop = FALSE]
  }

  # m: Lambda' Sigma.inv Lambda. The covariance matrix of the scores is
  # V(eta) m V(eta) (regression) or m^{-1} (Bartlett)
  fsc_y <- fsc[lv, y, drop = FALSE]
  empty <- match(intersect(empty_idx, lv), lv)
  if (use_fsc || !all(known)) {
    m <- matrix(0, length(lv), length(lv))
    idx <- setdiff(which(rowSums(fsc_y != 0) > 0), empty)
    tmp <- fsc_y[idx, , drop = FALSE]
    tmp <- tmp %*% sigma_x %*% t(tmp)
    if (bartlett) {
      m[idx, idx] <- lav_predict_solve(tmp)
    } else {
      v_inv <- lav_predict_solve(veta_x[idx, idx, drop = FALSE])
      m[idx, idx] <- v_inv %*% tmp %*% v_inv
    }
  } else {
    lambda <- lambda[y, lv, drop = FALSE]
    m <- t(lambda) %*% sigma_inv[y, y, drop = FALSE] %*% lambda
  }
  fsc_y <- lav_predict_tmat_empty(
    m = m, veta = veta_x, empty_idx = empty, bartlett = bartlett
  ) %*% fsc_y

  fsc[lv, y] <- fsc_y
  if (length(x) > 0L) {
    fsc[lv, x] <- lv_slopes - fsc_y %*% y_slopes
  }
  fsc
}

# single block only (Bartlett/determinacy), for internal use in
# lav_sam_step1_local()
lav_predict_tmat_det_internal <- function(sigma_1 = NULL, veta = NULL,
                                          lambda = NULL) {
    sigma_inv <- solve(sigma_1)
    veta_sqrt <- lav_mat_sym_sqrt(veta)
    veta_inv_sqrt <- lav_mat_sym_sqrt(solve(veta))
    tmp <- veta_sqrt %*% t(lambda) %*% sigma_inv %*% lambda %*% veta_sqrt
    tmp_sqrt <- lav_mat_sym_sqrt(tmp)
    tmat <- veta_sqrt %*% tmp_sqrt %*% veta_inv_sqrt
    tmat
}

# the same two forms, but starting from the covariance matrix of the
# (untransformed) factor scores 'fs_cov' (single block); the result T
# satisfies T fs_cov T' = veta
#
# used when Lambda' Sigma.inv Lambda does not describe the covariance matrix
# of the factor scores: for categorical data, where fs_cov is the empirical
# covariance matrix of the scores (see lav_predict_eta_ebm_ml())
#
# Bartlett/determinacy form: fs_cov^-1 plays the role of
# Lambda' Sigma.inv Lambda
lav_predict_tmat_det_cov <- function(fs_cov = NULL, veta = NULL) {
  veta_sqrt <- lav_mat_sym_sqrt(veta)
  veta_inv_sqrt <- lav_mat_sym_sqrt(lav_predict_solve(veta))
  tmp <- veta_sqrt %*% lav_predict_solve(fs_cov) %*% veta_sqrt
  veta_sqrt %*% lav_mat_sym_sqrt(tmp) %*% veta_inv_sqrt
}

# Green/regression form: fs_cov plays the role of
# V(ETA) Lambda' Sigma.inv Lambda V(ETA)
lav_predict_tmat_green_cov <- function(fs_cov = NULL, veta = NULL) {
  veta_sqrt <- lav_mat_sym_sqrt(veta)
  tmp <- veta_sqrt %*% fs_cov %*% veta_sqrt
  veta_sqrt %*% lav_mat_sym_sqrt(lav_predict_solve(tmp)) %*% veta_sqrt
}

# the transformation matrix, starting from m = Lambda' Sigma.inv Lambda (or its
# missing-data-pattern version): Green (regression scores) or Krijnen/McDonald
# (Bartlett scores), with a pseudo-inverse if a factor has no information
#
# empty_idx: factors without observed indicators (empty columns in Lambda:
# higher-order factors, phantom factors):
# the observed indicators carry no information about these factors beyond
# the scores of the factors with indicators (block 1): both the regression
# scores and the (collapsed) Bartlett scores of a higher-order factor are an
# exact linear function of the block-1 scores, so the covariance matrix of
# the factor scores is singular, and no linear transformation can give them
# the model-implied variance. We apply the transformation (Green or
# Krijnen/McDonald) to block 1 only, and compute the scores of the other
# factors as the model-implied conditional means given the transformed
# block-1 scores: fs_e = veta_e1 veta_11^-1 fs_1. This restores the
# covariances of these factors with block 1, but their variance is the
# 'explained' part veta_e1 veta_11^-1 veta_1e only (a warning is issued)
lav_predict_tmat_empty <- function(m = NULL, veta = NULL, empty_idx = NULL,
                                   bartlett = FALSE) {
  nfac <- nrow(veta)
  obs_idx <- setdiff(seq_len(nfac), empty_idx)
  veta_11 <- veta[obs_idx, obs_idx, drop = FALSE]
  m_11 <- m[obs_idx, obs_idx, drop = FALSE]
  veta_sqrt <- lav_mat_sym_sqrt(veta_11)
  if (bartlett) {
    veta_inv_sqrt <- lav_mat_sym_sqrt(lav_predict_solve(veta_11))
    tmp <- veta_sqrt %*% m_11 %*% veta_sqrt
    tmat_11 <- veta_sqrt %*% lav_mat_sym_sqrt(tmp) %*% veta_inv_sqrt
  } else {
    veta32 <- veta_11 %*% veta_sqrt
    tmp <- veta32 %*% m_11 %*% veta32
    tmat_11 <- veta_sqrt %*% lav_mat_sym_sqrt(lav_predict_solve(tmp)) %*%
      veta_sqrt
  }
  tmat <- matrix(0, nrow = nfac, ncol = nfac)
  tmat[obs_idx, obs_idx] <- tmat_11
  tmat[empty_idx, obs_idx] <- veta[empty_idx, obs_idx, drop = FALSE] %*%
    lav_predict_solve(veta_11) %*% tmat_11
  tmat
}

# recode the ordered variables in newdata, using the categories of the
# data that was used to fit the model (stored in lavdata@ov$lnam), and not
# the categories that happen to be present in newdata (github issue #665)
#
# - the ordered variables are returned as ordered factors with levels
#   1, 2, ..., nlev (the integer codes used internally), so that categories
#   that are not observed in newdata are still counted (in combination with
#   allow.empty.cell = TRUE)
# - a value in newdata that was not observed in the original data
#   results in an error
lav_predict_recode_ordered <- function(newdata = NULL, ov = NULL) {
  ord_idx <- which(ov$type == "ordered")
  if (length(ord_idx) == 0L) {
    return(newdata)
  }
  if (is.matrix(newdata)) {
    newdata <- as.data.frame(newdata, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(newdata)) {
    return(newdata)
  }

  for (i in ord_idx) {
    this_name <- ov$name[i]
    if (!this_name %in% names(newdata)) {
      next # lav_lavdata() will complain
    }
    x <- newdata[[this_name]]
    nlev <- as.integer(ov$nlev[i])
    lnam <- if (is.null(ov$lnam)) "" else ov$lnam[i]
    if (is.na(lnam) || !nzchar(lnam)) {
      # no labels (eg, the model was fitted using sample statistics)
      lev <- as.character(seq_len(nlev))
    } else {
      lev <- strsplit(lnam, "|", fixed = TRUE)[[1]]
    }

    if (is.factor(x) && identical(paste(levels(x), collapse = "|"), lnam)) {
      # same levels as the original data
      code <- as.integer(x)
    } else if (length(lev) != nlev) {
      # we cannot recover the labels (they contain a "|"?)
      if (is.factor(x) && nlevels(x) == nlev) {
        code <- as.integer(x)
      } else {
        lav_msg_stop(gettextf(
          "Unable to match the categories of the ordered variable %s
          in newdata with the categories in the original data.",
          dQuote(this_name)))
      }
    } else {
      x_chr <- as.character(x)
      x_chr[is.na(x)] <- NA_character_ # NaN -> NA
      code <- match(x_chr, lev)
      bad_idx <- which(is.na(code) & !is.na(x_chr))
      if (length(bad_idx) > 0L) {
        # perhaps the labels differ only in the way the numbers are written?
        lev_num <- suppressWarnings(as.numeric(lev))
        x_num <- if (is.factor(x)) {
          suppressWarnings(as.numeric(x_chr))
        } else if (is.numeric(x) || is.logical(x)) {
          as.numeric(x)
        } else {
          suppressWarnings(as.numeric(x_chr))
        }
        if (!anyNA(lev_num)) {
          # numeric categories
          code <- match(x_num, lev_num)
          code[is.na(x_chr)] <- NA_integer_
        } else if (is.numeric(x) && !is.factor(x) &&
                   all(x_num[!is.na(x_num)] %in% seq_len(nlev))) {
          # original data: labels; newdata: integer codes
          code <- as.integer(x_num)
        }
        bad_idx <- which(is.na(code) & !is.na(x_chr))
      }
      if (length(bad_idx) > 0L) {
        lav_msg_stop(gettextf(
          "The ordered variable %1$s in newdata contains values that do not
          correspond to a category in the original data: %2$s. The categories
          in the original data are: %3$s.",
          dQuote(this_name),
          lav_msg_view(unique(x_chr[bad_idx]), log_sep = "none"),
          lav_msg_view(lev, log_sep = "none")))
      }
    }
    newdata[[this_name]] <- factor(code, levels = seq_len(nlev),
                                   ordered = TRUE)
  }

  newdata
}
