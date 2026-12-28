# level-specific fit measures for multilevel models, using the
# 'partially saturated model' approach (Ryu & West, 2009):
#
# - to assess the fit of the WITHIN part of the model, we fit an auxiliary
#   model where the between part is saturated (and vice versa); any misfit
#   of this partially saturated model can then be attributed to the
#   within part only
# - for the incremental fit indices (CFI/TLI), we also need level-specific
#   baseline models: the independence model at the target level, again
#   combined with a saturated model at the other level
#
# the (fitted) partially saturated models are stored in the @internal slot
# (internal$fit.by.level), and are used by fitMeasures(..., level = ) and
# by summary(..., fit.measures = TRUE)
#
# YR 11 July 2026 (initial version)

# generate 'saturated' rows for all blocks at the other level(s)
# (level != level_keep)
#
# important: any exogenous (fixed.x) covariates at the saturated level
# must REMAIN exogenous, because we re-use the sample statistics (and h1)
# slots of the original model: the saturated part is therefore saturated
# *conditionally* on the covariates (free y-(co)variances, free y~x
# slopes), just as if the user had written out a saturated level in the
# model syntax
#
# moments: the means and (co)variances (per block) of the observed variables
#   that are used for the starting values
# cholesky: if TRUE, the (residual) covariance matrix of the variables is LL',
#   where L contains the (free) loadings of orthogonal latent variables with
#   unit variance; in this way, it is always positive (semi)definite
lav_fit_by_level_sat_rows <- function(lavobject, level_keep = 1L,
                                      moments = lavobject@h1$implied,
                                      cholesky = FALSE) {
  lavdata <- lavobject@Data
  lavpta <- lavobject@pta
  nlevels <- lavdata@nlevels
  ngroups <- lavdata@ngroups
  fixed_x <- lavobject@Options$fixed.x

  lhs <- op <- rhs <- character(0L)
  block <- group <- level <- free <- exo <- integer(0L)
  ustart <- numeric(0L)

  add_rows <- function(lhs1, op1, rhs1, b, g, l, free1, exo1, ustart1) {
    n <- length(lhs1)
    lhs <<- c(lhs, lhs1)
    op <<- c(op, rep(op1, n))
    rhs <<- c(rhs, rhs1)
    block <<- c(block, rep(b, n))
    group <<- c(group, rep(g, n))
    level <<- c(level, rep(l, n))
    free <<- c(free, rep(free1, length.out = n))
    exo <<- c(exo, rep(exo1, length.out = n))
    ustart <<- c(ustart, rep(ustart1, length.out = n))
    invisible(NULL)
  }

  for (g in seq_len(ngroups)) {
    for (l in seq_len(nlevels)) {
      if (l == level_keep) {
        next
      }
      b <- (g - 1L) * nlevels + l

      ov_names <- lavpta$vnames$ov[[b]]
      if (fixed_x) {
        # (not if it is a dependent variable at another level: free moments)
        pt <- lavobject@ParTable
        ov_x <- intersect(lavpta$vnames$ov.x[[b]],
                          pt$lhs[pt$block == b & pt$exo == 1L])
      } else {
        ov_x <- character(0L)
      }
      ov_nox <- ov_names[!ov_names %in% ov_x]

      # starting values: the (residual) covariances, the slopes and the
      # intercepts
      cov_b <- unname(moments$cov[[b]])
      mean_b <- drop(unname(moments$mean[[b]]))
      if (is.null(cov_b)) {
        cov_b <- matrix(as.numeric(NA), length(ov_names), length(ov_names))
      }
      if (is.null(mean_b)) {
        mean_b <- rep(as.numeric(NA), length(ov_names))
      }
      x_idx <- match(ov_x, ov_names)
      nox_idx <- match(ov_nox, ov_names)
      res_cov <- cov_b[nox_idx, nox_idx, drop = FALSE]
      int <- mean_b[nox_idx]
      beta <- matrix(as.numeric(NA), length(ov_x), length(ov_nox))
      if (length(ov_x) > 0L && !anyNA(cov_b)) {
        s_xy <- cov_b[x_idx, nox_idx, drop = FALSE]
        tmp <- try(solve(cov_b[x_idx, x_idx, drop = FALSE], s_xy),
                   silent = TRUE)
        if (!inherits(tmp, "try-error")) {
          beta <- tmp # nx x ny
          res_cov <- res_cov - crossprod(s_xy, beta)
          int <- int - drop(crossprod(beta, mean_b[x_idx]))
        }
      }

      # 1. variances
      is_x <- ov_names %in% ov_x
      variance <- diag(cov_b)
      variance[nox_idx] <- if (cholesky) 0 else diag(res_cov)
      add_rows(ov_names, "~~", ov_names, b, g, l,
               free1 = ifelse(is_x | cholesky, 0L, 1L),
               exo1 = ifelse(is_x, 1L, 0L),
               ustart1 = variance)

      # 2. covariances among the non-exogenous variables
      pairs <- which(lower.tri(res_cov), arr.ind = TRUE)
      if (cholesky) {
        lv_names <- paste0(".sat", l, ".", seq_along(ov_nox))
        l_mat <- try(t(chol(res_cov)), silent = TRUE)
        if (inherits(l_mat, "try-error")) {
          # (nearly) singular: add a small ridge
          l_mat <- t(chol(res_cov + diag(0.001 * diag(cov_b)[nox_idx],
                                         nrow = length(ov_nox))))
        }
        pairs <- which(lower.tri(res_cov, diag = TRUE), arr.ind = TRUE)
        add_rows(lv_names[pairs[, 2L]], "=~", ov_nox[pairs[, 1L]], b, g, l,
                 free1 = 1L, exo1 = 0L, ustart1 = l_mat[pairs])
        add_rows(lv_names, "~~", lv_names, b, g, l,
                 free1 = 0L, exo1 = 0L, ustart1 = 1)
      } else if (length(ov_nox) > 1L) {
        add_rows(ov_nox[pairs[, 2L]], "~~", ov_nox[pairs[, 1L]], b, g, l,
                 free1 = 1L, exo1 = 0L, ustart1 = res_cov[pairs])
      }

      # 3. free slopes of all y's on all (fixed) x's, plus the fixed
      # covariances among the exogenous variables
      for (i in seq_along(ov_x)) {
        add_rows(ov_nox, "~", rep(ov_x[i], length(ov_nox)), b, g, l,
                 free1 = 1L, exo1 = 0L, ustart1 = beta[i, ])
      }
      if (length(ov_x) > 1L) {
        tmp <- utils::combn(ov_x, 2L)
        add_rows(tmp[1L, ], "~~", tmp[2L, ], b, g, l,
                 free1 = 0L, exo1 = 1L,
                 ustart1 = cov_b[cbind(match(tmp[1L, ], ov_names),
                                       match(tmp[2L, ], ov_names))])
      }

      # 4. intercepts
      if (lavobject@Options$meanstructure) {
        if (l == 1L) {
          # within level: fixed intercepts, except for within-only
          # variables (the same convention as lavaanify)
          b2 <- (g - 1L) * nlevels + 2L
          within_only <- !ov_nox %in% lavpta$vnames$ov[[b2]]
          add_rows(ov_nox, "~1", rep("", length(ov_nox)), b, g, l,
                   free1 = ifelse(within_only, 1L, 0L), exo1 = 0L,
                   ustart1 = int)
        } else {
          add_rows(ov_nox, "~1", rep("", length(ov_nox)), b, g, l,
                   free1 = 1L, exo1 = 0L, ustart1 = int)
        }
        if (length(ov_x) > 0L) {
          add_rows(ov_x, "~1", rep("", length(ov_x)), b, g, l,
                   free1 = 0L, exo1 = 1L, ustart1 = mean_b[x_idx])
        }
        if (cholesky) {
          add_rows(lv_names, "~1", rep("", length(lv_names)), b, g, l,
                   free1 = 0L, exo1 = 0L, ustart1 = 0)
        }
      }
    } # levels
  } # groups

  data.frame(
    lhs = lhs, op = op, rhs = rhs,
    user = rep(1L, length(lhs)),
    block = block, group = group, level = level,
    free = free, ustart = ustart, exo = exo,
    stringsAsFactors = FALSE
  )
}

# only the sum of the means of both levels is identified for the variables that
# are part of both levels: use the within-level means of the reference model (or
# zero), so that they are compatible with the intercepts of that model (the
# within-level means are not zero if there is a covariate with a nonzero mean)
lav_fit_by_level_means <- function(mean = NULL, reference = NULL,
                                   ov_names = list()) {
  for (b in seq(1L, length(mean), by = 2L)) {
    both <- intersect(ov_names[[b]], ov_names[[b + 1L]])
    idx1 <- match(both, ov_names[[b]])
    idx2 <- match(both, ov_names[[b + 1L]])
    total <- mean[[b]][idx1] + mean[[b + 1L]][idx2]
    within <- if (is.null(reference)) 0 else reference[[b]][idx1]
    mean[[b]][idx1] <- within
    mean[[b + 1L]][idx2] <- total - within
  }
  mean
}

# construct the parameter table for a partially saturated model:
# - the rows of the target level (level_keep) are taken from the user model
#   (or from the independence model, if independent = TRUE), while
# - the other level(s) are saturated
#
# returns NULL if the model contains constraints involving parameters from
# different levels (in that case, the misfit cannot be attributed to a
# single level)
#
# start: where the starting values for the target level come from: the original
#   model (NULL), a fitted partially saturated model for the same level, or
#   "default"
# moments, cholesky: see lav_fit_by_level_sat_rows()
lav_pt_partial_saturation <- function(lavobject, level_keep = 1L,
                                      independent = FALSE,
                                      start = NULL,
                                      moments = NULL,
                                      cholesky = FALSE) {
  stopifnot(inherits(lavobject, "lavaan"))
  pt_user <- as.data.frame(lavobject@ParTable, stringsAsFactors = FALSE)

  # rows for the target level
  if (independent) {
    pt_keep <- as.data.frame(
      lav_pt_independence(lavobject = lavobject),
      stringsAsFactors = FALSE
    )
  } else {
    pt_keep <- pt_user
    # use the fitted values as starting values
    if (!is.null(pt_keep$est) && !identical(start, "default")) {
      pt_keep$ustart <- pt_keep$est
    }
  }

  # saturated rows for the other level(s); note: exogenous (fixed.x)
  # covariates remain exogenous (see lav_fit_by_level_sat_rows)
  if (is.null(moments)) {
    moments <- if (isS4(start)) start@implied else lavobject@h1$implied
  }
  reference <- if (isS4(start)) start
  if (is.null(start) && !independent) {
    reference <- lavobject
  }
  moments$mean <- lav_fit_by_level_means(
    mean = moments$mean,
    reference = if (!is.null(reference)) reference@implied$mean,
    ov_names = lavobject@pta$vnames$ov
  )
  pt_sat <- lav_fit_by_level_sat_rows(lavobject,
    level_keep = level_keep, moments = moments, cholesky = cholesky
  )

  # the columns we retain in the new parameter table
  core <- c(
    "lhs", "op", "rhs", "user", "block", "group", "level",
    "free", "ustart", "exo", "label", "plabel"
  )
  chr_core <- c("lhs", "op", "rhs", "label", "plabel")
  for (cc in core) {
    if (is.null(pt_keep[[cc]])) {
      if (cc == "group") {
        # single group: all (block > 0) rows belong to group 1
        pt_keep$group <- ifelse(pt_keep$block > 0L, 1L, 0L)
      } else {
        pt_keep[[cc]] <- if (cc %in% chr_core) "" else 0L
      }
    }
    if (is.null(pt_sat[[cc]])) {
      if (cc == "group") {
        pt_sat$group <- ifelse(pt_sat$block > 0L, 1L, 0L)
      } else {
        pt_sat[[cc]] <- if (cc %in% chr_core) "" else 0L
      }
    }
  }

  # bounds: the parameters of the target level keep their (user-specified
  # or automatic) bounds, so that the partially saturated model imposes
  # the same restrictions on this level as the fitted model; the saturated
  # (and independence) rows are not bounded
  if (!is.null(pt_user$lower) || !is.null(pt_user$upper)) {
    if (independent || is.null(pt_keep$lower)) {
      pt_keep$lower <- rep(-Inf, nrow(pt_keep))
    }
    if (independent || is.null(pt_keep$upper)) {
      pt_keep$upper <- rep(+Inf, nrow(pt_keep))
    }
    pt_sat$lower <- rep(-Inf, nrow(pt_sat))
    pt_sat$upper <- rep(+Inf, nrow(pt_sat))
    core <- c(core, "lower", "upper")
  }

  # the user parameter table may use labels in the group and level
  # columns (e.g., "g1", "within"), while the generated saturated and
  # independence partables use integer indices; map the indices to the
  # user values, so the combined partable is consistent
  group_values <- lav_pt_group_values(pt_user)
  level_values <- lav_pt_level_values(pt_user)
  level_keep_val <- level_values[level_keep]
  pt_sat$group <- group_values[pt_sat$group]
  pt_sat$level <- level_values[pt_sat$level]
  if (independent) {
    pt_keep$group <- group_values[pt_keep$group]
    pt_keep$level <- level_values[pt_keep$level]
  }

  con_ops <- c("==", "<", ">", ":=", "=p=")
  keep_rows <- pt_keep[pt_keep$level %in% level_keep_val &
                       !pt_keep$op %in% con_ops, core, drop = FALSE]
  sat_rows <- pt_sat[!pt_sat$level %in% level_keep_val, core, drop = FALSE]
  if (isS4(start)) {
    # (the rows of the target level are in the same order)
    start_idx <- which(start@ParTable$level %in% level_keep_val &
                       !start@ParTable$op %in% con_ops)
    keep_rows$ustart <- start@ParTable$est[start_idx]
  }

  # handle constraint/definition rows of the user model (they carry
  # level = 0): keep them if they only involve parameters of the target
  # level; silently drop them if they only involve parameters of the
  # other level(s); if they mix both, level-specific fit is not defined
  con_rows <- NULL
  if (!independent) {
    mod_flag <- !pt_user$op %in% con_ops
    keep_flag <- mod_flag & pt_user$level %in% level_keep_val
    drop_flag <- mod_flag & !pt_user$level %in% level_keep_val

    # under ceq.simple = TRUE, simple equality constraints are stored as
    # shared positive free ids without '==' rows; reject if a free
    # parameter is shared across levels
    keep_free <- pt_user$free[keep_flag & pt_user$free > 0L]
    drop_free <- pt_user$free[drop_flag & pt_user$free > 0L]
    if (any(keep_free %in% drop_free)) {
      return(NULL)
    }

    con_idx <- which(pt_user$op %in% con_ops)
    if (length(con_idx) > 0L) {
      lab_all <- character(0L)
      if (!is.null(pt_user$plabel)) {
        lab_all <- pt_user$plabel
      } else {
        lab_all <- rep("", nrow(pt_user))
      }
      lab_user <- pt_user$label
      if (is.null(lab_user)) {
        lab_user <- rep("", nrow(pt_user))
      }
      keep_syms <- c(lab_all[keep_flag], lab_user[keep_flag])
      drop_syms <- c(lab_all[drop_flag], lab_user[drop_flag])
      keep_syms <- keep_syms[nchar(keep_syms) > 0L]
      drop_syms <- drop_syms[nchar(drop_syms) > 0L]
      # a label may be attached to parameters at both levels (implying a
      # cross-level equality constraint)
      if (any(keep_syms %in% drop_syms)) {
        return(NULL)
      }

      keep_con <- logical(length(con_idx))
      for (ii in seq_along(con_idx)) {
        i <- con_idx[ii]
        refs <- character(0L)
        for (txt in c(pt_user$lhs[i], pt_user$rhs[i])) {
          if (nchar(txt) > 0L && is.na(suppressWarnings(as.numeric(txt)))) {
            refs <- c(refs, all.vars(parse(
              text = txt,
              keep.source = FALSE
            )))
          }
        }
        in_keep <- refs %in% keep_syms
        in_drop <- refs %in% drop_syms
        if (pt_user$op[i] == ":=") {
          if (length(refs) > 0L && all(in_keep)) {
            keep_con[ii] <- TRUE
            # the defined parameter becomes available for later rows
            keep_syms <- c(keep_syms, pt_user$lhs[i])
          } else {
            drop_syms <- c(drop_syms, pt_user$lhs[i])
          }
        } else {
          if (any(in_keep) && any(in_drop)) {
            # cross-level constraint
            return(NULL)
          }
          if (any(in_keep) && !any(in_drop)) {
            keep_con[ii] <- TRUE
          }
        }
      }
      if (any(keep_con)) {
        # pt_keep == pt_user here (independent = FALSE), but with all
        # core columns present
        con_rows <- pt_keep[con_idx[keep_con], core, drop = FALSE]
      }
    }
  }

  # give saturated rows distinct temporary free ids so they cannot
  # collide with keep_rows (which may share ids under ceq.simple = TRUE)
  sat_free_idx <- which(sat_rows$free > 0L)
  free_offset <- max(0L, keep_rows$free, na.rm = TRUE)
  sat_rows$free[sat_free_idx] <- free_offset + seq_along(sat_free_idx)

  # combine, per block; constraint rows at the end
  pt_new <- rbind(keep_rows, sat_rows)
  pt_new <- pt_new[order(pt_new$block), , drop = FALSE]
  if (!is.null(con_rows)) {
    pt_new <- rbind(pt_new, con_rows)
  }

  # renumber the free parameters, preserving shared ids (simple equality
  # constraints under ceq.simple = TRUE)
  idx_free <- which(pt_new$free > 0L)
  free_old <- pt_new$free[idx_free]
  pt_new$free <- 0L
  pt_new$free[idx_free] <- match(free_old, unique(free_old))
  pt_new$id <- seq_len(nrow(pt_new))
  rownames(pt_new) <- NULL

  pt_new <- as.list(pt_new)
  # the sample statistics are re-used: keep the order of the variables, which
  # may depend on the regressions at the other level (that is now saturated)
  attr(pt_new, "ovda") <- lavobject@pta$vnames$ov
  pt_new
}

# fit the partially saturated models (one per level), together with their
# level-specific baseline models; returns a (possibly empty) named list
# with one fitted lavaan object per level; each object's @baseline slot
# contains the level-specific baseline, so that (for example) CFI/TLI are
# automatically computed with respect to the correct baseline model
lav_object_fit_by_level <- function(object) {
  out <- list()
  lavdata <- object@Data
  if (lavdata@nlevels < 2L) {
    return(out)
  }
  lavoptions <- object@Options

  # we need a converged fit and a test statistic
  if (!lavoptions$do.fit || !object@optim$converged ||
      object@optim$npar == 0L) {
    return(out)
  }
  if (length(lavoptions$test) == 1L && lavoptions$test == "none") {
    return(out)
  }
  if (length(object@h1) == 0L) {
    return(out)
  }
  # not (yet) for random slopes or efa blocks
  if (!is.null(object@ParTable$rv) &&
      any(nchar(object@ParTable$rv) > 0L)) {
    return(out)
  }
  if (!is.null(object@ParTable$efa) &&
      any(nchar(object@ParTable$efa) > 0L)) {
    return(out)
  }
  # not (yet) for categorical, conditional.x, correlation structures,
  # or free group weights
  if (object@Model@categorical || lavoptions$conditional.x ||
      object@Model@correlation || lavoptions$group.w.free) {
    return(out)
  }

  # options for the auxiliary fits
  lavoptions$se <- "none"
  lavoptions$h1 <- FALSE # already provided by sloth1
  lavoptions$baseline <- FALSE # we construct our own baselines
  lavoptions$fit.by.level <- FALSE # no recursion
  lavoptions$loglik <- TRUE
  lavoptions$implied <- TRUE
  lavoptions$check.start <- FALSE
  lavoptions$check.gradient <- FALSE
  lavoptions$check.post <- FALSE
  lavoptions$check.vcov <- FALSE
  lavoptions$bounds <- "none"
  lavoptions$optim.bounds <- list()
  lavoptions$start <- "default" # the ustart values are already good
  lavoptions$rstarts <- 0L
  lavoptions$do.fit <- TRUE
  # the test statistics are only needed for the final solutions (and they can
  # take much more time than the estimation), see add_test()
  lavoptions$test <- "none"
  if (lavoptions$optim.method != "noniter") {
    lavoptions$optim.method <- "nlminb"
  }

  level_names <- c("within", "between")

  # fit an auxiliary model
  fit_aux <- function(pt, lavoptions) {
    fit <- try(
      suppressWarnings(lavaan(pt,
        slot_options      = lavoptions,
        slot_sample_stats = object@SampleStats,
        slot_data         = lavdata,
        slot_cache        = object@Cache,
        sloth1            = object@h1
      )),
      silent = TRUE
    )
    if (inherits(fit, "try-error") || !fit@optim$converged) NULL else fit
  }
  fx <- function(fit) sum(fit@optim$fx)

  # add the test statistics of the original model to an auxiliary fit
  add_test <- function(fit) {
    if (is.null(fit)) {
      return(NULL)
    }
    fit@Options$test <- object@Options$test
    test <- try(suppressWarnings(lav_model_test(lavobject = fit)),
                silent = TRUE)
    if (inherits(test, "try-error")) {
      return(NULL)
    }
    fit@test <- test
    fit
  }

  # the smallest eigenvalue of the correlation matrices of a level
  min_eigen <- function(fit, l) {
    b <- which((seq_along(fit@implied$cov) - 1L) %% lavdata@nlevels + 1L == l)
    min(vapply(fit@implied$cov[b], function(s) {
      if (NROW(s) == 0L) {
        return(1)
      }
      d <- diag(s)
      if (anyNA(s) || any(d <= 0)) {
        return(-1)
      }
      min(eigen(s / sqrt(outer(d, d)), symmetric = TRUE,
                only.values = TRUE)$values)
    }, numeric(1L)))
  }

  # 1. first with nlminb (fast if all goes well); if that fails, and the EM
  #    optimizer can handle this model, try again with EM: the EM iterations
  #    never leave the admissible region
  # 2. the h1 covariance matrices are positive (semi)definite. If the
  #    covariance matrix of the saturated level is not (or if it is nearly
  #    singular), use the cholesky parameterization; the best solution is
  #    expressed again in the usual parameters
  em_ok <- (lavoptions$optim.method == "nlminb" &&
            lavdata@ngroups == 1L && lavdata@nlevels == 2L &&
            object@Model@estimator == "ML")
  ml_flag <- object@Model@estimator == "ML" &&
    lavoptions$optim.method == "nlminb"
  # no need to try (much) harder if there is a fallback
  options_once <- lavoptions
  options_once$optim.attempts <- 1L
  options_none <- lavoptions
  options_none$optim.method <- "none"

  fit_level <- function(l, independent = FALSE) {
    l_sat <- 3L - l
    make_pt <- function(...) {
      lav_pt_partial_saturation(object, level_keep = l,
                                independent = independent, ...)
    }
    # the optimizer can not start from a solution where the covariance matrix
    # of the target level is not positive definite (eg a negative residual
    # variance)
    start_of <- function(fit) {
      if (is.null(fit) || min_eigen(fit, l) < 1e-08) "default" else fit
    }
    start0 <- if (is.character(start_of(object))) "default" else NULL
    pt <- make_pt(start = start0)
    em_ok_pt <- em_ok && !any(pt$op %in% c("==", "<", ">"))
    fit1 <- fit_aux(pt, if (em_ok_pt && independent) {
      options_once
    } else {
      lavoptions
    })
    start1 <- fit1
    if (is.null(fit1) && em_ok_pt) {
      options_em <- lavoptions
      options_em$optim.method <- "em"
      if (independent) {
        # only used for starting values: a loose stopping rule
        options_em$em.args$fx_tol <- 1e-02
        options_em$em.args$nlminb_handoff <- FALSE
      }
      fit1 <- start1 <- fit_aux(pt, options_em)
      if (independent && !is.null(start1)) {
        fit1 <- fit_aux(make_pt(start = start_of(start1)), options_once)
      }
    }
    if (!ml_flag) {
      return(fit1)
    }
    # the target level is saturated too
    h1_logl <- object@h1$logl$loglik
    if (!is.null(fit1) && length(h1_logl) == 1L && is.finite(h1_logl) &&
        abs(fit1@loglik$loglik - h1_logl) < 1e-06 * abs(h1_logl) &&
        lav_pt_df(fit1@ParTable) == 0L) {
      return(fit1)
    }

    # the original model is nested within the partially saturated model
    fx_max <- if (independent) Inf else fx(object) + 1e-06
    if (!is.null(fit1) && min_eigen(fit1, l_sat) > 1e-04 &&
        fx(fit1) < fx_max) {
      return(fit1)
    }

    # the cholesky parameterization
    pt <- make_pt(start = start_of(start1), moments = object@h1$implied,
                  cholesky = TRUE)
    fits <- list(fit_aux(pt, if (independent) options_once else lavoptions))
    if (independent && is.null(fits[[1L]])) {
      # a variance of the target level is zero in the solution (with missing
      # data, the likelihood does not exist for negative variances)
      var_idx <- which(pt$op == "~~" & pt$lhs == pt$rhs & pt$free > 0L &
                       (pt$block - 1L) %% lavdata@nlevels + 1L == l)
      pt$lower <- rep(-Inf, length(pt$lhs))
      pt$lower[var_idx] <- 0
      fits <- list(fit_aux(pt, lavoptions))
    }
    if (!independent && is.null(start0) && min_eigen(object, l_sat) > 0) {
      # start from the solution of the original model
      fits <- c(fits, fit_aux(make_pt(moments = object@implied,
                                      cholesky = TRUE), lavoptions))
    }
    fits <- fits[!vapply(fits, is.null, logical(1L))]
    fits <- fits[vapply(fits, fx, numeric(1L)) < fx_max]
    if (length(fits) == 0L) {
      # the covariance matrix of this level is not positive definite in the
      # original model either, or this is not the maximum
      return(if (!is.null(fit1) && fx(fit1) < fx_max) fit1)
    }
    fit2 <- fits[[which.min(vapply(fits, fx, numeric(1L)))]]
    fit3 <- fit_aux(make_pt(start = fit2), options_none)
    if (is.null(fit3) || abs(fx(fit3) - fx(fit2)) > 1e-08) fit2 else fit3
  }

  for (l in seq_len(lavdata@nlevels)) {
    # partially saturated model for this level
    pt_ps <- lav_pt_partial_saturation(object,
      level_keep = l,
      independent = FALSE
    )
    if (is.null(pt_ps)) {
      # no message here (constraints across levels are very common); the
      # reason is reported if level-specific fit measures are explicitly
      # requested, see lav_fit_by_level_get()
      return(structure(list(), reason = "constraints_across_levels"))
    }
    fit_ps <- add_test(fit_level(l))
    if (is.null(fit_ps)) {
      lav_msg_warn(gettextf(
        "estimation of the partially saturated model for the %s level
         failed.", level_names[l]))
      next
    }

    # level-specific baseline model
    fit_bl <- add_test(fit_level(l, independent = TRUE))
    if (is.null(fit_bl)) {
      lav_msg_warn(gettextf(
        "estimation of the level-specific baseline model for the %s level
         failed.", level_names[l]))
      # (without this list, the baseline model for both levels is used)
      fit_ps@baseline <- list(test = lapply(fit_ps@test, function(x) {
        x[c("stat", "df", "pvalue")] <- as.numeric(NA)
        x
      }))
    } else {
      fit_ps@baseline <- list(
        partable = fit_bl@ParTable,
        test = fit_bl@test
      )
    }

    # strip the slots that are shared with (and identical to) the
    # original object: the raw data can be huge, and storing two extra
    # copies would blow up the size of the fitted object; they are
    # re-injected by lav_fit_by_level_rehydrate() before use
    fit_ps@Data <- new("lavData")
    fit_ps@SampleStats <- new("lavSampleStats")
    fit_ps@Cache <- list()
    fit_ps@h1 <- list()

    out[[level_names[l]]] <- fit_ps
  }

  out
}


# number of independent observations for the level-specific RMSEA at the
# between level of a multilevel model (Ryu & West, 2009): J, the number of
# clusters. The within level keeps the default N (i.e. returns NULL).
lav_fit_by_level_rmsea_n <- function(object, target) {
  if (target != "between") {
    return(NULL)
  }
  nclusters <- 0L
  for (g in 1:object@SampleStats@ngroups) {
    nclusters <- nclusters + object@Data@Lp[[g]]$nclusters[[2]]
  }
  nclusters
}

# re-inject the (stripped) slots that a stored partially saturated fit
# shares with the original object; the result is identical to the fit
# as it came out of lavaan(), because these slots were passed along
# unmodified (slot_data/slot_sample_stats/slot_cache/sloth1) when the
# partially saturated model was fitted
lav_fit_by_level_rehydrate <- function(fit_l, object) {
  fit_l@Data <- object@Data
  fit_l@SampleStats <- object@SampleStats
  fit_l@Cache <- object@Cache
  fit_l@h1 <- object@h1
  fit_l
}

# resolve a user-specified 'level' argument (1/2, "within"/"between", or
# the level label used in the model syntax) to "within" or "between"
lav_fit_by_level_target <- function(object, level = NULL) {
  if (object@Data@nlevels < 2L) {
    lav_msg_stop(gettext(
      "level-specific fit measures are only available for multilevel
       models."))
  }

  level_names <- c("within", "between")
  target <- NULL
  if (is.numeric(level) && length(level) == 1L &&
      level %in% seq_len(object@Data@nlevels)) {
    target <- level_names[as.integer(level)]
  } else if (is.character(level) && length(level) == 1L) {
    idx <- pmatch(tolower(level), level_names)
    if (is.na(idx)) {
      # perhaps the label of a level, as used in the model syntax
      idx <- pmatch(tolower(level), tolower(object@Data@level.label))
    }
    if (!is.na(idx)) {
      target <- level_names[idx]
    }
  }
  if (is.null(target)) {
    lav_msg_stop(gettextf(
      "level must be a single level number (1 or 2) or level name
       (%s).", lav_msg_view(c(level_names, object@Data@level.label),
                            log_sep = "or")))
  }

  target
}

# retrieve the partially saturated fit for a given level, computing it
# on the fly if it was not stored (e.g., fit.by.level = FALSE)
lav_fit_by_level_get <- function(object, level = NULL) {
  target <- lav_fit_by_level_target(object, level = level)

  fbl <- object@internal$fit.by.level
  if (is.null(fbl) || length(fbl) == 0L) {
    # not stored: compute on the fly
    fbl <- lav_object_fit_by_level(object)
  }
  fit_l <- NULL
  if (length(fbl) > 0L) {
    fit_l <- fbl[[target]]
  }
  if (is.null(fit_l)) {
    if (identical(attr(fbl, "reason"), "constraints_across_levels")) {
      lav_msg_stop(gettext(
        "level-specific fit measures are not available: the model contains
         (equality) constraints involving parameters from different
         levels."))
    }
    lav_msg_stop(gettextf(
      "no partially saturated model is available for the %s level.",
      target))
  }

  lav_fit_by_level_rehydrate(fit_l, object)
}

# build a small (measures x levels) matrix with level-specific fit
# measures, based on the STORED partially saturated fits (no on-the-fly
# computation); returns NULL if they are not available
# (used by summary(fit, fit.measures = TRUE))
lav_fit_by_level_fm <- function(object) {
  fbl <- object@internal$fit.by.level
  if (is.null(fbl) || length(fbl) == 0L) {
    return(NULL)
  }

  # scaled test statistics available?
  scaled <- any(!sapply(
    lapply(object@test, "[[", "scaling.factor"),
    is.null
  ))

  measures <- c("chisq", "df", "pvalue")
  if (scaled) {
    measures <- c(measures, "chisq.scaled", "df.scaled", "pvalue.scaled")
  }
  measures <- c(measures, "cfi", "tli", "rmsea")
  if (scaled) {
    measures <- c(measures, "cfi.robust", "tli.robust", "rmsea.robust")
  }

  level_names <- c("within", "between")
  srmr_names <- c("srmr_within", "srmr_between")
  res <- matrix(NA_real_,
    nrow = length(measures) + 1L,
    ncol = length(level_names)
  )
  rownames(res) <- c(measures, "srmr")
  colnames(res) <- level_names

  for (i in seq_along(level_names)) {
    fit_l <- fbl[[level_names[i]]]
    if (is.null(fit_l)) {
      next
    }
    fit_l <- lav_fit_by_level_rehydrate(fit_l, object)
    fm <- try(
      lav_fit(
        object = fit_l,
        fit_measures = list(fit.measures = c(measures, srmr_names[i])),
        output = "vector",
        rmsea_n = lav_fit_by_level_rmsea_n(object, level_names[i])
      ),
      silent = TRUE
    )
    if (inherits(fm, "try-error")) {
      next
    }
    idx <- match(c(measures, srmr_names[i]), names(fm))
    res[, i] <- unname(fm[idx])
  }

  # drop all-NA robust rows (e.g., when a baseline model failed)
  class(res) <- c("lavaan.matrix", "matrix", "array")
  res
}

# print the (measures x levels) matrix produced by lav_fit_by_level_fm()
# the layout mirrors lav_fitmeasures_print(): the Within column lines up
# with the regular (single/standard) column, and the Between column lines
# up with the second column that is used when a scaled test statistic is
# requested
lav_fit_by_level_print <- function(x, nd = 3L) {
  if (is.null(x) || !is.matrix(x) || nrow(x) == 0L) {
    return(invisible(x))
  }

  labels <- c(
    chisq          = gettext("Test statistic"),
    df             = gettext("Degrees of freedom"),
    pvalue         = gettext("P-value"),
    chisq.scaled   = gettext("Test statistic (scaled)"),
    df.scaled      = gettext("Degrees of freedom (scaled)"),
    pvalue.scaled  = gettext("P-value (scaled)"),
    cfi            = gettext("Comparative Fit Index (CFI)"),
    tli            = gettext("Tucker-Lewis Index (TLI)"),
    cfi.robust     = gettext("Robust Comparative Fit Index (CFI)"),
    tli.robust     = gettext("Robust Tucker-Lewis Index (TLI)"),
    rmsea          = gettext("RMSEA"),
    rmsea.robust   = gettext("Robust RMSEA"),
    srmr           = gettext("SRMR")
  )

  num_format <- paste("%", max(8L, nd + 5L), ".", nd, "f", sep = "")

  cat("\n")
  cat(gettext("Level-specific Fit Measures (other level saturated):"),
      "\n\n", sep = "")

  # container three columns (same layout as lav_fitmeasures_print)
  c1 <- ""
  c2 <- gettext("Within")
  c3 <- gettext("Between")

  fmt1 <- function(val, m) {
    if (is.na(val)) {
      return("NA")
    }
    if (m %in% c("df", "df.scaled") && val %% 1 == 0) {
      return(as.character(as.integer(val)))
    }
    sprintf(num_format, val)
  }

  for (r in seq_len(nrow(x))) {
    m <- rownames(x)[r]
    label <- labels[m]
    if (is.na(label)) {
      label <- m
    }
    c1 <- c(c1, label)
    c2 <- c(c2, fmt1(x[r, 1L], m))
    c3 <- c(c3, fmt1(x[r, 2L], m))
  }

  # format c1/c2/c3 (identical widths as lav_fitmeasures_print)
  c1 <- format(c1, width = 35L)
  c2 <- format(c2, width = 16L + max(0, (nd - 3L)) * 4L, justify = "right")
  c3 <- format(c3, width = 8L + nd, justify = "right")

  # create character matrix
  m <- cbind(c1, c2, c3, deparse.level = 0)
  colnames(m) <- rep("", ncol(m))
  rownames(m) <- rep(" ", nrow(m))

  # print
  write.table(m, row.names = TRUE, col.names = FALSE, quote = FALSE)

  invisible(x)
}
