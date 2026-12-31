# local SAM: the means of the latent variables
#
# In a measurement block, the mean of a latent variable is usually not
# identified, and it is fixed to zero (or to another value). This is only a
# choice of the origin: the same measurement model is obtained if a constant is
# added to the latent variable, and the intercepts of its indicators are
# adapted. The origin of step 1 is not the origin of the full model. For
# example, in the full model with f ~ x and f ~ 0*1, the mean of f is the slope
# times the mean of x, but it is zero in step 1.
#
# If 's' is what must be added to the latent variables of step 1 to obtain the
# latent variables of the full model:
#
#   alpha (full model) = alpha (step 1 origin) + (I - B) s
#   nu    (full model) = nu    (step 1) - Lambda s
#   tau   (full model) = tau   (step 1) + Lambda s
#
# The elements of s are free if the measurement model does not change; they are
# zero if the measurement model identifies the latent mean (eg an indicator with
# a fixed intercept), and equal in all the groups if the intercepts of the
# indicators are equal.
#
# An ordered outcome (an ordered variable in the structural part that is not an
# indicator) is treated in the same way: the origin of its latent response is
# arbitrary, and it is its own (and only) indicator.

# for every block: the (effective) factor loadings of the latent variables of
# the structural part (lambda), and the regression coefficients of the
# structural part (beta)
#
# est: a value for every row of the parameter table of the joint model
lav_sam_int_mm <- function(fit = NULL, est = NULL) {
  lavmodel <- fit@Model
  pt_1 <- fit@ParTable
  x <- est[pt_1$free > 0L & !duplicated(pt_1$free)]
  x[!is.finite(x)] <- 0 # (the structural part, if only step 1 is available)
  glist <- lav_model_x2glist(lavmodel, x = x, set_delta = FALSE)
  mm_idx <- lav_model_group_mm_indices(lavmodel@nmat)
  lapply(seq_len(lavmodel@nblocks), function(b) {
    mm <- mm_idx[[b]]
    mlist <- glist[mm]
    lambda <- mlist$lambda
    dimnames(lambda) <- lavmodel@dimNames[[mm[names(mlist) == "lambda"]]]
    lv_names <- colnames(lambda)
    beta <- matrix(0, length(lv_names), length(lv_names))
    if (!is.null(mlist$beta)) {
      beta[] <- mlist$beta
    }
    beta[!is.finite(beta)] <- 0
    dimnames(beta) <- list(lv_names, lv_names)
    # higher-order factors: the lower-order factors are not part of the
    # structural model
    lv_ind <- lv_names %in% fit@pta$vnames$lv.ind[[b]]
    if (any(lv_ind)) {
      load <- beta
      load[!lv_ind, ] <- 0
      lambda <- lambda %*% solve(diag(nrow(load)) - load)
      lambda <- lambda[, !lv_ind, drop = FALSE]
      beta <- beta[!lv_ind, !lv_ind, drop = FALSE]
    }
    list(lambda = lambda, beta = beta)
  })
}

# the linear equations for s, and for the changes of the intercepts and
# thresholds of the indicators (delta), that leave the measurement model as it
# is: coef %*% c(s, delta) = 0
#
# lv_names: per block, the latent variables with an element in s
# returns NULL if there are no such latent variables
lav_sam_int_equations <- function(fit = NULL, mm = NULL, lv_names = NULL,
                                  con_jac = NULL) {
  pt_1 <- fit@ParTable
  block_values <- lav_pt_block_values(pt_1)
  pt_block <- match(pt_1$block, block_values)
  nlevels <- fit@pta$nlevels
  s_block <- rep(seq_along(lv_names), lengths(lv_names))
  s_name <- unlist(lv_names)
  if (length(s_name) == 0L) {
    return(NULL)
  }

  rows <- list()
  loc_idx <- integer(0L)
  for (g in seq_len(fit@pta$ngroups)) {
    # two levels: an indicator on both levels has a single intercept
    blocks <- (g - 1L) * nlevels + seq_len(nlevels)
    s_idx <- which(s_block %in% blocks)
    ov_names <- unique(unlist(lapply(blocks, function(b) {
      nm <- s_name[s_idx[s_block[s_idx] == b]]
      load <- mm[[b]]$lambda[, nm, drop = FALSE]
      # (not the observed variables of the structural part)
      setdiff(rownames(load)[rowSums(load != 0) > 0],
              setdiff(colnames(mm[[b]]$lambda), nm))
    })))
    for (ov in ov_names) {
      load <- numeric(length(s_name))
      for (j in s_idx) {
        lambda <- mm[[s_block[j]]]$lambda
        if (ov %in% rownames(lambda)) {
          load[j] <- lambda[ov, s_name[j]]
        }
      }
      ov_idx <- which(pt_1$lhs == ov & pt_block %in% blocks &
                      pt_1$free > 0L)
      nu_idx <- ov_idx[pt_1$op[ov_idx] == "~1"]
      if (ov %in% s_name) { # an ordered outcome
        nu_idx <- integer(0L)
      }
      # (the thresholds of the within level are fixed to zero)
      th_idx <- which(pt_1$lhs == ov & pt_block == max(blocks) &
                      pt_1$op == "|")
      loc_idx <- c(loc_idx, nu_idx, th_idx[pt_1$free[th_idx] > 0L])
      if (length(th_idx) == 0L) {
        rows <- c(rows, list(list(load = load, plus = nu_idx,
                                  minus = integer(0L))))
      } else {
        rows <- c(rows, lapply(th_idx, function(i) {
          list(load = load, plus = nu_idx, minus = i[pt_1$free[i] > 0L])
        }))
      }
    }
  }

  # one column per free parameter
  free <- unique(pt_1$free[loc_idx])
  coef <- matrix(0, length(rows), length(s_name) + length(free))
  for (i in seq_along(rows)) {
    coef[i, seq_along(s_name)] <- rows[[i]]$load
    plus <- length(s_name) + match(pt_1$free[rows[[i]]$plus], free)
    minus <- length(s_name) + match(pt_1$free[rows[[i]]$minus], free)
    coef[i, plus] <- 1
    coef[i, minus] <- -1
  }
  # equality constraints
  if (NROW(con_jac) > 0L) {
    con <- con_jac[, free, drop = FALSE]
    con <- con[rowSums(con != 0) > 0, , drop = FALSE]
    coef <- rbind(coef, cbind(matrix(0, nrow(con), length(s_name)), con))
  }

  list(coef = coef, free = free, s_block = s_block, s_name = s_name)
}

# the jacobian of the (explicit) equality constraints; the columns are the free
# parameters
lav_sam_int_con_jac <- function(fit = NULL, est = NULL) {
  pt_1 <- fit@ParTable
  if (!any(pt_1$op == "==") || fit@Model@ceq.simple.only) {
    return(NULL)
  }
  x <- est[pt_1$free > 0L & !duplicated(pt_1$free)]
  x[!is.finite(x)] <- 0
  jac <- lav_func_jacobian_simple(fit@Model@ceq.function, x = x)
  jac[!is.finite(jac)] <- 0
  jac
}

# the latent variables for which the origin is arbitrary: a list per block with
# a named vector; latent variables with the same number have the same shift 's'
# (the same latent variable in several groups), zero: the measurement model
# identifies the mean
lav_sam_int_class <- function(fit = NULL, step1 = NULL) {
  lavpta <- fit@pta
  est <- step1$PT$est
  lv_names <- lapply(seq_len(lavpta$nblocks), function(b) {
    setdiff(lavpta$vnames$lv.regular[[b]],
            c(lavpta$vnames$lv.ind[[b]], lavpta$vnames$lv.composite[[b]],
              lavpta$vnames$lv.interaction[[b]]))
  })
  y_names <- lav_sam_outcome_names(fit)
  lv_names <- lapply(seq_along(lv_names), function(b) {
    c(lv_names[[b]], intersect(y_names, lavpta$vnames$ov[[b]]))
  })
  out <- lapply(lv_names, function(nm) {
    structure(integer(length(nm)), names = nm)
  })
  # split treatment of higher-order factors: the means of the lower-order
  # factors are handled in lav_pt_subset_sm()
  if (isTRUE(step1$lv_split$flag)) {
    return(out)
  }
  eq <- lav_sam_int_equations(
    fit = fit, mm = lav_sam_int_mm(fit = fit, est = est), lv_names = lv_names,
    con_jac = lav_sam_int_con_jac(fit = fit, est = est)
  )
  if (is.null(eq)) {
    return(out)
  }

  # all the solutions (the scales of the variables may be very different)
  coef <- eq$coef / sqrt(rowSums(eq$coef^2))
  scale <- sqrt(colSums(coef^2))
  coef <- t(t(coef) / scale)
  tmp <- svd(coef, nu = 0L, nv = ncol(coef))
  rank <- sum(tmp$d > 1e-06 * tmp$d[1L])
  basis <- tmp$v[, seq_len(ncol(coef)) > rank, drop = FALSE] / scale
  basis <- basis[seq_along(eq$s_name), , drop = FALSE]
  size <- sqrt(rowSums(basis^2)) * scale[seq_along(eq$s_name)]
  class <- integer(length(eq$s_name))
  for (i in which(size > 1e-04)) {
    same <- which(class > 0L & eq$s_name == eq$s_name[i])
    same <- same[vapply(same, function(j) {
      max(abs(basis[i, ] - basis[j, ])) < 1e-04 * max(abs(basis[i, ]))
    }, logical(1L))]
    class[i] <- if (length(same) > 0L) class[same[1L]] else max(class) + 1L
  }
  # the shifts must not depend on each other (this can happen if some, but not
  # all, of the intercepts or loadings are equal in the groups)
  first <- which(class > 0L & !duplicated(class))
  if (length(first) > 0L) {
    rows <- basis[first, , drop = FALSE]
    rows <- rows / sqrt(rowSums(rows^2))
    if (qr(rows, tol = 1e-04)$rank < length(first)) {
      class[] <- 0L
    }
  }
  for (b in seq_along(out)) {
    out[[b]][] <- class[eq$s_block == b]
  }
  out
}

# for every class: the row (in the parameter table) of the intercept that
# defines the origin of step 1, the first one that is fixed
lav_sam_int_ref <- function(pt_1 = NULL, class = NULL) {
  pt_int <- which(pt_1$op == "~1" & pt_1$free == 0L)
  pt_block <- match(pt_1$block[pt_int], lav_pt_block_values(pt_1))
  pt_class <- vapply(seq_along(pt_int), function(i) {
    this <- class[[pt_block[i]]]
    lv <- pt_1$lhs[pt_int[i]]
    if (lv %in% names(this)) this[[lv]] else 0L
  }, integer(1L))
  pt_int[match(seq_len(max(0L, unlist(class))), pt_class)]
}

# the rows of the other fixed intercepts of latent variables with an arbitrary
# origin: these are restrictions
lav_sam_int_restricted <- function(pt_1 = NULL, class = NULL) {
  pt_block <- match(pt_1$block, lav_pt_block_values(pt_1))
  out <- setdiff(which(pt_1$op == "~1" & pt_1$free == 0L),
                 lav_sam_int_ref(pt_1 = pt_1, class = class))
  out[vapply(out, function(i) {
    this <- class[[pt_block[i]]]
    pt_1$lhs[i] %in% names(this)[this > 0L]
  }, logical(1L))]
}

# the latent variables (per block) with another origin in the full model than
# in step 1: their mean is a function of other variables, or it is restricted to
# a value that is not the one of step 1
#
# The estimated mean that defines the origin of step 1 is not always equal to
# its fixed value: if the intercepts (or thresholds) are equal in several
# groups, this only holds for ML and complete data. All the means are adapted
# then (not for PML: the influence of step 1 on the intercepts is not available,
# so there would be no standard errors)
lav_sam_int_shifted <- function(fit = NULL, step1 = NULL, class = NULL) {
  if (!is.null(step1$int.shifted)) { # see lav_sam_step2()
    return(step1$int.shifted)
  }
  pt_1 <- step1$PT
  out <- lav_sam_lv_mean_implied(fit = fit, pt_1 = pt_1,
                                 mm_fit = step1$MM.FIT)
  row <- lav_sam_int_restricted(pt_1 = pt_1, class = class)
  pt_block <- match(pt_1$block, lav_pt_block_values(pt_1))
  value <- vapply(row, function(i) class[[pt_block[i]]][[pt_1$lhs[i]]],
                  integer(1L))
  for (b in seq_along(out)) {
    out[[b]] <- union(out[[b]], names(class[[b]])[class[[b]] %in% value])
  }

  # the estimated means (if conditional.x = TRUE, EETA contains the intercepts;
  # the origin of categorical data is the mean for x = 0)
  eeta <- step1$EETA
  slopes <- attr(step1$VETA, "res.slopes")
  mean_x <- attr(step1$VETA, "mean.x")
  condx_flag <- any(vapply(step1$MM.FIT, function(x) x@Model@conditional.x,
                           logical(1L)))
  if (!is.null(slopes) && !is.null(mean_x) && !condx_flag) {
    eeta <- lapply(seq_along(eeta), function(b) {
      eeta[[b]] + slopes[[b]] %*% mean_x[[b]]
    })
  }
  n_class <- tabulate(unlist(class), nbins = max(0L, unlist(class)))
  ref_flag <- vapply(lav_sam_int_ref(pt_1 = pt_1, class = class), function(i) {
    b <- pt_block[i]
    # (not equal in several groups: nothing to adapt, all the estimates of
    #  step 1 remain the same)
    if (!is.na(i) && n_class[class[[b]][[pt_1$lhs[i]]]] < 2L) {
      return(FALSE)
    }
    j <- if (is.na(i)) NA else match(pt_1$lhs[i], step1$LV.NAMES[[b]])
    if (is.na(j) || is.null(eeta) || pt_1$lhs[i] %in% out[[b]]) {
      return(FALSE)
    }
    isTRUE(abs(eeta[[b]][j] - pt_1$ustart[i]) >
             1e-06 * sqrt(abs(step1$VETA[[b]][j, j])))
  }, logical(1L))
  if (any(ref_flag) && !identical(fit@Options$estimator.orig, "PML")) {
    out <- lapply(seq_along(out), function(b) {
      union(out[[b]], names(class[[b]])[class[[b]] > 0L])
    })
  }
  out
}

# the parameter table of step 1 with the intercepts of the latent variables with
# an arbitrary origin as if they were not in the model syntax
#
# to be used before lav_pt_subset_sm(), which frees these intercepts; the ones
# that are restrictions (not in lav_sam_int_ref()) are handled afterwards, in
# lav_sam_int_free(). An intercept in the syntax (user = 1) would also decide
# whether a latent variable is 'exogenous' in the structural part (its
# covariances with the covariates, conditional.x = TRUE)
lav_sam_int_default <- function(pt_1 = step1$PT, fit = NULL, step1 = NULL) {
  int_idx <- which(pt_1$op == "~1" & pt_1$user == 1L)
  if (!fit@Model@meanstructure || length(int_idx) == 0L) {
    return(pt_1)
  }
  class <- lav_sam_int_class(fit = fit, step1 = step1)
  pt_block <- match(pt_1$block, lav_pt_block_values(pt_1))
  int_idx <- int_idx[vapply(int_idx, function(i) {
    this <- class[[pt_block[i]]]
    pt_1$lhs[i] %in% names(this)[this > 0L]
  }, logical(1L))]
  pt_1$user[int_idx] <- 0L
  pt_1
}

# adapt the structural part (pts): the intercepts that are fixed, or that are
# part of a constraint, are the intercepts of the full model, not those in the
# origin of step 1
#
# the intercepts of lav_sam_int_ref() are free and define the shifts; the other
# fixed intercepts are restrictions:
# - of the same latent variable in another group (group.equal = "means", or
#   f ~ c(0, 0)*1, with equal intercepts of the indicators)
# - of an observed variable that depends on a latent variable
# they stay fixed, or if they depend on a shift, they are restricted by a
# constraint
#
# the constraints on intercepts in the model (eg equal intercepts of an observed
# mediator in all groups) are about the intercepts of the full model
lav_sam_int_free <- function(pts = NULL, fit = NULL, step1 = NULL) {
  lavpta <- fit@pta
  if (!fit@Model@meanstructure) {
    return(pts)
  }
  block <- match(pts$block, lav_pt_block_values(step1$PT))
  vnames <- function(type, idx) {
    vapply(idx, function(i) {
      pts$lhs[i] %in% lavpta$vnames[[type]][[block[i]]]
    }, logical(1L))
  }
  fix_idx <- which(pts$op == "~1" & pts$user == 1L & pts$free == 0L)
  fix_idx <- fix_idx[!vnames("ov.x", fix_idx) &
                     !vnames("lv.composite", fix_idx) &
                     !vnames("lv.interaction", fix_idx)]
  class <- lav_sam_int_class(fit = fit, step1 = step1)
  pt_1 <- step1$PT
  pt_block <- match(pt_1$block, lav_pt_block_values(pt_1))
  ref_pt <- lav_sam_int_ref(pt_1 = pt_1, class = class)
  # the fixed intercepts of latent variables that are not in ref_pt
  lv_pt <- lav_sam_int_restricted(pt_1 = pt_1, class = class)
  pts_row <- function(i) {
    which(pts$op == "~1" & pts$lhs == pt_1$lhs[i] & block == pt_block[i])[1L]
  }
  lv_idx <- vapply(lv_pt, pts_row, integer(1L))
  lv_pt <- lv_pt[!is.na(lv_idx)]
  lv_idx <- lv_idx[!is.na(lv_idx)]
  # (parameters that were added have no plabel yet)
  add_idx <- which(!nzchar(pts$plabel) & pts$free > 0L)
  if (length(add_idx) > 0L) {
    max_id <- max(0L, as.integer(gsub("[^0-9]", "", pts$plabel)), na.rm = TRUE)
    pts$plabel[add_idx] <- paste0(".p", max_id + seq_along(add_idx), ".")
  }
  # conditional.x = TRUE: a latent variable that does not depend on a covariate
  # in the full model has free regressions on the covariates here (user = 3):
  # its mean is not the intercept
  extra_text <- function(row) {
    reg_idx <- which(pts$op == "~" & pts$user == 3L & pts$free > 0L &
                     pts$lhs == pts$lhs[row] & block == block[row])
    mean_x <- attr(step1$VETA, "mean.x")
    if (length(reg_idx) == 0L || is.null(mean_x)) {
      return("")
    }
    value <- mean_x[[block[row]]][pts$rhs[reg_idx]]
    paste0(" + ", pts$plabel[reg_idx], "*(", unname(value), ")",
           collapse = "")
  }
  # free intercepts that are part of a constraint
  con_ops <- c("==", "<", ">")
  eq_idx <- integer(0L)
  lv_mean <- lav_sam_int_shifted(fit = fit, step1 = step1, class = class)
  extra_flag <- any(pts$op == "~" & pts$user == 3L & pts$free > 0L)
  if (length(unlist(lv_mean)) > 0L || extra_flag) {
    con_text <- c(pts$lhs[pts$op %in% con_ops], pts$rhs[pts$op %in% con_ops])
    con_names <- all.vars(parse(text = con_text))
    eq_idx <- which(pts$op == "~1" & pts$free > 0L & pts$user != 3L &
                    (pts$free %in% pts$free[duplicated(pts$free)] |
                     pts$plabel %in% con_names | pts$label %in% con_names))
    eq_idx <- eq_idx[!vnames("ov.x", eq_idx) &
                     !vnames("lv.composite", eq_idx)]
  }
  if (length(c(fix_idx, eq_idx, lv_idx)) == 0L) {
    return(pts)
  }
  class_of <- function(lv, b) {
    if (lv %in% names(class[[b]])) class[[b]][[lv]] else 0L
  }

  # the intercepts that define the shifts
  ref_idx <- vapply(ref_pt, pts_row, integer(1L))
  ref_value <- pt_1$ustart[ref_pt]
  # no shift (see lav_sam_int_shifted()): the origin of step 1 is the origin of
  # the full model
  ref_idx[!vapply(ref_pt, function(i) {
    !is.na(i) && pt_1$lhs[i] %in% lv_mean[[pt_block[i]]]
  }, logical(1L))] <- NA

  # the regressions as text: the sum of the coefficients times the shifts of
  # the predictors; the shift of a latent variable
  too_deep <- FALSE
  sum_text <- function(row, depth) {
    if (depth > length(unlist(class))) { # a non-recursive model
      too_deep <<- TRUE
      return("")
    }
    reg_idx <- which(pts$op == "~" & pts$lhs == pts$lhs[row] &
                     block == block[row])
    paste0(vapply(reg_idx, function(i) {
      shift <- shift_text(pts$rhs[i], block[i], depth + 1L)
      fixed_zero <- pts$free[i] == 0L && pts$ustart[i] %in% 0
      if (!nzchar(shift) || fixed_zero) {
        return("")
      }
      coef <- if (pts$free[i] > 0L) pts$plabel[i] else pts$ustart[i]
      paste0(" + (", coef, ")*", shift)
    }, character(1L)), collapse = "")
  }
  shift_text <- function(lv, b, depth = 0L) {
    cl <- class_of(lv, b)
    if (cl == 0L || is.na(ref_idx[cl])) {
      return("")
    }
    row <- ref_idx[cl]
    extra <- extra_text(row)
    paste0("(", ref_value[cl], " - ", pts$plabel[row], sum_text(row, depth),
           if (nzchar(extra)) paste0(" - (0", extra, ")"), ")")
  }

  idx <- attr(pts, "idx")

  interaction_flag <- length(unlist(lavpta$vnames$lv.interaction)) > 0L
  con_idx <- integer(0L)
  con_text <- character(0L)
  # (restrictions that we can not write down)
  keep_idx <- integer(0L)
  keep_value <- numeric(0L)
  for (i in c(fix_idx, lv_idx)) {
    lv_flag <- i %in% lv_idx
    this_pt <- lv_pt[lv_idx == i]
    value <- if (lv_flag) pt_1$ustart[this_pt] else pts$ustart[i]
    own <- shift_text(pts$lhs[i], block[i])
    other <- sum_text(i, 0L)
    extra <- extra_text(i)
    shift_flag <- nzchar(own) || nzchar(other)
    if ((shift_flag && !interaction_flag) || (!shift_flag && nzchar(extra))) {
      con_idx <- c(con_idx, i)
      con_text <- c(con_text, paste0(
        value, if (nzchar(own)) paste0(" - ", own), other,
        if (nzchar(extra)) paste0(" - (0", extra, ")")))
    } else if (lv_flag && !shift_flag) {
      pts$free[i] <- 0L
      pts$ustart[i] <- value
    } else if (lv_flag && pt_1$user[this_pt] == 1L) {
      keep_idx <- c(keep_idx, i)
      keep_value <- c(keep_value, value)
    }
  }
  # intercept (full model) = intercept (origin of step 1) + shift
  eq_shift <- vapply(eq_idx, function(i) {
    own <- shift_text(pts$lhs[i], block[i])
    other <- sum_text(i, 0L)
    extra <- extra_text(i)
    if (!nzchar(own) && !nzchar(other) && !nzchar(extra)) {
      return("")
    }
    paste0(if (nzchar(own)) own else "0", " - (0", other, ")", extra)
  }, character(1L))
  if (too_deep) {
    keep_lv <- con_idx %in% lv_idx[pt_1$user[lv_pt] == 1L]
    keep_idx <- c(keep_idx, con_idx[keep_lv])
    keep_value <- c(keep_value,
                    pt_1$ustart[lv_pt[match(con_idx[keep_lv], lv_idx)]])
    con_idx <- integer(0L)
  }
  # these restrictions are about the origin of step 1
  pts$free[keep_idx] <- 0L
  pts$ustart[keep_idx] <- keep_value
  if (any(nzchar(eq_shift)) && !too_deep && !interaction_flag) {
    pts <- lav_sam_int_equal(pts = pts, int_idx = eq_idx[nzchar(eq_shift)],
                             shift = eq_shift[nzchar(eq_shift)],
                             con_ops = con_ops)
  }

  if (length(con_idx) == 0L) {
    attr(pts, "idx") <- idx
    return(pts)
  }
  pts <- lav_sam_int_unshare(pts)
  pts$free[con_idx] <- max(pts$free) + seq_along(con_idx)
  pts$ustart[con_idx] <- as.numeric(NA)
  pts$user[con_idx] <- 3L
  if (!is.null(pts$lower)) {
    pts$lower[con_idx] <- -Inf
  }
  if (!is.null(pts$upper)) {
    pts$upper[con_idx] <- +Inf
  }
  for (i in seq_along(con_idx)) {
    pts <- lav_sam_int_add_con(pts, lhs = pts$plabel[con_idx[i]],
                               rhs = con_text[i])
  }

  attr(pts, "idx") <- idx
  pts
}

# add an equality constraint
lav_sam_int_add_con <- function(pts = NULL, lhs = "", rhs = "") {
  add <- list(lhs = lhs, op = "==", rhs = rhs, user = 2L, free = 0L,
              block = 0L, group = 0L, exo = 0L, ustart = as.numeric(NA),
              label = "", plabel = "")
  for (nm in intersect(c("level", "unit_var"), names(pts))) {
    add[[nm]] <- 0L
  }
  lav_pt_add(pts, add = add)
}

# parameters that share a free number: use explicit constraints instead (they
# can not be combined with other equality constraints)
lav_sam_int_unshare <- function(pts = NULL) {
  dup_idx <- which(pts$free > 0L & duplicated(pts$free))
  first <- match(pts$free[dup_idx], pts$free)
  pts$free[dup_idx] <- max(pts$free) + seq_along(dup_idx)
  for (i in seq_along(dup_idx)) {
    pts <- lav_sam_int_add_con(pts, lhs = pts$plabel[first[i]],
                               rhs = pts$plabel[dup_idx[i]])
  }
  pts
}

# the constraints of the structural part: replace the intercepts of the rows
# int_idx by intercept + shift
lav_sam_int_equal <- function(pts = NULL, int_idx = integer(0L),
                              shift = character(0L), con_ops = "==") {
  pts <- lav_sam_int_unshare(pts)

  new <- lapply(paste0("(", pts$plabel[int_idx], " + ", shift, ")"),
                function(x) parse(text = x)[[1L]])
  label <- pts$label[int_idx]
  # (a label may belong to several, equal, parameters)
  ok <- nzchar(label) & !duplicated(label) & label != pts$plabel[int_idx] &
    match(label, pts$label) == int_idx
  new <- c(structure(new, names = pts$plabel[int_idx]),
           structure(new[ok], names = label[ok]))
  for (i in which(pts$op %in% con_ops)) {
    for (side in c("lhs", "rhs")) {
      old <- parse(text = pts[[side]][i])[[1L]]
      if (any(all.vars(old) %in% names(new))) {
        pts[[side]][i] <- paste(deparse(do.call(substitute, list(old, new)),
                                        width.cutoff = 500L), collapse = " ")
      }
    }
  }
  pts
}

# the intercepts and thresholds of the full model, after step 2
#
# In the full model, the latent variables may have another origin than in step 1
# (see the top of this file). This concerns the latent variables with a mean
# that is a function of other variables (f ~ x), and those that depend on them.
#
# returns NULL if there is nothing to do, or if the full model is not able to
# represent the means of the two steps; otherwise a list with the ingredients of
# lav_sam_int_solve()
#
# - est: a value for every row of the parameter table of the full model, with
#   the intercepts in the origin of step 1
# - fixed: the value of the fixed intercepts in the full model
lav_sam_int_setup <- function(fit = NULL, step1 = NULL, pt_1 = NULL,
                              fit_pa = NULL,
                              pts_est = fit_pa@ParTable$est) {
  lavpta <- fit@pta
  # latent product terms: the coefficients of the components depend on the
  # origin of the latent variables; everything is in the origin of step 1
  if (!fit@Model@meanstructure ||
      length(unlist(lavpta$vnames$lv.interaction)) > 0L) {
    return(NULL)
  }
  class <- lav_sam_int_class(fit = fit, step1 = step1)

  lv_mean <- lav_sam_int_shifted(fit = fit, step1 = step1, class = class)
  if (length(unlist(lv_mean)) == 0L) {
    return(NULL)
  }
  # (the same latent variables in the other groups, that may share the
  #  intercepts of the indicators)
  nblocks <- lavpta$nblocks
  level <- (seq_len(nblocks) - 1L) %% lavpta$nlevels
  lv_names <- lapply(seq_len(nblocks), function(b) {
    intersect(names(class[[b]])[class[[b]] > 0L],
              unlist(lv_mean[level == level[b]]))
  })
  if (length(unlist(lv_names)) == 0L) {
    return(NULL)
  }

  # the intercepts of the structural part, in the origin of step 1
  est <- pt_1$est
  pt_block <- match(pt_1$block, lav_pt_block_values(pt_1))
  pts <- fit_pa@ParTable
  key <- function(pt) paste(pt$lhs, pt$op, pt$rhs, pt$block)
  pts_idx <- match(key(pt_1), key(pts))
  int_idx <- which(pt_1$op == "~1" & !is.na(pts_idx))
  est[int_idx] <- pts_est[pts_idx[int_idx]]

  # which of these intercepts depend on the shifts?
  mm <- lav_sam_int_mm(fit = fit, est = est)
  int_idx <- int_idx[vapply(int_idx, function(i) {
    b <- pt_block[i]
    lv <- pt_1$lhs[i]
    lv %in% lv_names[[b]] ||
      (lv %in% rownames(mm[[b]]$beta) &&
       !lv %in% lavpta$vnames$lv.composite[[b]] &&
       any(mm[[b]]$beta[lv, lv_names[[b]]] != 0))
  }, logical(1L))]

  out <- list(
    est = est, fixed = pt_1$ustart, int_idx = int_idx, lv_names = lv_names,
    pt_block = pt_block, con_jac = lav_sam_int_con_jac(fit = fit, est = est)
  )
  new <- lav_sam_int_solve(fit = fit, setup = out)
  if (is.null(new)) {
    return(NULL)
  }
  out$free <- new$free # the free parameters that change
  out$new <- new$est
  out
}

# solve the equations for the shifts, and for the intercepts and thresholds of
# the full model; returns the latter as a vector with a value for every row of
# the parameter table (est)
lav_sam_int_solve <- function(fit = NULL, setup = NULL, est = setup$est,
                              check = TRUE) {
  pt_free <- fit@ParTable$free
  mm <- lav_sam_int_mm(fit = fit, est = est)
  eq <- lav_sam_int_equations(fit = fit, mm = mm, lv_names = setup$lv_names)
  ns <- length(eq$s_name)

  # the intercepts of the structural part: (I - B) s = new - old value, where
  # the new value is fixed, or free: change + the old value of the first row
  # with the same free number (the old values of equal intercepts may differ)
  int_idx <- setup$int_idx
  free <- union(eq$free, pt_free[int_idx][pt_free[int_idx] > 0L])
  coef <- cbind(eq$coef,
                matrix(0, nrow(eq$coef), length(free) - length(eq$free)))
  add <- matrix(0, length(int_idx), ncol(coef))
  rhs <- c(numeric(nrow(coef)), numeric(length(int_idx)))
  for (i in seq_along(int_idx)) {
    row <- int_idx[i]
    b <- setup$pt_block[row]
    lv <- fit@ParTable$lhs[row]
    s_idx <- which(eq$s_block == b)
    add[i, s_idx] <- (eq$s_name[s_idx] == lv) -
      mm[[b]]$beta[lv, eq$s_name[s_idx]]
    if (pt_free[row] > 0L) {
      add[i, ns + match(pt_free[row], free)] <- -1
      rhs[nrow(coef) + i] <- est[match(pt_free[row], pt_free)] - est[row]
    } else {
      rhs[nrow(coef) + i] <- setup$fixed[row] - est[row]
    }
  }
  coef <- rbind(coef, add)
  if (NROW(setup$con_jac) > 0L) {
    con <- setup$con_jac[, free, drop = FALSE]
    con_row <- which(rowSums(con != 0) > 0)
    con <- con[con_row, , drop = FALSE]
    x <- est[pt_free > 0L & !duplicated(pt_free)]
    x[!is.finite(x)] <- 0
    con_value <- fit@Model@ceq.function(x)
    coef <- rbind(coef, cbind(matrix(0, nrow(con), ns), con))
    rhs <- c(rhs, -1 * con_value[con_row])
  }

  # (scaled: the units of the variables may be very different)
  size <- sqrt(rowSums(coef^2))
  size[size == 0] <- 1
  coef <- coef / size
  rhs <- rhs / size
  scale <- sqrt(colSums(coef^2))
  tmp <- qr(t(t(coef) / scale), tol = 1e-07)
  if (tmp$rank < ncol(coef)) {
    return(NULL)
  }
  if (check && max(abs(qr.resid(tmp, rhs))) > 1e-04 * max(abs(rhs), 1e-04)) {
    return(NULL)
  }
  change <- (qr.coef(tmp, rhs) / scale)[ns + seq_along(free)]

  row <- which(pt_free %in% free)
  est[row] <- est[match(pt_free[row], pt_free)] +
    change[match(pt_free[row], free)]
  fix_idx <- int_idx[pt_free[int_idx] == 0L]
  est[fix_idx] <- setup$fixed[fix_idx]
  list(est = est, free = free)
}

# the ratio of the standard errors in vcov and new (1 if not available)
lav_sam_vcov_scale <- function(vcov = NULL, new = NULL) {
  ratio <- suppressWarnings(sqrt(diag(vcov) / diag(new)))
  ratio[!is.finite(ratio)] <- 1
  ratio
}

# the covariance matrix of the parameters (vcov, unconstrained numbering), with
# the covariances of the estimates of different steps, and of different
# measurement blocks
#
# - two-step standard errors: these covariances are part of the correction
#   (cov_21, cov_11)
# - otherwise: from the influence functions (cov_all), if they are available
#
# the standard errors of the step 1 estimates do not change: the covariances are
# rescaled if those of cov_11 or cov_all are not the same (these are robust)
#
# (se = "standard" or "naive": the step 1 estimates are treated as known, and
# the covariances are zero)
lav_sam_vcov_steps <- function(vcov = NULL, fit = NULL, step1 = NULL,
                               step2 = NULL, cov_21 = NULL, cov_11 = NULL,
                               cov_all = NULL) {
  step1_idx <- step1$step1.free.idx
  step2_idx <- step2$step2.free.idx
  new <- matrix(as.numeric(NA), nrow(vcov), ncol(vcov))
  if (!is.null(cov_21)) {
    new[step2_idx, step1_idx] <- cov_21
    new[step1_idx, step2_idx] <- t(cov_21)
    if (!is.null(cov_11)) {
      new[step1_idx, step1_idx] <- cov_11
    }
    diag(new)[step2_idx] <- diag(vcov)[step2_idx]
  } else if (!is.null(cov_all)) {
    unco <- lav_sam_int_unco(vcov = vcov, fit = fit, step1 = step1)
    new <- cov_all[unco, unco, drop = FALSE]
  }
  # (no variances: no rescaling)
  scale <- lav_sam_vcov_scale(vcov = vcov, new = new)
  new <- t(t(new * scale) * scale)

  # step 2: 0; step 1: the measurement block
  part <- rep(as.integer(NA), nrow(vcov))
  for (mm in seq_along(step1$block.mm.idx)) {
    row <- step1$PT.free[step1$block.mm.idx[[mm]]]
    part[intersect(row, step1_idx)] <- mm
  }
  part[step2_idx] <- 0L
  fill <- which(outer(part, part, "!=") & is.finite(new))
  vcov[fill] <- new[fill]
  vcov
}

# the covariance matrix of the parameters (vcov, unconstrained numbering), with
# the rows and columns of the intercepts and thresholds of lav_sam_int_setup():
# they are functions of the step 1 and of the step 2 estimates
#
# - se = "twostep", "standard" or "naive": from the information matrix of the
#   full model, given the covariance matrix of all the other parameters
#   (including the covariances of the step 1 and step 2 estimates: cov_21)
# - otherwise: from the influence of the sample statistics on all the estimates
#   (step1$JAC, step1$JACa), and their covariance matrix (step1$stat_gamma)
#   (cov_all, see lav_sam_cov_influence())
#
# they are NA if the ingredients are not available
lav_sam_int_vcov <- function(vcov = NULL, fit = NULL, joint = NULL,
                             step1 = NULL, step2 = NULL, se = "local",
                             cov_21 = NULL, cov_all = NULL) {
  setup <- step2$int
  unco <- lav_sam_int_unco(vcov = vcov, fit = fit, step1 = step1)
  idx <- which(unco %in% setup$free)
  new <- tryCatch({
    if (!se %in% c("twostep", "standard", "naive")) {
      out <- if (is.null(cov_all)) stop() else cov_all
      out <- out[unco, unco, drop = FALSE]
      scale <- lav_sam_vcov_scale(vcov = vcov, new = out)
      scale[idx] <- 1
      t(t(out[idx, , drop = FALSE]) * scale)
    } else {
      lav_sam_int_cov_info(vcov = vcov, idx = idx, unco = unco, joint = joint,
                           step1 = step1, step2 = step2, cov_21 = cov_21)
    }
  }, error = function(e) NULL)
  if (is.null(new) || !all(is.finite(new))) {
    new <- matrix(as.numeric(NA), length(idx), ncol(vcov))
  }
  vcov[idx, ] <- new
  vcov[, idx] <- t(new)
  vcov
}

# the free parameter that belongs to each row of vcov (unconstrained numbering)
lav_sam_int_unco <- function(vcov = NULL, fit = NULL, step1 = NULL) {
  fit@ParTable$free[match(seq_len(nrow(vcov)), step1$PT.free)]
}

# the covariance matrix for Monte Carlo samples: it must be positive
# semidefinite. This is not always so, because the standard errors of step 1 and
# step 2 may not be of the same type
lav_sam_vcov_mc <- function(vcov = NULL, fit = NULL, step1 = NULL,
                            step2 = NULL, se = "local") {
  # step 1 is treated as known: only the intercepts and thresholds of
  # lav_sam_int_setup() have covariances with both steps
  if (!is.null(step2$int) && se %in% c("standard", "naive")) {
    unco <- lav_sam_int_unco(vcov = vcov, fit = fit, step1 = step1)
    idx <- which(unco %in% step2$int$free)
    rest <- setdiff(step1$step1.free.idx, idx)
    vcov[idx, rest] <- vcov[rest, idx] <- 0
  }

  # set the negative eigenvalues to zero, but keep the standard errors
  sd <- sqrt(diag(vcov))
  ok <- which(is.finite(sd) & sd > 0)
  cor_1 <- (vcov / outer(sd, sd))[ok, ok, drop = FALSE]
  if (length(ok) < 2L || !all(is.finite(cor_1))) {
    return(vcov)
  }
  ev <- eigen((cor_1 + t(cor_1)) / 2, symmetric = TRUE)
  if (min(ev$values) < 0) {
    cor_1 <- ev$vectors %*% (t(ev$vectors) * pmax(ev$values, 0))
    cor_1 <- cor_1 / sqrt(outer(diag(cor_1), diag(cor_1)))
    vcov[ok, ok] <- cor_1 * outer(sd[ok], sd[ok])
  }
  vcov
}

# the influence of the intercepts and thresholds of lav_sam_int_setup(), given
# the one of all the other estimates (infl: rows of the parameter table)
lav_sam_int_influence <- function(fit = NULL, setup = NULL, infl = NULL,
                                  infl_free = NULL) {
  pt_free <- fit@ParTable$free
  new_row <- match(setup$free, pt_free)
  solve_at <- function(row, h) {
    est <- setup$est
    est[row] <- est[row] + h
    lav_sam_int_solve(fit = fit, setup = setup, est = est,
                      check = FALSE)$est[new_row]
  }
  op <- fit@ParTable$op
  used <- c(pt_free[op %in% c("=~", "~")], setup$free)
  used <- setdiff(used, c(0L, pt_free[setup$int_idx]))
  used <- used[rowSums(abs(infl_free[used, , drop = FALSE])) > 0]
  inputs <- c(lapply(used, function(i) which(pt_free == i)),
              as.list(setup$int_idx))
  infl_new <- matrix(0, length(new_row), ncol(infl))
  for (row in inputs) {
    h <- 1e-05 * max(abs(setup$est[row[1L]]), 1e-03)
    d <- (solve_at(row, h) - solve_at(row, -h)) / (2 * h)
    this <- if (!row[1L] %in% setup$int_idx) {
      infl_free[pt_free[row[1L]], ]
    } else {
      infl[row, ]
    }
    infl_new <- infl_new + tcrossprod(d, this)
  }
  infl_free[setup$free, ] <- infl_new
  infl_free
}

# robust version: the covariance matrix of all the free parameters, from their
# influence functions
lav_sam_cov_influence <- function(fit = NULL, step1 = NULL, step2 = NULL) {
  setup <- step2$int
  pt_free <- fit@ParTable$free
  jac <- step1$JAC
  if (is.null(jac) || is.null(step1$JACa)) {
    lav_msg_stop(gettext("the influence of step 1 is not available"))
  }

  # d(estimates) / d(sample statistics); the columns are the statistics of all
  # the groups
  if (fit@Data@nlevels > 1L) {
    stat_n <- ncol(jac[[1L]])
    jac <- do.call(rbind, jac)
  } else {
    stat_n <- vapply(jac, ncol, integer(1L))
    jac <- if (isTRUE(step1$caseB)) {
      attr(jac, "jac.full")
    } else {
      lav_mat_bdiag(unclass(jac))
    }
  }
  infl <- matrix(0, length(pt_free), ncol(jac)) # rows of the parameter table
  infl[attr(step1$JACa, "pt.idx"), ] <- step1$JACa
  tmp <- lav_sam_step2_bread(step2$FIT.PA)
  pa <- tmp$e_inv %*% t(tmp$wd * tmp$dn) %*% jac / tmp$ntotal
  pa <- lav_sam_step2_mean_trans_rows(pa, fit_pa = step2$FIT.PA,
                                      mean_trans = step2$mean.trans)
  pts <- step2$FIT.PA@ParTable
  pts_free <- pts$free
  if (step2$FIT.PA@Model@ceq.simple.only) {
    pts_free[pts_free > 0L] <- seq_len(sum(pts_free > 0L))
  }
  key <- function(pt) paste(pt$lhs, pt$op, pt$rhs, pt$block)
  row <- match(key(pts), key(step2$PT))
  ok <- which(pts_free > 0L & !is.na(row))
  infl[row[ok], ] <- pa[pts_free[ok], , drop = FALSE]
  # all the rows of a parameter that is equal in several groups
  first <- function(free) {
    i <- which(pt_free == free)
    i[c(which(rowSums(abs(infl[i, , drop = FALSE])) > 0), 1L)[1L]]
  }
  infl_free <- infl[vapply(seq_len(max(pt_free)), first, integer(1L)), ,
                    drop = FALSE]

  if (!is.null(setup)) {
    infl_free <- lav_sam_int_influence(fit = fit, setup = setup, infl = infl,
                                       infl_free = infl_free)
  }

  # the covariance matrix of the sample statistics, per group
  out <- 0
  offset <- c(0L, cumsum(stat_n))
  for (g in seq_along(stat_n)) {
    infl_g <- infl_free[, offset[g] + seq_len(stat_n[g]), drop = FALSE]
    gamma_g <- if (is.null(step1$stat_gamma)) {
      unclass(lav_sam_gamma_eta_g(fit = fit, jac_g = infl_g, g = g))
    } else {
      infl_g %*% step1$stat_gamma[[g]] %*% t(infl_g)
    }
    out <- out + gamma_g / fit@SampleStats@nobs[[g]]
  }
  out
}

# model-based version: the intercepts and thresholds (rows of vcov: idx) are
# estimated given all the other parameters
lav_sam_int_cov_info <- function(vcov = NULL, idx = NULL, unco = NULL,
                                 joint = NULL, step1 = NULL, step2 = NULL,
                                 cov_21 = NULL) {
  setup <- step2$int
  if (!is.null(cov_21)) {
    vcov[step2$step2.free.idx, step1$step1.free.idx] <- cov_21
    vcov[step1$step1.free.idx, step2$step2.free.idx] <- t(cov_21)
  }
  n <- if (joint@Data@nlevels > 1L) {
    sum(vapply(joint@Data@Lp, function(x) x$nclusters[[2L]], numeric(1L)))
  } else {
    nobs(joint)
  }
  info <- lavInspect(joint, "information")
  rest <- seq_len(nrow(vcov))[-idx]
  # equality constraints
  basis <- outer(unco[idx], setup$free, "==") + 0
  if (NROW(setup$con_jac) > 0L) {
    con <- setup$con_jac[, setup$free, drop = FALSE]
    con <- con[rowSums(con != 0) > 0, , drop = FALSE]
    if (nrow(con) > 0L) {
      basis <- basis %*% lav_mat_ortho_complement(t(con))
    }
  }
  inv <- basis %*% solve(t(basis) %*% info[idx, idx, drop = FALSE] %*% basis,
                         t(basis))
  slope <- -1 * inv %*% info[idx, rest, drop = FALSE]
  out <- matrix(0, length(idx), ncol(vcov))
  out[, rest] <- slope %*% vcov[rest, rest, drop = FALSE]
  out[, idx] <- inv / n + out[, rest, drop = FALSE] %*% t(slope)
  out
}
