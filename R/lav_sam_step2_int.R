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
      setdiff(rownames(load)[rowSums(load != 0) > 0], colnames(mm[[b]]$lambda))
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

# an intercept that is fixed in the model syntax (f ~ 0*1) is not a restriction
# if the mean of the latent variable is not identified by the measurement model:
# free it in the parameter table of the structural part (pts), as if it was not
# in the syntax
#
# if several fixed intercepts depend on the same shift (a common origin in all
# the groups; an observed variable that depends on a latent variable), only one
# of them can be freed, and the others are restricted by a constraint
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
  # free intercepts that are part of a constraint
  con_ops <- c("==", "<", ">")
  eq_idx <- integer(0L)
  if (length(unlist(lav_sam_lv_mean_implied(fit = fit, pt_1 = step1$PT,
                                            mm_fit = step1$MM.FIT))) > 0L) {
    con_text <- c(pts$lhs[pts$op %in% con_ops], pts$rhs[pts$op %in% con_ops])
    con_names <- all.vars(parse(text = con_text))
    eq_idx <- which(pts$op == "~1" & pts$free > 0L & pts$user != 3L &
                    (pts$free %in% pts$free[duplicated(pts$free)] |
                     pts$plabel %in% con_names | pts$label %in% con_names))
    eq_idx <- eq_idx[!vnames("ov.x", eq_idx) &
                     !vnames("lv.composite", eq_idx)]
  }
  if (length(c(fix_idx, eq_idx)) == 0L) {
    return(pts)
  }
  class <- lav_sam_int_class(fit = fit, step1 = step1)
  class_of <- function(lv, b) {
    if (lv %in% names(class[[b]])) class[[b]][[lv]] else 0L
  }

  # the intercepts that define the shifts: the first one that is fixed
  pt_1 <- step1$PT
  pt_int <- which(pt_1$op == "~1" & pt_1$free == 0L)
  pt_int_block <- match(pt_1$block[pt_int], lav_pt_block_values(pt_1))
  pt_int_class <- vapply(seq_along(pt_int), function(i) {
    class_of(pt_1$lhs[pt_int[i]], pt_int_block[i])
  }, integer(1L))
  int_row <- function(lv, b) {
    which(pts$op == "~1" & pts$lhs == lv & block == b)[1L]
  }
  ref_idx <- vapply(seq_len(max(0L, unlist(class))), function(cl) {
    i <- which(pt_int_class == cl)[1L]
    if (is.na(i)) NA_integer_ else int_row(pt_1$lhs[pt_int[i]], pt_int_block[i])
  }, integer(1L))
  ref_value <- vapply(seq_along(ref_idx), function(cl) {
    pt_1$ustart[pt_int[which(pt_int_class == cl)[1L]]]
  }, numeric(1L))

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
    paste0("(", ref_value[cl], " - ", pts$plabel[row], sum_text(row, depth),
           ")")
  }

  idx <- attr(pts, "idx")

  interaction_flag <- length(unlist(lavpta$vnames$lv.interaction)) > 0L
  free_idx <- con_idx <- integer(0L)
  con_text <- character(0L)
  for (i in fix_idx) {
    if (i %in% ref_idx) {
      free_idx <- c(free_idx, i)
    } else if (!interaction_flag) {
      own <- shift_text(pts$lhs[i], block[i])
      other <- sum_text(i, 0L)
      if (nzchar(own) || nzchar(other)) {
        con_idx <- c(con_idx, i)
        con_text <- c(con_text, paste0(
          pts$ustart[i], if (nzchar(own)) paste0(" - ", own), other))
      }
    }
  }
  # intercept (full model) = intercept (origin of step 1) + shift
  eq_shift <- vapply(eq_idx, function(i) {
    own <- shift_text(pts$lhs[i], block[i])
    other <- sum_text(i, 0L)
    if (!nzchar(own) && !nzchar(other)) {
      return("")
    }
    paste0(if (nzchar(own)) own else "0", " - (0", other, ")")
  }, character(1L))
  if (too_deep) { # keep the restrictions that we can not write down
    con_idx <- integer(0L)
  }
  if (any(nzchar(eq_shift)) && !too_deep && !interaction_flag) {
    pts <- lav_sam_int_equal(pts = pts, int_idx = eq_idx[nzchar(eq_shift)],
                             shift = eq_shift[nzchar(eq_shift)],
                             con_ops = con_ops)
  }

  free_idx <- c(free_idx, con_idx)
  if (length(free_idx) == 0L) {
    attr(pts, "idx") <- idx
    return(pts)
  }
  pts$free[free_idx] <- max(pts$free) + seq_along(free_idx)
  pts$ustart[free_idx] <- as.numeric(NA)
  pts$user[free_idx] <- 3L
  if (!is.null(pts$lower)) {
    pts$lower[free_idx] <- -Inf
  }
  if (!is.null(pts$upper)) {
    pts$upper[free_idx] <- +Inf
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

# the constraints of the structural part: replace the intercepts of the rows
# int_idx by intercept + shift
lav_sam_int_equal <- function(pts = NULL, int_idx = integer(0L),
                              shift = character(0L), con_ops = "==") {
  # parameters that share a free number: use explicit constraints
  dup_idx <- which(pts$free > 0L & duplicated(pts$free))
  first <- match(pts$free[dup_idx], pts$free)
  pts$free[dup_idx] <- max(pts$free) + seq_along(dup_idx)
  for (i in seq_along(dup_idx)) {
    pts <- lav_sam_int_add_con(pts, lhs = pts$plabel[first[i]],
                               rhs = pts$plabel[dup_idx[i]])
  }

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
