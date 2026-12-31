# SAM step 2: estimate structural part

# the options for the structural part only (the struc_args list of sam())
# are merged into the processed options of the structural fit, bypassing
# lav_options_set(): aliases and spellings ("rls", "ml", "Observed",
# information_bread) would reach the structural fit unprocessed. Make them
# canonical the way lavaan() does: run the default options with struc_args
# applied through lav_options_set(), and take back the values of the options
# the user supplied -- only those: the settings the structural fit derives
# from the common options are made in lav_sam_step2(), not here. Names that
# are not lavaan options are left untouched (as before).
lav_sam_struc_args_canonical <- function(struc_args = list()) {
  if (!is.list(struc_args) || length(struc_args) == 0L) {
    return(struc_args)
  }
  opt_default <- lav_options_default()
  # option names: the snake_case spelling (or any case) of the option names
  struc_args <- lav_args_canonical(struc_args, names(opt_default))
  known <- intersect(names(struc_args), names(opt_default))
  if (length(known) == 0L) {
    return(struc_args)
  }
  opt <- modifyList(opt_default, struc_args[known])
  # the hidden flags lav_options_set() needs; the structural part is
  # fitted on the (continuous) latent moments
  opt$.categorical <- FALSE
  opt$.clustered <- FALSE
  opt$.multilevel <- FALSE
  opt <- lav_options_set(opt)
  struc_args[known] <- opt[known]
  struc_args
}

# the rows of the (free) thresholds and scaling factors of the ordered outcomes
# that must be estimated in step 2; if the sample thresholds can be used (they
# are not equal across groups, and they are conditional on the covariates, or
# there are no covariates), they are not included
lav_sam_step2_outcome_idx <- function(fit = NULL, pt_1 = NULL) {
  # theta parameterization: the thresholds are in the metric where the residual
  # variance (not the total variance) is one: the sample thresholds can never
  # be used
  theta_flag <- fit@Model@parameterization == "theta"
  y_names <- lav_sam_outcome_names(fit, linked = !theta_flag &&
    (fit@Model@conditional.x || length(unlist(fit@pta$vnames$ov.x)) == 0L))
  idx <- which(pt_1$op %in% c("|", "~*~") & pt_1$free > 0L &
               pt_1$lhs %in% y_names)
  if (length(idx) == 0L || fit@Data@ngroups == 1L || theta_flag) {
    return(idx)
  }
  # not identified: groups with free latent intercepts, but without any
  # (equality) constraints on the thresholds: use the sample thresholds
  th_idx <- which(pt_1$op == "|" & pt_1$free > 0L)
  con <- lav_sam_step2_int_con(pt_1 = pt_1, par_idx = th_idx)
  if (is.null(con)) {
    return(idx)
  }
  linked_group <- pt_1$group[th_idx[colSums(con != 0) > 0]]
  lv_names <- unlist(fit@pta$vnames$lv.regular)
  free_group <- pt_1$group[pt_1$op == "~1" & pt_1$free > 0L &
                           pt_1$lhs %in% lv_names]
  idx[!pt_1$group[idx] %in% setdiff(free_group, linked_group)]
}

# the (simple) equality constraints among the intercepts in the rows par_idx,
# as a matrix with one row per constraint (a 1 and a -1); NULL if the
# intercepts are part of any other type of constraint
lav_sam_step2_int_con <- function(pt_1 = NULL, par_idx = integer(0L)) {
  npar <- length(par_idx)
  con <- matrix(0, 0L, npar)
  add <- function(con, a, b) {
    if (a == b) {
      return(con)
    }
    row <- numeric(npar)
    row[a] <- 1
    row[b] <- -1
    rbind(con, row, deparse.level = 0)
  }
  # shared free numbers (simple equality constraints)
  free <- pt_1$free[par_idx]
  if (any(free %in% pt_1$free[-par_idx])) {
    return(NULL)
  }
  for (i in which(duplicated(free))) {
    con <- add(con, match(free[i], free), i)
  }
  # explicit constraints
  plabel <- pt_1$plabel[par_idx]
  label <- pt_1$label[par_idx]
  find <- function(x) {
    pos <- match(x, plabel)
    if (is.na(pos)) {
      pos <- match(x, label)
    }
    pos
  }
  own <- setdiff(c(plabel, label), "")
  for (i in which(pt_1$op %in% c("==", "<", ">"))) {
    vars <- all.vars(parse(text = c(pt_1$lhs[i], pt_1$rhs[i]),
                           keep.source = FALSE))
    if (!any(vars %in% own)) {
      next
    }
    a <- find(pt_1$lhs[i])
    b <- find(pt_1$rhs[i])
    if (pt_1$op[i] != "==" || is.na(a) || is.na(b)) {
      return(NULL)
    }
    con <- add(con, a, b)
  }
  con
}

lav_sam_step2 <- function(step1 = NULL, fit = NULL,
                          sam_method = "local", struc_args = list(),
                          lv_int_cov = TRUE) {
  lavoptions <- fit@Options
  lavpta <- fit@pta
  nlevels <- lavpta$nlevels
  pt_1 <- step1$PT
  struc_extra_idx <- integer(0L)
  int_step2_idx <- integer(0L)

  # Gamma available?
  gamma_flag <- (sam_method %in% c("local", "fsr", "cfsr") &&
                 !is.null(step1$Gamma.eta[[1]]))

  # (including the composites)
  lv_names <- unique(unlist(c(fit@pta$vnames$lv.regular,
                              fit@pta$vnames$lv.composite)))

  # adjust options
  lavoptions_pa <- lavoptions
  # "yuan.chan" is a SAM-global test for the JOINT model, computed afterwards in
  # lav_sam_global_test(); the structural fit itself uses the ordinary test
  if (any(lavoptions_pa$test == "yuan.chan")) {
    lavoptions_pa$test <- "standard"
  }
  if (lavoptions_pa$se == "naive") {
    # naive SEs = FIT.PA's plain (standard) vcov
    lavoptions_pa$se <- "standard"
  } else if (lavoptions_pa$se %in% c("local", "local.nt")) {
    # local SEs ARE FIT.PA's robust.sem vcov (read back in lav_sam_step2_se())
    lavoptions_pa$se <- "robust.sem"
  } else if (gamma_flag) {
    # twostep / twostep.robust: the final SEs are recomputed in step 4
    # (lav_sam_step2_se). Use se = "standard" -- NOT "robust.sem" -- so that
    # FIT.PA's vcov stays the NAIVE (standard) one: the alpha_correction blend
    # in lav_sam_step2_se() reads it as 'vcov_naive'. The corrected structural
    # test is still computed (it is independent of the se).
    lavoptions_pa$se <- "standard"
  } else {
    # twostep or none, without Gamma.eta -> none
    lavoptions_pa$se <- "none"
  }
  if (!lavoptions_pa$conditional.x) {
    lavoptions_pa$fixed.x <- FALSE # until we fix this...
  }
  lavoptions_pa$categorical <- FALSE
  lavoptions_pa$.categorical <- FALSE
  lavoptions_pa$rotation <- "none"
  # the options for the structural part only (already canonical, see
  # lav_sam_struc_args_canonical()) take precedence over the common options
  lavoptions_pa <- modifyList(lavoptions_pa, struc_args)

  # the corrected two-step STRUCTURAL test (Satorra-Bentler, using Gamma.eta as
  # the NACOV of vech(VETA)) is the default test for sam.method = local/fsr/cfsr
  # whenever Gamma.eta is available -- INDEPENDENT of the requested SE. (For
  # se = "twostep"/"naive" the FIT.PA SEs above are not the final ones: twostep
  # SEs are recomputed in step 4, naive SEs are FIT.PA's plain vcov.)
  # The user may ask for another member of the Satorra-Bentler family instead
  # (test = "mean.var.adjusted", "scaled.shifted", or their ".corrected"
  # versions, see lav_test_hayakawa.R): the same Gamma.eta then feeds that
  # adjustment of the structural test. Both test = and scaled_test = may be
  # given as common (top-level) options or in struc_args; the latter wins.
  if (!is.null(struc_args$test) &&
      !all(lavoptions$test %in% c("standard", "yuan.chan", struc_args$test))) {
    lav_msg_warn(gettextf(
      "the test(s) requested in struc_args (%1$s) replace the test(s)
       requested with the test = argument (%2$s) for the structural part.",
      lav_msg_view(setdiff(struc_args$test, "standard")),
      lav_msg_view(setdiff(lavoptions$test, "standard"))))
  }
  if (gamma_flag) {
    sb_tests <- lavoptions_pa$test[lavoptions_pa$test %in% lav_sam_sb_family]
    if (length(sb_tests) == 0L) {
      sb_tests <- "satorra.bentler"
    }
    # a non-standard base statistic (scaled.test = "browne.residual.nt.model",
    # Hayakawa's RLS version) must stay in front, as lav_options_set() does
    scaled_base <- lavoptions_pa$scaled.test
    if (!is.null(scaled_base) && !scaled_base %in% c("standard", "default")) {
      sb_tests <- unique(c(scaled_base, sb_tests))
    }
    lavoptions_pa$test <- sb_tests
  } else if (sam_method %in% c("local", "fsr", "cfsr") &&
             any(lavoptions_pa$test %in% lav_sam_sb_family)) {
    # no Gamma.eta (eg se = "none"/"bootstrap"): the moments-only structural
    # fit has no NACOV, so none of the scaled tests can be computed
    lav_msg_warn(gettextf(
      "the requested test (%s) needs Gamma.eta, which is not available
       with se = %s; the standard structural test is reported instead.",
      lav_msg_view(lavoptions_pa$test[lavoptions_pa$test %in%
                                      lav_sam_sb_family]),
      dQuote(lavoptions$se, q = FALSE)))
    lavoptions_pa$test <- "standard"
  }

  # the corrected adjusted tests (Hayakawa 2018) need the casewise rows
  # behind Gamma.eta, which the moments-only structural fit does not have:
  # take them out of the structural fit, and add them afterwards (see below)
  corrected_tests <- character(0L)
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    corrected_tests <-
      lavoptions_pa$test[lavoptions_pa$test %in% lav_sam_corrected_tests]
    if (length(corrected_tests) > 0L) {
      # keep the order of the requested tests for the final @test slot
      requested_tests <- lavoptions_pa$test
      lavoptions_pa$test <- setdiff(lavoptions_pa$test, corrected_tests)
      if (length(lavoptions_pa$test) == 0L) {
        lavoptions_pa$test <- "satorra.bentler"
      }
    }
  }
  # information.meat.hc: the leverage adjustment of the local SEs is
  # applied afterwards, in lav_sam_step2_se() (the structural fit has no
  # casewise data of its own); the structural fit keeps the classic meat
  lavoptions_pa$information.meat.hc <- "HC0"

  # new in 0.7-2: the bread of the structural sandwich behind the local
  # standard errors uses the OBSERVED information by default: whenever the
  # structural model constrains the moments of an equation's own predictors
  # (eg two endogenous predictors without a residual covariance), the
  # expected-information bread underestimates the sampling variability under
  # misspecification, while the observed (hessian) bread remains correct;
  # when every equation reproduces its own predictor moments (eg all
  # predictors exogenous), both breads coincide and nothing changes. The
  # classic behavior remains available via
  # struc_args = list(information.bread = "default") (= follow the
  # information option) or "expected". The twostep.robust + conditional.x
  # reroute reads the same FIT.PA sandwich (see tsrobust_condx_flag in
  # lav_sam_step2_se()) and must stay identical to se = "local".
  info_bread_pa <- lavoptions_pa$information.bread
  if (is.null(info_bread_pa)) {
    info_bread_pa <- "default"
  }
  if (info_bread_pa == "default" &&
      is.null(struc_args[["information.bread"]]) &&
      lavoptions_pa$estimator == "ML" &&
      sam_method %in% c("local", "fsr", "cfsr") &&
      (lavoptions$se %in% c("local", "local.nt") ||
       (lavoptions$se == "twostep.robust" && lavoptions_pa$conditional.x &&
        gamma_flag))) {
    lavoptions_pa$information.bread <- "observed"
  }

  if (gamma_flag) {
    lavoptions_pa$check.vcov <- FALSE # always non-pd
                                      # if interactions + fixed.x = FALSE
  }

  # override, no matter what
  lavoptions_pa$do.fit <- TRUE

  if (sam_method %in% c("local", "fsr", "cfsr")) {
    lavoptions_pa$missing <- "listwise"
    lavoptions_pa$sample.cov.rescale <- FALSE
    lavoptions_pa$loglik <- FALSE
    # first.order information (eg estimator = "MLF") needs raw data, which
    # the structural fit does not have (it is fitted from the estimated
    # latent moments VETA/EETA only); use the expected information instead
    if (any(lavoptions_pa$information == "first.order")) {
      lavoptions_pa$information <- rep.int("expected", 2L)
    }
    # PML always uses the observed information, but this is not the default
    # for the (ML) structural fit: the scaling factor of the test statistic
    # may be negative if the structural model does not fit
    if (identical(fit@Options$estimator.orig, "PML") &&
        lavoptions_pa$estimator == "ML" &&
        is.null(struc_args[["information"]])) {
      lavoptions_pa$information <- rep.int("expected", 2L)
    }
  } else {
    lavoptions_pa$h1 <- FALSE
    lavoptions_pa$loglik <- FALSE
  }

  # construct PTS
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    # extract structural part
    pts <- lav_pt_subset_sm(
      # f ~ 0*1 is not a restriction if the measurement model does not
      # identify the mean of f
      lav_sam_int_default(pt_1 = pt_1, fit = fit, step1 = step1),
      add_idx = TRUE,
      add_exo_cov = TRUE,
      # latent product terms with an endogenous component: free the
      # covariances between the product term and the endogenous variables
      # that are not affected by it
      add_lv_int_cov = lv_int_cov,
      fixed_x = lavoptions_pa$fixed.x,
      conditional_x = lavoptions_pa$conditional.x,
      free_fixed_var = TRUE,
      # std.lv = TRUE: the unit variances of the exogenous latent variables
      # stay fixed (not (yet) if conditional.x = TRUE, or if the model
      # contains latent interaction terms: the variances of the
      # standardized latent variables are not (yet) treated as constants in
      # Gamma.eta in these settings)
      fix_exo_unit_var = !lavoptions_pa$conditional.x &&
        length(unlist(lavpta$vnames$lv.interaction)) == 0L,
      meanstructure = lavoptions_pa$meanstructure,
      lv_struc_only = step1$lv_split$struc_only
    )

    # (computed once: the attributes of VETA may be removed below)
    if (fit@Model@meanstructure) {
      step1$int.shifted <- lav_sam_int_shifted(
        fit = fit, step1 = step1,
        class = lav_sam_int_class(fit = fit, step1 = step1)
      )
    }

    # the other intercepts that are fixed (or restricted) in the syntax: these
    # are the intercepts of the full model, not those of step 1
    pts <- lav_sam_int_free(pts = pts, fit = fit, step1 = step1)

    if (fit@Model@parameterization == "theta" &&
        length(lav_sam_outcome_names(fit)) > 0L) {
      lav_msg_warn(gettextf(
        "the parameters of the ordered observed outcomes (%1$s) are in the
         metric of the delta parameterization (the total variance, not the
         residual variance, of the latent response variable is one); use
         sam_method = %2$s for the theta parameterization.",
        paste(lav_sam_outcome_names(fit), collapse = ", "),
        dQuote("global", q = FALSE)))
    }

    # any 'extra' parameters: not (free) in PT, but free in PTS (user == 3)
    #  - fixed.x in PT, but fixed.x = FALSE is PTS
    #  - fixed-to-zero intercepts in PT, but free in PTS
    #  - add.exo.cov: absent/fixed-to-zero in PT, but add/free in PTS
    #  - add_lv_int_cov: product term ~~ endogenous variable (not in PT)
    extra_id <- which(pts$user == 3L)

    # remove est/se/start columns
    pts$est <- NULL
    pts$se <- NULL
    pts$start <- NULL

    if (nlevels > 1L) {
      pts$level <- NULL
      pts$group <- NULL
      pts$group <- pts$block
      # the 'groups' of the structural part are the levels (of all groups)
      lavoptions_pa$group.label <- NULL
      nobs_1 <- unlist(lapply(fit@Data@Lp, function(x) x$nclusters))
    } else {
      # (with sampling weights: the sum of the weights; the sample sizes of
      #  a fit without raw data are integers, see lav_sam_gamma_eta_nobs())
      nobs_1 <- lapply(fit@SampleStats@nobs, round)
    }

    reg_idx <- attr(pts, "idx")
    attr(pts, "idx") <- NULL

    # edge case: conditional.x = TRUE, but the structural part contains no
    # exogenous covariates (eg they only affect indicators directly); the
    # conditional attributes of VETA (res.slopes/cov.x/mean.x) then have no
    # counterpart in the structural model -> drop them and fit the
    # structural part unconditionally
    if (lavoptions_pa$conditional.x &&
        length(unlist(lav_pt_vnames(pts, type = "ov.x"))) == 0L) {
      attr(step1$VETA, "res.slopes") <- NULL
      attr(step1$VETA, "cov.x") <- NULL
      attr(step1$VETA, "mean.x") <- NULL
      lavoptions_pa$conditional.x <- FALSE
      lavoptions_pa$fixed.x <- FALSE
    }
  } else {
    # global SAM

    # the measurement model parameters now become fixed ustart values
    pt_1$ustart[pt_1$free > 0] <- pt_1$est[pt_1$free > 0]

    reg_idx <- lav_pt_subset_sm(
      pt_1 = pt_1,
      idx_only = TRUE,
      lv_struc_only = step1$lv_split$struc_only
    )

    # the intercepts (and thresholds) of the indicators of the latent
    # variables whose mean is only modeled in the structural part
    if (lavoptions_pa$meanstructure) {
      int_step2_idx <- lav_sam_global_int_idx(
        fit = fit, pt_1 = pt_1,
        reg_idx = reg_idx, mm_fit = step1$MM.FIT
      )
    }
    # the thresholds and the scaling factors of the ordered outcomes: they are
    # not part of step 1
    int_step2_idx <- sort.int(union(int_step2_idx, setdiff(
      lav_sam_step2_outcome_idx(fit = fit, pt_1 = pt_1), reg_idx
    )))
    if (length(int_step2_idx) > 0L) {
      reg_idx <- lav_pt_subset_sm(
        pt_1 = pt_1,
        idx_only = TRUE,
        lv_struc_only = step1$lv_split$struc_only,
        extra_idx = int_step2_idx
      )
    }

    # std.lv = TRUE: remove the 'exogenous' factor variances (if any) from
    # reg.idx: the latent variables that are not endogenous in the structural
    # model
    # (including the ones that appear in no regression at all)
    lv_names_x <- lv_names[!lv_names %in% unlist(lavpta$vnames$eqs.y)]
    if (lavoptions_pa$std.lv && length(lv_names_x) > 0L) {
      var_idx <- which(pt_1$lhs %in% lv_names_x &
        pt_1$op == "~~" &
        pt_1$lhs == pt_1$rhs)
      # only the variances that are fixed (they are free in the second and
      # later groups if the factor loadings are equal)
      var_idx <- var_idx[pt_1$free[var_idx] == 0L]
      rm_idx <- which(reg_idx %in% var_idx)
      if (length(rm_idx) > 0L) {
        # they still belong to the structural part (for the output)
        struc_extra_idx <- reg_idx[rm_idx]
        reg_idx <- reg_idx[-rm_idx]
      }
    }

    # adapt parameter table for structural part
    pts <- pt_1

    # remove constraints we don't need
    con_idx <- which(pts$op %in% c("==", "<", ">", ":=", "=p="))
    if (length(con_idx) > 0L) {
      needed_idx <- which(con_idx %in% reg_idx)
      if (length(needed_idx) > 0L) {
        con_idx <- con_idx[-needed_idx]
      }
      if (length(con_idx) > 0L) {
        pts <- as.data.frame(pts, stringsAsFactors = FALSE)
        pts <- pts[-con_idx, ]
      }
    }
    pts$est <- NULL
    pts$se <- NULL

    # 'fix' step 1 parameters
    pts$free[!pts$id %in% reg_idx & pts$free > 0L] <- 0L

    # but free up residual variances if fixed (eg std.lv = TRUE) (new in 0.6-20)
    # (not the variances of the composites: they are a function of the
    #  weights; and only the variances: a covariance that is fixed (eg to
    #  zero if orthogonal = TRUE) is a restriction of the structural part)
    var_idx <- reg_idx[which(pt_1$free[reg_idx] == 0L &
                             pt_1$user[reg_idx] != 1L &
                             pt_1$op[reg_idx] == "~~" &
                             pt_1$lhs[reg_idx] == pt_1$rhs[reg_idx] &
                             !pt_1$lhs[reg_idx] %in%
                               unlist(lavpta$vnames$lv.composite))] # FIXME: more?
    # conditional.x: the moments of the covariates are not part of the model
    if (lavoptions_pa$conditional.x) {
      var_idx <- var_idx[pt_1$exo[var_idx] == 0L]
    }
    # theta parameterization: the residual variances of the ordered outcomes
    # are fixed for identification
    if (fit@Model@parameterization == "theta") {
      var_idx <- var_idx[!pt_1$lhs[var_idx] %in% lav_sam_outcome_names(fit)]
    }
    pts$free[var_idx] <- max(pts$free) + seq_along(var_idx)
    # reset any stale bounds (a fixed parameter has lower == its fixed
    # value whenever the partable carries bounds columns; see the same
    # fix in lav_pt_subset_sm())
    if (!is.null(pts$lower)) {
      pts$lower[var_idx] <- -Inf
    }
    if (!is.null(pts$upper)) {
      pts$upper[var_idx] <- +Inf
    }

    # set 'ustart' values for free FIT.PA parameter to NA
    pts$ustart[pts$free > 0L] <- as.numeric(NA)

    pts <- lav_pt_complete(pts)

    extra_id <- integer(0L)
  } # global

  # fit structural model
  if (lav_verbose()) {
    cat("Fitting the structural part ... \n")
  }
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    if (gamma_flag) {
      nacov <- step1$Gamma.eta
    } else {
      nacov <- NULL
    }
    fit_pa <- tryCatch(
      lavaan::lavaan(pts,
        sample_cov  = step1$VETA,
        sample_mean = step1$EETA,
        sample_nobs = nobs_1,
        nacov       = nacov,
        slot_options = lavoptions_pa,
        verbose     = FALSE
      ),
      error = function(e) e
    )
    if (inherits(fit_pa, "error")) {
      # the corrected two-step STRUCTURAL test (Satorra-Bentler via Gamma.eta)
      # could not be computed for this structural model (eg a bi-factor
      # measurement model, whose VETA jacobian is not conformable here). For
      # se = twostep / twostep.robust / naive the FINAL SEs do not depend on
      # this FIT.PA fit, so degrade gracefully: refit with the standard
      # (uncorrected) structural test. For se = local / local.nt the SEs ARE
      # read from this fit, so we cannot silently degrade -> re-raise.
      if (gamma_flag &&
          lavoptions$se %in% c("twostep", "twostep.robust",
                               "twostep.huber.white", "naive")) {
        lavoptions_pa$test <- "standard"
        fit_pa <- lavaan::lavaan(pts,
          sample_cov  = step1$VETA,
          sample_mean = step1$EETA,
          sample_nobs = nobs_1,
          nacov       = nacov,
          slot_options = lavoptions_pa,
          verbose     = FALSE
        )
        lav_msg_warn(gettext(
          "the two-step corrected structural test could not be computed for
           this model (eg a bi-factor measurement model); the standard
           (uncorrected) structural test is reported instead."))
      } else {
        lav_msg_stop(gettextf(
          "the structural model could not be fitted: %s",
          conditionMessage(fit_pa)))
      }
    }
  } else {
    fit_pa <- lavaan::lavaan(
      model = pts,
      slot_data = fit@Data,
      slot_sample_stats = fit@SampleStats,
      slot_options = lavoptions_pa,
      verbose = FALSE
    )
  }
  if (lav_verbose()) {
    cat("Fitting the structural part ... done.\n")
  }

  # check that the structural part is identified from the latent moments
  # alone: in the SAM approach the structural model is estimated from the
  # (estimated) latent variable moments, so it cannot borrow identification
  # from the measurement part (eg a non-recursive system without
  # instruments may 'fit' in sem() but has more structural parameters than
  # latent moments). Without this check the step-2 vcov machinery fails
  # cryptically further down.
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    pa_df <- fit_pa@test[[1]]$df
    if (!is.null(pa_df) && !is.na(pa_df) && pa_df < 0L) {
      lav_msg_stop(gettextf(
        "the structural part of the model is not identified: it has more
         free parameters than there are (estimated) latent variable moments
         (df = %d). In the SAM approach the structural model must be
         identified from the latent variable moments alone. Consider
         simplifying the structural part, or using sem() instead.", pa_df))
    }
  }

  # the corrected adjusted structural tests (Hayakawa 2018): the unbiased
  # estimator of tr(UGamma^2) needs the casewise rows of Gamma.eta (the
  # influence contributions of the cases to the latent moments, built in
  # step 1c), which take the place of the raw data (see lav_test_hayakawa.R).
  # Computed afterwards, so that the structural fit itself stays the regular
  # (moments-only) fit; the resulting entries are added to FIT.PA@test in
  # the order the tests were requested.
  if (length(corrected_tests) > 0L) {
    fit_pa <- lav_sam_step2_corrected_test(
      fit_pa = fit_pa, step1 = step1,
      corrected_tests = corrected_tests, requested_tests = requested_tests
    )
  }

  # which parameters from PTS do we wish to fill in:
  # - all 'free' parameters
  # - :=, <, > (if any)
  # - and NOT element with user=3 (add.exo.cov = TRUE, extra.int.idx)
  pts_idx <- which((pts$free > 0L | (pts$op %in% c(":=", "<", ">"))) &
    !pts$user == 3L)

  # find corresponding rows in PT
  pts2 <- as.data.frame(pts, stringsAsFactors = FALSE)
  pt_idx <- lav_pt_map_id_p1_in_p2(pts2[pts_idx, ], pt_1,
    exclude_nonpar = FALSE
  )
  # fill in
  mean_trans <- lav_sam_step2_mean_trans(fit_pa = fit_pa, step1 = step1)
  pts_est <- fit_pa@ParTable$est
  for (tr in mean_trans) {
    pts_est[tr$row] <- pts_est[tr$row] + sum(pts_est[tr$reg_idx] * tr$mean_x)
  }
  pt_1$est[pt_idx] <- pts_est[pts_idx]

  # create step2.free.idx
  p2_idx <- seq_along(pt_1$lhs) %in% pt_idx & pt_1$free > 0 # no def!
  step2_free_idx <- step1$PT.free[p2_idx]

  # add 'step' column in PT
  pt_1$step <- rep(1L, length(pt_1$lhs))
  pt_1$step[seq_along(pt_1$lhs) %in% reg_idx] <- 2L
  # global: these intercepts are estimated in step 2, but they are still
  # parameters of the measurement model (for the output)
  pt_1$step[int_step2_idx] <- 1L
  # global: the variances of the exogenous latent variables that were removed
  # from reg_idx are part of the structural model; if they are fixed (eg
  # std.lv = TRUE), show them in the output (as the local approach does);
  # if they are free, they are step 1 parameters
  if (length(struc_extra_idx) > 0L) {
    pt_1$step[struc_extra_idx[pt_1$free[struc_extra_idx] == 0L]] <- 2L
  }

  # local: the intercepts and thresholds of the indicators are based on the
  # latent means of step 1; the full model may imply other latent means
  int_setup <- NULL
  if (sam_method %in% c("local", "fsr", "cfsr")) {
    int_setup <- lav_sam_int_setup(
      fit = fit, step1 = step1, pt_1 = pt_1, fit_pa = fit_pa,
      pts_est = pts_est
    )
  }
  pt_step1 <- pt_1
  if (!is.null(int_setup)) {
    pt_1$est <- int_setup$new
  }

  # the defined parameters may depend on the estimates of both steps
  pt_1 <- lav_sam_step2_def(pt_1 = pt_1, fit = fit)
  lav_sam_step2_check_con(pt_1 = pt_1, step2_idx = pt_idx)

  step2 <- list(
    FIT.PA = fit_pa, PT = pt_1, reg.idx = reg_idx,
    step2.free.idx = step2_free_idx, extra.id = extra_id,
    pt.idx = pt_idx, pts.idx = pts_idx,
    # the same as PT, but with the intercepts of step 1
    PT.step1 = pt_step1, int = int_setup, mean.trans = mean_trans
  )

  step2
}

# the rows of the parameters that are used in the expressions in the rows idx
# (:= and constraints), also by way of other defined parameters
lav_sam_step2_used <- function(pt_1 = NULL, idx = integer(0L)) {
  def_idx <- which(pt_1$op == ":=")
  vars <- function(i) {
    all.vars(parse(text = c(if (pt_1$op[i] != ":=") pt_1$lhs[i], pt_1$rhs[i])))
  }
  lapply(idx, function(i) {
    names <- vars(i)
    repeat {
      new <- unlist(lapply(def_idx[pt_1$lhs[def_idx] %in% names], vars))
      if (all(new %in% names)) {
        break
      }
      names <- union(names, new)
    }
    which(nzchar(pt_1$plabel) &
          (pt_1$label %in% names | pt_1$plabel %in% names))
  })
}

# the values of the defined parameters, given the estimates of both steps; they
# belong to step 2 if they depend on a parameter of the structural part
lav_sam_step2_def <- function(pt_1 = NULL, fit = NULL) {
  def_idx <- which(pt_1$op == ":=")
  if (length(def_idx) == 0L) {
    return(pt_1)
  }
  x <- pt_1$est[match(seq_len(max(pt_1$free)), pt_1$free)]
  pt_1$est[def_idx] <- as.numeric(fit@Model@def.function(x))
  used <- lav_sam_step2_used(pt_1 = pt_1, idx = def_idx)
  struc_flag <- vapply(used, function(i) any(pt_1$step[i] == 2L), logical(1L))
  pt_1$step[def_idx[struc_flag]] <- 2L
  pt_1
}

# a constraint that involves parameters of both steps can not be imposed (for an
# inequality constraint, this is not a problem if the estimates satisfy it);
# (for the intercepts, see lav_sam_int_solve())
#
# step2_idx: the rows of the parameters that are estimated in step 2
lav_sam_step2_check_con <- function(pt_1 = NULL, step2_idx = integer(0L)) {
  par_flag <- pt_1$free > 0L & !pt_1$op %in% c("~1", "|")
  both_steps <- function(idx) {
    length(unique(idx[par_flag[idx]] %in% step2_idx)) > 1L
  }

  # the same label
  shared <- unique(pt_1$free[par_flag & duplicated(pt_1$free)])
  shared <- shared[vapply(shared, function(k) both_steps(which(pt_1$free == k)),
                          logical(1L))]
  bad <- pt_1$label[match(shared, pt_1$free)]

  con_idx <- which(pt_1$op %in% c("==", "<", ">"))
  used <- lav_sam_step2_used(pt_1 = pt_1, idx = con_idx)
  con_idx <- con_idx[vapply(used, both_steps, logical(1L))]
  par_idx <- which(nzchar(pt_1$plabel))
  values <- as.list(pt_1$est[par_idx])
  names(values) <- pt_1$plabel[par_idx]
  lab_idx <- which(nzchar(pt_1$label) & (nzchar(pt_1$plabel) | pt_1$op == ":="))
  values[pt_1$label[lab_idx]] <- pt_1$est[lab_idx]
  for (i in con_idx) {
    text <- paste(pt_1$lhs[i], pt_1$op[i], pt_1$rhs[i])
    if (pt_1$op[i] == "==" || !isTRUE(eval(parse(text = text), values))) {
      bad <- c(bad, text)
    }
  }
  if (length(bad) > 0L) {
    lav_msg_stop(gettextf(
      "sam() estimates the measurement part and the structural part in two
       separate steps; constraints (or equal labels) that involve parameters of
       both parts are not available: %s.", lav_msg_view(bad, log_sep = "none")))
  }
  invisible(NULL)
}

# conditional.x = TRUE: a latent variable that does not depend on the covariates
# has free regressions on the covariates in the structural part only (see
# lav_pt_subset_sm()); its mean (the intercept of the full model) is the
# intercept plus the regression coefficients times the means of the covariates
#
# returns a list with, for each of these intercepts, the row in the parameter
# table of FIT.PA (row), the rows of the regressions (reg_idx), and the means
lav_sam_step2_mean_trans <- function(fit_pa = NULL, step1 = NULL) {
  mean_x <- attr(step1$VETA, "mean.x")
  if (!fit_pa@Model@conditional.x || is.null(mean_x)) {
    return(list())
  }
  pts <- fit_pa@ParTable
  extra_idx <- which(pts$op == "~" & pts$user == 3L & pts$free > 0L)
  out <- lapply(which(pts$op == "~1"), function(i) {
    reg_idx <- extra_idx[pts$lhs[extra_idx] == pts$lhs[i] &
                         pts$block[extra_idx] == pts$block[i]]
    list(row = i, reg_idx = reg_idx,
         mean_x = unname(mean_x[[pts$block[i]]][pts$rhs[reg_idx]]))
  })
  out[vapply(out, function(x) length(x$reg_idx) > 0L, logical(1L))]
}

# the same transformation, for a matrix with the free parameters of FIT.PA in
# the rows (unconstrained numbering)
lav_sam_step2_mean_trans_rows <- function(x, fit_pa = NULL,
                                          mean_trans = list()) {
  free <- fit_pa@ParTable$free
  if (fit_pa@Model@ceq.simple.only) {
    free[free > 0L] <- seq_len(sum(free > 0L))
  }
  for (tr in mean_trans) {
    if (free[tr$row] > 0L) {
      x[free[tr$row], ] <- x[free[tr$row], ] +
        drop(tr$mean_x %*% x[free[tr$reg_idx], , drop = FALSE])
    }
  }
  x
}

# global SAM: which intercepts (and thresholds) of the measurement part must
# be estimated again in step 2?
#
# In a measurement block, the mean (or intercept) of a latent variable is
# fixed to zero by default, and the intercepts of the indicators are their
# means. In the joint model, the same latent variable has a nonzero mean if it
# depends on a variable with a nonzero mean (eg a covariate, an observed
# mediator, or a latent variable with a free mean). The intercepts of step 1
# do not belong to this parameterization: if they are kept, the regression
# coefficients have to reproduce the wrong means. Therefore, they are
# free parameters in step 2 too (and only the factor loadings and the residual
# (co)variances are fixed). If the mean of the latent variable is a free
# parameter, nothing needs to be done.
#
# returns the row numbers of the parameter table
lav_sam_global_int_idx <- function(fit = NULL, pt_1 = NULL,
                                   reg_idx = integer(0L), mm_fit = list()) {
  block_values <- lav_pt_block_values(pt_1)
  lv_mean <- lav_sam_lv_mean_implied(fit = fit, pt_1 = pt_1, mm_fit = mm_fit)
  pt_group <- pt_1$group
  if (is.null(pt_group)) {
    pt_group <- rep.int(1L, length(pt_1$lhs))
  }
  # loadings that are not fixed to zero
  nonzero <- pt_1$free > 0L | is.na(pt_1$ustart) | pt_1$ustart != 0
  int_flag <- pt_1$op %in% c("~1", "|") & pt_1$free > 0L

  out <- integer(0L)
  for (b in seq_along(block_values)) {
    if (length(lv_mean[[b]]) == 0L) {
      next
    }
    in_block <- pt_1$block == block_values[b]
    # their indicators (two levels: the intercept of an indicator on both
    # levels is part of the between block)
    ind_names <- unique(pt_1$rhs[in_block & nonzero & pt_1$op == "=~" &
                                 pt_1$lhs %in% lv_mean[[b]]])
    # (and the thresholds of the ordered outcomes)
    ind_names <- union(ind_names,
                       intersect(lv_mean[[b]], lav_sam_outcome_names(fit)))
    out <- c(out, which(int_flag & pt_1$lhs %in% ind_names &
                        pt_group == pt_group[which(in_block)[1L]]))
  }
  out <- setdiff(out, reg_idx)
  if (length(out) == 0L) {
    return(out)
  }

  # add the intercepts that are connected with them by equality constraints
  # (eg in the other groups)
  eq_idx <- which(pt_1$op == "==")
  eq_rows <- lapply(eq_idx, function(i) {
    labels <- all.vars(parse(text = c(pt_1$lhs[i], pt_1$rhs[i])))
    which(int_flag & (pt_1$plabel %in% labels | pt_1$label %in% labels))
  })
  repeat {
    new <- which(int_flag & pt_1$free %in% pt_1$free[out])
    new <- c(new, unlist(eq_rows[vapply(eq_rows, function(x) any(x %in% out),
                                        logical(1L))]))
    new <- setdiff(new, c(out, reg_idx))
    if (length(new) == 0L) {
      break
    }
    out <- c(out, new)
  }

  sort.int(out)
}

# the latent variables (per block) with a nonzero mean in the joint model that
# is not due to their own intercept, but to the variables (or the latent
# variables) that they depend on; the latent responses of the ordered outcomes
# (see lav_sam_outcome_names()) are treated in the same way: their thresholds
# play the role of the intercepts of the indicators
lav_sam_lv_mean_implied <- function(fit = NULL, pt_1 = NULL, mm_fit = list()) {
  lavpta <- fit@pta
  block_values <- lav_pt_block_values(pt_1)
  # loadings and regressions that are not fixed to zero
  nonzero <- pt_1$free > 0L | is.na(pt_1$ustart) | pt_1$ustart != 0
  # (categorical data) blocks that are conditional on the exogenous
  # covariates: the thresholds of step 1 already are those for x = 0
  condx_flag <- any(vapply(mm_fit, function(x) x@Model@conditional.x,
                           logical(1L)))
  y_names <- lav_sam_outcome_names(fit)
  if (length(y_names) > 0L) {
    condx_flag <- fit@Model@conditional.x
  }
  lapply(seq_along(block_values), function(b) {
    in_block <- pt_1$block == block_values[b]
    lv_names <- unique(pt_1$lhs[in_block & pt_1$op %in% c("=~", "<~")])
    lv_names <- union(lv_names, intersect(y_names, pt_1$lhs[in_block]))
    pt_b <- pt_1[c("lhs", "op", "rhs", "block", "free", "ustart", "est",
                   "exo")]
    if (condx_flag) {
      rm_idx <- which(in_block & pt_1$op == "~" &
                      pt_1$rhs %in% lavpta$vnames$ov.x[[b]])
      pt_b <- lapply(pt_b, function(x) {
        if (length(rm_idx) > 0L) x[-rm_idx] else x
      })
    }
    mean_names <- lav_sam_lv_mean_nonzero(
      pt_1 = pt_b, block = block_values[b],
      lv_names = unique(c(lv_names, pt_b$rhs[pt_b$op == "~"]))
    )
    from <- c(pt_1$rhs, pt_1$lhs)
    to <- c(pt_1$lhs, pt_1$rhs)
    edge <- c(in_block & nonzero & pt_1$op == "~" &
                !(condx_flag & pt_1$rhs %in% lavpta$vnames$ov.x[[b]]),
              in_block & nonzero & pt_1$op == "=~")
    lv_names[lv_names %in% to[edge & from %in% mean_names] &
      !lv_names %in% pt_1$lhs[in_block & pt_1$op == "~1" & pt_1$free > 0L]]
  })
}

# sampling weights: the sum of the weights is not always an integer, but the
# sample size of the structural fit is. Rescale Gamma.eta, so that
# Gamma.eta / nobs is the covariance matrix of the latent moments
lav_sam_gamma_eta_nobs <- function(gamma_eta = NULL, fit = NULL) {
  if (length(fit@Data@sampling.weights) == 0L) {
    return(gamma_eta)
  }
  for (g in seq_along(gamma_eta)) {
    nobs <- fit@SampleStats@nobs[[g]]
    if (!is.null(gamma_eta[[g]])) {
      gamma_eta[[g]] <- gamma_eta[[g]] * (round(nobs) / nobs)
    }
  }
  gamma_eta
}

# the Satorra-Bentler family of structural tests a local SAM model can
# report (all driven by Gamma.eta as the NACOV of the latent moments)
lav_sam_sb_family <- c(
  "satorra.bentler", "mean.var.adjusted", "scaled.shifted",
  "mean.var.adjusted.corrected", "scaled.shifted.corrected"
)
# the members that need the casewise rows of Gamma.eta (Hayakawa 2018)
lav_sam_corrected_tests <- c(
  "mean.var.adjusted.corrected", "scaled.shifted.corrected"
)

# is a corrected adjusted test requested, either through test = (already
# canonical) or through struc_args = list(test = )?
lav_sam_corrected_test_flag <- function(test = NULL, struc_test = NULL) {
  if (!is.null(struc_test)) {
    struc_test <- lav_test_rename(struc_test)
  }
  any(c(test, struc_test) %in% lav_sam_corrected_tests)
}

# add the corrected adjusted structural tests to FIT.PA (single group only):
# the unbiased tr(UGamma^2) estimator reads the casewise rows of Gamma.eta
# (step1$Gamma.eta.rows). When the rows are not available for this setting,
# the corrected tests are dropped with a warning (the other requested tests
# are reported as usual).
lav_sam_step2_corrected_test <- function(fit_pa = NULL, step1 = NULL,
                                         corrected_tests = character(0L),
                                         requested_tests = character(0L)) {
  rows <- NULL
  if (length(step1$Gamma.eta.rows) > 0L) {
    rows <- step1$Gamma.eta.rows[[1]]
  }
  test_c <- NULL
  if (is.null(rows) || !is.matrix(rows)) {
    lav_msg_warn(gettextf(
      "the corrected adjusted tests (%s) need the casewise contributions
       to Gamma.eta, which are not available for this model (eg se =
       \"local.nt\", or a setting without casewise influence); they are not
       reported.", paste(dQuote(corrected_tests, q = FALSE),
                         collapse = ", ")))
  } else {
    test_c <- tryCatch(
      lav_test_sb(lavobject = fit_pa, test = corrected_tests,
                  gamma_rows = rows),
      error = function(e) e
    )
    if (inherits(test_c, "error")) {
      lav_msg_warn(gettextf(
        "the corrected adjusted tests (%1$s) could not be computed for the
         structural model: %2$s",
        paste(dQuote(corrected_tests, q = FALSE), collapse = ", "),
        conditionMessage(test_c)))
      test_c <- NULL
    }
  }
  if (is.null(test_c)) {
    return(fit_pa)
  }

  # @test: "standard" first, then the requested tests in their order
  keep <- unique(c("standard", requested_tests))
  opts_pa <- fit_pa@Options # the (moments-only) options of the fit
  fit_pa@test <- lav_sam_test_merge(fit_pa@test, test_c, keep)
  fit_pa@Options$test <- names(fit_pa@test)

  # the baseline (independence) model too, so that the scaled fit indices
  # (cfi.scaled, ...) based on the corrected test are available: refit it on
  # the latent moments (as lav_sam_struc_fit_object() does) and apply the
  # same correction
  if (!is.null(fit_pa@baseline$partable) && !is.null(fit_pa@baseline$test)) {
    test_base <- tryCatch({
      meanstr <- fit_pa@Model@meanstructure
      fit_base <- lavaan::lavaan(
        model = fit_pa@baseline$partable,
        sample.cov = step1$VETA,
        sample.mean = if (meanstr) step1$EETA else NULL,
        sample.nobs = as.list(unlist(fit_pa@SampleStats@nobs)),
        nacov = step1$Gamma.eta,
        slot_options = opts_pa
      )
      lav_test_sb(lavobject = fit_base, test = corrected_tests,
                  gamma_rows = rows)
    }, error = function(e) NULL)
    if (!is.null(test_base)) {
      fit_pa@baseline$test <-
        lav_sam_test_merge(fit_pa@baseline$test, test_base, keep)
    }
  }
  fit_pa
}

# merge the entries of test_new (by name) into test_old, and return the
# entries named in keep (in that order), ignoring names that are absent
lav_sam_test_merge <- function(test_old = list(), test_new = list(),
                               keep = character(0L)) {
  for (nm in setdiff(names(test_new), "standard")) {
    test_old[[nm]] <- test_new[[nm]]
  }
  test_old[keep[keep %in% names(test_old)]]
}
