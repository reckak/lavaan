# tests for conditional.x = TRUE: the results are compared with an
# independent computation (that does not use any lavaan code), with a fit to
# data in which the rows are replicated, or with conditional.x = FALSE
library(lavaan)

near <- function(x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)),
            all(is.finite(y)), all(abs(x - y) < tol))
}

# stops with a message that contains 'text'
fails <- function(expr, text) {
  msg <- tryCatch({
    expr
    ""
  }, error = function(e) gsub("\\s+", " ", conditionMessage(e)))
  stopifnot(grepl(text, msg, fixed = TRUE))
}

# the parameters of the conditional model (not the moments of x)
par_cond <- function(fit, x = c("z1", "z2")) {
  tab <- parameterEstimates(fit, ci = FALSE)
  tab <- tab[!tab$lhs %in% x, ]
  if (is.null(tab$group)) tab$group <- 1L
  tab[order(tab$group, tab$op, tab$lhs, tab$rhs), c("est", "se")]
}

## data --------------------------------------------------------------------

set.seed(1)
n <- 240
z1 <- rexp(n)
z2 <- 0.4 * z1 + rnorm(n)
f <- 0.5 * z1 - 0.3 * z2 + rnorm(n)
Data <- data.frame(
  z1 = z1, z2 = z2,
  y1 = 1 + f + rnorm(n),
  y2 = 0.8 * f + 0.4 * z1 + rnorm(n),
  y3 = -1 + 1.2 * f + rexp(n),
  y4 = 0.7 * f + rnorm(n),
  w = rexp(n) + 0.1,
  k = sample(1:3, n, TRUE),
  cl = rep(1:40, 6),
  id = seq_len(n),
  g = rep(1:2, c(140, 100))
)
Rep <- Data[rep(seq_len(n), Data$k), ]
model <- "f =~ y1 + y2 + y3 + y4
          f ~ z1 + z2"

## sampling weights and clusters: ML ---------------------------------------

# casewise loglikelihood of the model (given z1 and z2)
ref_logl <- function(par, data) {
  lambda <- c(1, par[1:3])
  mu <- outer(par[4] * data$z1 + par[5] * data$z2, lambda)
  mu <- sweep(mu, 2, par[11:14], "+")
  sigma <- par[10] * tcrossprod(lambda) + diag(par[6:9])
  res <- as.matrix(data[paste0("y", 1:4)]) - mu
  -0.5 * (4 * log(2 * pi) + log(det(sigma)) +
            rowSums((res %*% solve(sigma)) * res))
}

# numerical first derivatives (one column per parameter)
ref_grad <- function(fun, par, h = 1e-4) {
  sapply(seq_along(par), function(j) {
    e <- replace(numeric(length(par)), j, h)
    (8 * (fun(par + e) - fun(par - e)) -
       (fun(par + 2 * e) - fun(par - 2 * e))) / (12 * h)
  })
}

# loglikelihood, sum of the scores, and the robust standard errors
ref_ml <- function(par, data, wt, cluster = NULL) {
  score <- wt * ref_grad(function(p) ref_logl(p, data), par)
  hess <- ref_grad(function(p) {
    colSums(wt * ref_grad(function(q) ref_logl(q, data), p))
  }, par)
  meat <- if (is.null(cluster)) {
    crossprod(score)
  } else {
    nc <- length(unique(cluster))
    crossprod(rowsum(score, cluster)) * nc / (nc - 1)
  }
  list(logl = sum(wt * ref_logl(par, data)), score = colSums(score),
       se = sqrt(diag(solve(hess) %*% meat %*% solve(hess))),
       se0 = sqrt(diag(solve(-hess))))
}

wt <- Data$w / sum(Data$w) * n
args <- list(model, Data, estimator = "MLR", conditional.x = TRUE)
for (extra in list(list(sampling.weights = "w"),
                   list(cluster = "cl"),
                   list(sampling.weights = "w", cluster = "cl"))) {
  fit <- do.call(sem, c(args, extra))
  ref <- ref_ml(
    coef(fit), Data,
    wt = if (is.null(extra$sampling.weights)) rep(1, n) else wt,
    cluster = if (!is.null(extra$cluster)) Data$cl
  )
  near(logLik(fit), ref$logl, 1e-6)
  near(ref$score, rep(0, 14), 0.01)
  near(sqrt(diag(vcov(fit))) / ref$se, rep(1, 14), 1e-4)
}

# all the results are those of conditional.x = FALSE
same_as_uncond <- function(..., tol = 0.01, measures = character(0L)) {
  fit <- lapply(c(TRUE, FALSE), function(condx) {
    sem(..., data = Data, conditional.x = condx, meanstructure = TRUE,
        baseline.conditional.x.free.slopes = FALSE)
  })
  near(as.matrix(par_cond(fit[[1]])), as.matrix(par_cond(fit[[2]])), 1e-3)
  fm <- sapply(fit, fitMeasures, c("chisq", "baseline.chisq", measures))
  near(fm[, 1], fm[, 2], tol)
  invisible(fit)
}
robust <- c("chisq.scaled", "baseline.chisq.scaled")
for (extra in list(list(sampling.weights = "w"),
                   list(cluster = "cl"),
                   list(sampling.weights = "w", cluster = "cl",
                        group = "g", group.equal = "loadings",
                        sampling.weights.normalization = "group"),
                   list(sampling.weights = "w", group = "g"))) {
  fits <- do.call(same_as_uncond, c(list(model, estimator = "MLR",
                                         measures = robust), extra))
}
do.call(same_as_uncond, list(model, estimator = "ML", se = "standard",
                             information = "expected", test = "standard",
                             sampling.weights = "w"))
do.call(same_as_uncond, list(model, estimator = "MLF", cluster = "cl",
                             sampling.weights = "w"))

# comparison of models, scores
fit1 <- fits
fit0 <- lapply(c(TRUE, FALSE), function(condx) {
  sem("f =~ y1 + c(a, b)*y2 + c(a, b)*y3 + y4
       f ~ z1 + z2", Data, estimator = "MLR", sampling.weights = "w",
      group = "g", conditional.x = condx, meanstructure = TRUE)
})
near(lavTestLRT(fit1[[1]], fit0[[1]])[2, "Chisq diff"],
     lavTestLRT(fit1[[2]], fit0[[2]])[2, "Chisq diff"], 1e-3)
near(colSums(lavScores(fit1[[1]])), rep(0, 28), 0.01)

## sampling weights: replicated rows ---------------------------------------

# frequency weights are the same as a fit to the replicated rows
same_as_rep <- function(..., data = Data, rep_data = Rep) {
  fit <- sem(..., data = data, conditional.x = TRUE, sampling.weights = "k",
             sampling.weights.normalization = "none",
             sampling.weights.type = "frequency")
  ref <- sem(..., data = rep_data, conditional.x = TRUE)
  near(as.matrix(par_cond(fit)), as.matrix(par_cond(ref)), 1e-5)
  if (fit@test[[1]]$test != "none") {
    near(unlist(lapply(fit@test, `[[`, "stat")),
         unlist(lapply(ref@test, `[[`, "stat")), 1e-4)
  }
}
for (est in c("MLM", "MLMV", "WLS")) {
  same_as_rep(model, estimator = est)
}
same_as_rep(model, estimator = "MLM", group = "g")
same_as_rep(model, estimator = "GLS", se = "robust.sem", test = "standard")
same_as_rep(model, estimator = "ULS", se = "robust.sem",
            test = "satorra.bentler")
same_as_rep(model, estimator = "ML", se = "standard",
            test = "browne.residual.adf")

# correlation structures
same_as_rep(model, estimator = "WLS", correlation = TRUE)
same_as_rep(model, estimator = "ML", se = "robust.sem",
            test = "satorra.bentler", correlation = TRUE)

# ordered data
cut3 <- function(y) findInterval(y, quantile(y, c(0.3, 0.7))) + 1L
Ord <- Data
Ord[c("y1", "y2", "y3")] <- lapply(Data[c("y1", "y2", "y3")], cut3)
RepOrd <- Ord[rep(seq_len(n), Ord$k), ]
model3 <- "f =~ y1 + y2 + y3
           f ~ z1"
same_as_rep(model3, estimator = "WLSMV", ordered = c("y1", "y2", "y3"),
            data = Ord, rep_data = RepOrd)
same_as_rep(model3, estimator = "PML", ordered = c("y1", "y2", "y3"),
            test = "none", data = Ord, rep_data = RepOrd)
# (missing values: the univariate likelihoods are part of the objective)
MissOrd <- Ord
MissOrd$y1[seq(1, n, 7)] <- NA
MissOrd$y3[seq(2, n, 9)] <- NA
same_as_rep(model3, estimator = "PML", ordered = c("y1", "y2", "y3"),
            test = "none", missing = "available.cases", data = MissOrd,
            rep_data = MissOrd[rep(seq_len(n), MissOrd$k), ])
fits <- NULL

## clusters: clusters of identical rows ------------------------------------

# the clustered standard errors of the replicated rows are those of the
# (design) weights, apart from the factor G / (G - 1)
for (extra in list(
  list(se = "robust.sem", test = "satorra.bentler", correlation = TRUE),
  list(estimator = "ULS", se = "robust.sem", test = "satorra.bentler",
       correlation = TRUE)
)) {
  args <- c(list(model, conditional.x = TRUE), extra)
  fit <- do.call(sem, c(args, list(data = Data, sampling.weights = "k",
                                   sampling.weights.normalization = "none")))
  ref <- do.call(sem, c(args, list(data = Rep, cluster = "id")))
  near(coef(fit), coef(ref), 1e-5)
  near(par_cond(fit)$se * sqrt(n / (n - 1)), par_cond(ref)$se, 1e-5)
  near(fit@test[[2]]$scaling.factor * n / (n - 1),
       ref@test[[2]]$scaling.factor, 1e-5)
}

# the Gamma matrix (with clusters) does not depend on missing = "ml"
fits <- lapply(c("listwise", "ml"), function(missing) {
  sem(model, Data, estimator = "MLR", conditional.x = TRUE, cluster = "cl",
      missing = missing)
})
near(lavInspect(fits[[1]], "gamma"), lavInspect(fits[[2]], "gamma"), 1e-4)

# not available
fails(sem(model, Data, estimator = "MLM", conditional.x = TRUE,
          sampling.weights = "w", cluster = "cl"),
      "not available (yet) for clustered data")
fails(sem(model, Data, conditional.x = TRUE, sampling.weights = "w",
          test = "peba4_ug_rls"),
      "not available if conditional_x = TRUE")

## lavInspect(, "cov.all") --------------------------------------------------

# the marginal covariance matrix of the observed variables, the covariates
# and the latent variables: the same as with conditional.x = FALSE
same_cov_all <- function(...) {
  fits <- lapply(c(TRUE, FALSE), function(condx) {
    sem(..., conditional.x = condx, se = "none", test = "none")
  })
  for (what in c("cov.all", "cor.all")) {
    v <- lapply(fits, lavInspect, what, drop_list_single_group = FALSE)
    stopifnot(identical(lapply(v[[1]], dimnames), lapply(v[[2]], dimnames)))
    near(unlist(v[[1]]), unlist(v[[2]]), 1e-3)
    v <- lapply(fits, lavTech, what)
    near(unlist(v[[1]]), unlist(v[[2]]), 1e-3)
  }
  invisible(fits)
}
fits <- same_cov_all("f =~ y1 + y2 + y3
                      y4 ~ f + z1
                      f ~ z1 + z2
                      w ~~ w", Data, group = "g")
# cov.ov is conditional on the covariates
v <- lavInspect(fits[[1]], "cov.all")[[2]]
y <- c("y1", "y2", "y3", "y4", "w")
z <- c("z1", "z2")
near(lavInspect(fits[[1]], "cov.ov")[[2]][y, y],
     v[y, y] - v[y, z] %*% solve(v[z, z], v[z, y]), 1e-8)

# two levels: different covariates in the two groups, and a covariate of
# both levels
Demo <- Demo.twolevel
Demo$g <- ifelse(Demo$cluster %% 2 == 0, "a", "b")
same_cov_all("group: a
              level: 1
                fw =~ y1 + y2 + y3
                fw ~ x1
              level: 2
                fb =~ y1 + y2 + y3
                fb ~ w1
              group: b
              level: 1
                fw =~ y1 + y2 + y3
                fw ~ x1 + x2
              level: 2
                fb =~ y1 + y2 + y3
                fb ~ w1 + w2", Demo, cluster = "cluster", group = "g")
same_cov_all("level: 1
                fw =~ y1 + y2 + y3
                fw ~ x1
              level: 2
                fb =~ y1 + y2 + y3
                fb ~ w1 + x1", Demo, cluster = "cluster")

# ordered variables: the covariances of the latent responses, scaled by delta
for (par in c("delta", "theta")) {
  fit <- sem("f =~ c(a, a)*y1 + c(b, b)*y2 + c(d, d)*y3
              y4 ~ f + z1
              f ~ z1", Ord, ordered = c("y1", "y2", "y3"), group = "g",
             group.equal = "thresholds", parameterization = par,
             estimator = "ULSMV", se = "none", test = "none")
  est <- lavInspect(fit, "est")[[2]]
  y <- c("y1", "y2", "y3", "y4")
  a <- solve(diag(2) - est$beta) # f, y4
  # columns: the disturbances of f and y4, and the errors of y1, y2 and y3
  load <- rbind(cbind(est$delta[1:3] * (est$lambda[1:3, ] %*% a),
                      diag(est$delta[1:3])),
                cbind(a, matrix(0, 2, 3)))
  gamma <- rbind(est$delta[1:3] * (est$lambda[1:3, ] %*% a), a) %*% est$gamma
  v_z <- var(Ord$z1[Ord$g == 2])
  joint <- cbind(rbind(load, 0), rbind(gamma, 1))
  phi <- matrix(0, 6, 6)
  phi[1:2, 1:2] <- est$psi
  phi[3:5, 3:5] <- est$theta[1:3, 1:3]
  phi[6, 6] <- v_z
  v <- joint %*% phi %*% t(joint)
  nm <- c("y1", "y2", "y3", colnames(est$beta), "z1")
  near(lavInspect(fit, "cov.all")[[2]][nm, nm], v, 1e-8)
  near(diag(lavInspect(fit, "cor.all")[[2]]), rep(1, 6), 1e-8)
}

## lavInspect(): two-level models with several groups ------------------------

# (group.label: the first group of the syntax is the first group of the data)
two_groups <- "group: a
               level: 1
                 fw =~ y1 + y2 + y3
                 fw ~ x1
               level: 2
                 fb =~ y1 + y2 + y3
                 fb ~ w1
               group: b
               level: 1
                 fw =~ y1 + y2 + y3
                 fw ~ x1 + x2
               level: 2
                 fb =~ y1 + y2 + y3
                 fb ~ w1 + w2"
Miss <- Demo
Miss$y1[seq(1, 2500, 9)] <- NA
Miss$y2[seq(1, 2500, 14)] <- NA
within <- list(a = c("y1", "y2", "y3", "x1"),
               b = c("y1", "y2", "y3", "x1", "x2"))
fit <- sem(two_groups, Miss, cluster = "cluster", group = "g",
           group.label = c("a", "b"), missing = "ml",
           se = "none", test = "none", baseline = FALSE)
for (g in c("a", "b")) {
  obs <- !is.na(Miss[Miss$g == g, within[[g]]])
  v <- lavInspect(fit, "coverage")[[g]]
  stopifnot(identical(dimnames(v), list(within[[g]], within[[g]])))
  near(v, crossprod(obs) / nrow(obs), 1e-12)
  v <- lavInspect(fit, "patterns")[[g]]
  freq <- table(apply(obs + 0L, 1, paste, collapse = ""))
  stopifnot(identical(colnames(v), within[[g]]))
  near(freq[apply(v + 0L, 1, paste, collapse = "")],
       lavInspect(fit, "patterns_freq")[[g]], 1e-12)
  v <- lavInspect(fit, "patterns_stats")[[g]]
  stopifnot(all(vapply(v, function(x) all(names(x$mean) %in% within[[g]]), NA)))
}
# complete data, with and without conditional.x = TRUE; one element per group
fits <- lapply(c(TRUE, FALSE), function(condx) {
  sem(two_groups, Demo, cluster = "cluster", group = "g",
      group.label = c("a", "b"),
      conditional.x = condx, se = "none", test = "none", baseline = FALSE)
})
v <- lapply(fits, lavInspect, "sampstat_2l")
stopifnot(identical(names(v[[1]]), names(v[[2]])))
near(unlist(v[[1]]), unlist(v[[2]]), 1e-12)
stopifnot(identical(colnames(lavInspect(fits[[1]], "patterns")$b),
                    c("y1", "y2", "y3")),
          identical(colnames(lavInspect(fits[[2]], "patterns")$b),
                    within$b))
for (what in c("coverage", "th_idx", "wls_est", "wls_v", "wls_vd")) {
  for (fit in fits) {
    stopifnot(setequal(names(lavInspect(fit, what)), c("a", "b")))
  }
}

## lavInspect(): the sample statistics of two-level models -------------------

# the conditional statistics as a function of the moments of the two levels
# (within: y1, y2, y3 and nx[1] covariates; between: the same with nx[2]); the
# within-level intercepts are added to the between-level intercepts
cond_stats <- function(stat, nx) {
  out <- list()
  for (l in 1:2) {
    p <- 3 + nx[l]
    v <- matrix(0, p, p)
    v[lower.tri(v, TRUE)] <- stat[p + seq_len(p * (p + 1) / 2)]
    v <- v + t(v) - diag(diag(v))
    x <- 3 + seq_len(nx[l])
    slopes <- v[1:3, x, drop = FALSE] %*% solve(v[x, x])
    res <- v[1:3, 1:3] - slopes %*% v[x, 1:3, drop = FALSE]
    out[[l]] <- list(int = stat[1:3] - drop(slopes %*% stat[x]),
                     slopes = slopes, cov = res[lower.tri(res, TRUE)])
    stat <- stat[-seq_len(p + p * (p + 1) / 2)]
  }
  out[[2]]$int <- out[[2]]$int + out[[1]]$int
  out[[1]]$int[] <- 0
  unlist(lapply(out, function(x) c(rbind(x$int, t(x$slopes)), x$cov)))
}
nx <- list(a = c(1, 1), b = c(2, 2))
stopifnot(setequal(names(lavInspect(fits[[1]], "wls_obs")), names(nx)),
          setequal(names(lavInspect(fits[[1]], "gamma")), names(nx)))
for (g in c("a", "b")) {
  # the moments, and their Gamma matrix, with conditional.x = FALSE
  stat <- lavInspect(fits[[2]], "wls_obs")[[g]]
  gamma <- unclass(lavInspect(fits[[2]], "gamma")[[g]])
  jac <- sapply(seq_along(stat), function(i) {
    h <- replace(numeric(length(stat)), i, 1e-5)
    (cond_stats(stat + h, nx[[g]]) - cond_stats(stat - h, nx[[g]])) / 2e-5
  })
  near(lavInspect(fits[[1]], "wls_obs")[[g]], cond_stats(stat, nx[[g]]), 1e-10)
  v <- lavInspect(fits[[1]], "gamma")[[g]]
  near(v, jac %*% gamma %*% t(jac), 1e-6)
  stopifnot(identical(rownames(v),
                      lavInspect(fits[[1]], "delta_rownames")[[g]]),
            identical(v, lavInspect(fits[[1]], "sampstat_nacov")[[g]]))
}
stopifnot(identical(rownames(v)[c(1:4, 15:17)],
                    c("y1~1", "y1~x1", "y1~x2", "y2~1", "y3~~y3", "y1~1",
                      "y1~w1")))
# U and Gamma: the eigenvalues of U Gamma do not depend on conditional.x
fits <- lapply(c(TRUE, FALSE), function(condx) {
  sem(two_groups, Demo, cluster = "cluster", group = "g",
      group.label = c("a", "b"), conditional.x = condx, estimator = "MLR",
      se = "none", information = "expected", baseline = FALSE)
})
df <- fitMeasures(fits[[1]], "df")
v <- sapply(fits, function(fit) {
  sort(Re(eigen(lavInspect(fit, "ugamma"))$values), decreasing = TRUE)[1:df]
})
near(v[, 1], v[, 2], 1e-3)
stopifnot(identical(dim(lavInspect(fits[[1]], "ufromugamma")),
                    dim(lavInspect(fits[[1]], "ugamma"))))
# (satorra.2000 uses the same matrices)
v <- sapply(c(TRUE, FALSE), function(condx) {
  fits <- lapply(c("y1 + y2 + y3", "a*y1 + a*y2 + y3"), function(fb) {
    sem(paste("level: 1
                 fw =~ y1 + y2 + y3
                 fw ~ x1
               level: 2
                 fb =~", fb, "
                 fb ~ w1"), Demo, cluster = "cluster", conditional.x = condx,
        estimator = "MLR")
  })
  lavTestLRT(fits[[1]], fits[[2]], method = "satorra.2000")[2, "Chisq diff"]
})
near(v[1], v[2], 1e-3 * v[2])

# ordered variables: the names of the statistics (y4: within level only)
Demo$o1 <- as.integer(Demo$y1 > 0)
fit <- sem("level: 1
              fw =~ o1 + y2 + y3 + y4
              fw ~ x1
            level: 2
              fb =~ o1 + y2 + y3
              fb ~ w1", Demo[Demo$cluster <= 40, ], cluster = "cluster",
           ordered = "o1", estimator = "WLSMV", se = "none", test = "none")
stopifnot(identical(rownames(lavInspect(fit, "gamma")),
                    rownames(lavInspect(fit, "delta"))))
v <- setNames(lavInspect(fit, "wls_est"), rownames(lavInspect(fit, "gamma")))
v <- list(v[1:18], v[-(1:18)])
est <- lavInspect(fit, "est")
# (the within-level variance of the latent response of o1 is one)
d <- c(o1 = 1 / sqrt(est[[1]]$psi[1, 1] + 1), y2 = 1, y3 = 1, y4 = 1)
near(v[[1]][c("o1|t1", "y3~1")], c(d[1] * est[[2]]$tau, 0), 1e-8)
near(v[[1]][5], est[[1]]$nu["y4", 1], 1e-8)
near(v[[2]][c("o1~1", "y2~1", "y3~1")], est[[2]]$nu, 1e-8)
for (l in 1:2) {
  y <- rownames(est[[l]]$lambda)
  load <- d[y] * est[[l]]$lambda[, 1]
  near(v[[l]][paste0(y, c("~x1", "~w1")[l])], load * est[[l]]$gamma[1, 1], 1e-8)
  cov_y <- est[[l]]$psi[1, 1] * tcrossprod(load) + d[y]^2 * est[[l]]$theta
  near(v[[l]][c("y2~~y2", "y3~~y3", "o1~~y2", "o1~~y3", "y2~~y3")],
       cov_y[cbind(c(2, 3, 1, 1, 2), c(2, 3, 2, 3, 3))], 1e-8)
}

## the header of a message: every form of a call -----------------------------

fit <- cfa("f =~ y1 + a*y2 + a*y3 + y4", Data)
header <- function(expr) {
  msg <- NULL
  withCallingHandlers(expr, warning = function(w) {
    msg <<- c(msg, sub("\\(\\):.*", "", conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
  msg
}
calls <- alist(
  modindices(fit),
  lavaan::modindices(fit),
  get("modindices")(fit),
  match.fun("modindices")(fit),
  (modindices)(fit),
  (function(x) modindices(x))(fit),
  list(modindices)[[1]](fit),
  list(modindices = modindices)$modindices(fit),
  do.call(modindices, list(fit)),
  do.call("modindices", list(fit)),
  lapply(list(fit), modindices),
  lapply(list(modindices), do.call, list(fit))
)
for (x in calls) {
  stopifnot(identical(header(eval(x)), "lavaan->modindices"))
}
# a name that is given by the user
fun <- modindices
stopifnot(identical(header(fun(fit)), "lavaan->fun"),
          identical(header(lapply(list(modindices), function(h) h(fit))),
                    "lavaan->h"))
