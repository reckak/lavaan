# tests for two-level models: the results are compared with an independent
# computation (that does not use any lavaan code), or with a rule
library(lavaan)

near <- function(x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)),
            all(is.finite(y)), all(abs(x - y) < tol))
}

quiet <- suppressWarnings

# stops with a message that contains 'text'
fails <- function(expr, text) {
  msg <- tryCatch({
    expr
    ""
  }, error = function(e) gsub("\\s+", " ", conditionMessage(e)))
  stopifnot(grepl(text, msg, fixed = TRUE))
}

# numerical first derivatives
ref_grad <- function(fun, par, h = 1e-4) {
  vapply(seq_along(par), function(j) {
    e <- replace(numeric(length(par)), j, h)
    (fun(par + e) - fun(par - e)) / (2 * h)
  }, numeric(1L))
}

# loglikelihood of two-level data: every cluster is one normal vector (without
# the missing values)
ref_logl <- function(data, id, mu, sigma_w, sigma_b) {
  y <- as.matrix(data)
  sum(vapply(split(seq_len(nrow(y)), id), function(idx) {
    n <- length(idx)
    v <- kronecker(sigma_w, diag(n)) + kronecker(sigma_b, matrix(1, n, n))
    e <- as.numeric(sweep(y[idx, , drop = FALSE], 2, mu))
    ok <- !is.na(e)
    r <- chol(v[ok, ok])
    -0.5 * (sum(ok) * log(2 * pi) + 2 * sum(log(diag(r))) +
              sum(backsolve(r, e[ok], transpose = TRUE)^2))
  }, numeric(1L)))
}

y <- paste0("y", 1:3)
saturated <- "y1 ~~ y1 + y2 + y3 \n y2 ~~ y2 + y3 \n y3 ~~ y3 \n"
two_level <- function(within, between) {
  paste("level: 1 \n", within, "\n level: 2 \n", between, "\n")
}

## a saturated level: the maximum of the likelihood -------------------------

Data <- Demo.twolevel[Demo.twolevel$cluster <= 60, ]
set.seed(1)
Mis <- Data
Mis[y] <- lapply(Mis[y], function(x) replace(x, runif(length(x)) < 0.1, NA))
Two <- rbind(cbind(Data, g = 1), cbind(Mis, g = 2))
Two$cluster <- Two$cluster + 1000 * Two$g

factor_1 <- "f =~ y1 + y2 + y3 \n y1 ~~ 0.5*y1 \n"
factor_2 <- "f =~ y1 + y2 + y3 \n y1 ~~ 0.05*y1 \n"
unvech <- function(x) {
  s <- matrix(0, 3, 3)
  s[lower.tri(s, TRUE)] <- x
  s[upper.tri(s)] <- t(s)[upper.tri(s)]
  s
}
# loglikelihood as a function of the free parameters (one level with a factor,
# and fixed residual variance of y1; the other level is saturated)
own_logl <- function(par, data, factor_level) {
  s1 <- par[3] * tcrossprod(c(1, par[1:2])) +
    diag(c(c(0.5, 0.05)[factor_level], par[4:5]))
  s2 <- unvech(par[6:11])
  if (factor_level == 1) {
    ref_logl(data[y], data$cluster, par[12:14], s1, s2)
  } else {
    ref_logl(data[y], data$cluster, par[12:14], s2, s1)
  }
}
own_par <- function(fit, factor_level, group = 1) {
  b <- (group - 1) * 2
  est <- lavInspect(fit, "est")
  a <- est[[b + factor_level]]
  s <- est[[b + 3 - factor_level]]$theta
  c(a$lambda[2:3, 1], a$psi, diag(a$theta)[2:3], s[lower.tri(s, TRUE)],
    est[[b + 2]]$nu)
}
# the derivatives are zero for all the parameters, and the chi-square is the
# likelihood ratio statistic
max_check <- function(fit, data, factor_level, tol = 1e-02) {
  data <- if (is.data.frame(data)) list(data) else data
  h1 <- lavInspect(fit, "h1")
  logl <- vapply(seq_along(data), function(g) {
    par <- own_par(fit, factor_level[g], g)
    fun <- function(p) own_logl(p, data[[g]], factor_level[g])
    # in units of the standard errors (about 0.1): much less than 1
    near(ref_grad(fun, par), 0 * par, 0.25)
    b <- (g - 1) * 2
    c(fun(par), ref_logl(data[[g]][y], data[[g]]$cluster, h1[[b + 2]]$mean,
                         h1[[b + 1]]$cov, h1[[b + 2]]$cov))
  }, numeric(2L))
  near(fitMeasures(fit, "logl"), sum(logl[1, ]), 1e-05)
  near(fitMeasures(fit, "chisq"), 2 * sum(logl[2, ] - logl[1, ]), tol)
}
fit_1 <- function(model, data = Data, ...) {
  sem(model, data, cluster = "cluster", baseline = FALSE,
      fit.by.level = FALSE, ...)
}
between_sat <- two_level(factor_1, saturated)
within_sat <- two_level(saturated, factor_2)
fit_b <- fit_1(between_sat, estimator = "MLR")
max_check(fit_b, Data, 1)
fit_w <- fit_1(within_sat, se = "none")
max_check(fit_w, Data, 2)
fit_em <- fit_1(between_sat, optim.method = "em", se = "none")
max_check(fit_em, Data, 1)
# the EM algorithm alone, without the last step by nlminb
fit <- fit_1(between_sat, optim.method = "em", se = "none",
             em.args = list(nlminb_handoff = FALSE))
near(fitMeasures(fit, "chisq"), fitMeasures(fit_em, "chisq"), 1e-02)
fit <- fit_1(between_sat, Mis, missing = "ml", se = "none")
max_check(fit, Mis, 1)
fit <- fit_1(paste("group: 1 \n", between_sat, "group: 2 \n", within_sat),
             Two, group = "g", missing = "ml", se = "none")
max_check(fit, list(Data, Two[Two$g == 2, ]), 1:2)
# all the parameters are free: the same solution and standard errors
free <- fit_1(between_sat, estimator = "MLR", optim.fix.saturated = FALSE)
near(coef(fit_b), coef(free), 1e-03)
near(parTable(fit_b)$se, parTable(free)$se, 1e-03)
near(fitMeasures(fit_b, c("chisq", "chisq.scaled")),
     fitMeasures(free, c("chisq", "chisq.scaled")), 1e-03)
# the covariates are fixed: the conditional and the joint model are the same
with_x <- two_level("f =~ y1 + y2 + y3 \n f ~ x1", saturated)
near(fitMeasures(fit_1(with_x, conditional.x = TRUE, se = "none"), "chisq"),
     fitMeasures(fit_1(with_x, conditional.x = FALSE, se = "none"), "chisq"),
     1e-03)
# a level without free parameters is not saturated
fixed <- two_level("y1 ~~ y1 + 0.2*y2 + 0.2*y3 \n y2 ~~ 1*y2 + 0.2*y3
                    y3 ~~ 1*y3 \n y1 ~~ 1*y1", saturated)
fit <- fit_1(fixed, se = "none")
fun <- function(p) {
  ref_logl(Data[y], Data$cluster, p[7:9],
           matrix(0.2, 3, 3) + diag(0.8, 3), unvech(p[1:6]))
}
s <- lavInspect(fit, "est")[[2]]
near(ref_grad(fun, c(s$theta[lower.tri(s$theta, TRUE)], s$nu)), rep(0, 9), 0.25)
# both levels are saturated: the h1 estimates, no iterations
fit <- fit_1(two_level(saturated, saturated), se = "none")
near(fitMeasures(fit, c("chisq", "df")), c(0, 0), 1e-06)
near(lavInspect(fit, "implied")[[2]]$cov, lavInspect(fit, "h1")[[2]]$cov, 1e-08)

# nested models, nearly singular covariance matrix at the between level: the
# larger model never has a larger chi-square
set.seed(1)
id <- rep(1:40, each = 5)
f <- rnorm(200) + rnorm(40, 0, 0.6)[id]
Sing <- as.data.frame(lapply(1:4, function(i) {
  f * (0.6 + 0.1 * i) + rnorm(40, 0, 0.2)[id] + rnorm(200)
}))
names(Sing) <- paste0("y", 1:4)
Sing$cluster <- id
sat_4 <- paste(saturated, "y4 ~~ y1 + y2 + y3 + y4")
small <- quiet(fit_1(two_level("fw =~ y1 + y2 + y3 + y4",
                               "fb =~ y1 + y2 + y3 + y4"), Sing, se = "none"))
large <- quiet(fit_1(two_level("fw =~ y1 + y2 + y3 + y4", sat_4), Sing,
                     se = "none"))
stopifnot(fitMeasures(large, "logl") > fitMeasures(small, "logl") - 1e-04,
          quiet(lavTestLRT(small, large))[2, "Chisq diff"] >= 0)

# the (scaled) test statistic of a single level is that of the model where the
# other level is saturated
within <- "fw =~ y1 + y2 + y3 \n y1 ~~ 0.5*y1"
between <- "fb =~ y1 + y2 + y3 \n y1 ~~ 0.05*y1"
measures <- c("chisq", "df", "chisq.scaled", "chisq.scaling.factor")
fit <- sem(two_level(within, between), Data, cluster = "cluster",
           estimator = "MLR")
own <- list(two_level(within, saturated), two_level(saturated, between))
for (level in 1:2) {
  near(fitMeasures(fit, measures, level = level),
       fitMeasures(fit_1(own[[level]], estimator = "MLR"), measures), 1e-03)
}

## ordered variables: lavInspect() and lavResiduals() -----------------------

# the element of a vector of statistics of one group with this name (the
# first one: within level, the last one: between level)
by_name <- function(x, name, level) {
  x <- x[names(x) %in% name]
  if (length(x) == 0L) NA else as.numeric(x[if (level == 1) 1 else length(x)])
}
# the statistics of one level as they are used by the estimator, in the format
# of lavInspect(, "sampstat"); 'fixed': the within variance of the ordered
# variables, or zero for differences
from_wls <- function(stat, y, x, level, th, fixed = 1) {
  ordered <- grepl("^o", y)
  value <- function(name, other = 0) {
    out <- by_name(stat, name, level)
    if (is.na(out)) other else out
  }
  out <- list(
    cov = outer(seq_along(y), seq_along(y), Vectorize(function(i, j) {
      if (level == 1 && i == j && ordered[i]) return(fixed)
      value(c(paste0(y[i], "~~", y[j]), paste0(y[j], "~~", y[i])))
    })),
    mean = vapply(paste0(y, "~1"), function(nm) {
      # the mean of a variable of both levels is a statistic of level 2
      # (the first one with this name is a fixed zero)
      if (level == 1 && nm != "y4~1") 0 else by_name(stat, nm, 2)
    }, 0),
    th = if (level == 1) 0 * th else stat[match(names(th), names(stat))]
  )
  if (length(x)) {
    out$slopes <- outer(y, x, Vectorize(function(a, b) {
      value(paste0(a, "~", b))
    }))
  }
  out
}

Ord <- Demo.twolevel[Demo.twolevel$cluster <= 40, ]
Ord$o1 <- as.integer(Ord$y1 > 0)
Ord$o2 <- as.integer(cut(Ord$y2, c(-Inf, -0.5, 0.5, Inf)))
Ord$g <- ifelse(Ord$cluster <= 20, "a", "b")
fit_ord <- function(model, ...) {
  quiet(sem(model, Ord, cluster = "cluster", ordered = c("o1", "o2"),
            estimator = "WLSMV", ...))
}
ord_check <- function(fit, y, x = list(NULL, NULL),
                      th = c("o1|t1" = 0, "o2|t1" = 0, "o2|t2" = 0)) {
  obs <- lavInspect(fit, "sampstat", drop.list.single.group = FALSE)
  res <- lavInspect(fit, "resid", drop.list.single.group = FALSE)
  as_list <- function(x) if (is.list(x)) x else list(x)
  wls_obs <- as_list(lavInspect(fit, "wls.obs"))
  wls_est <- as_list(lavInspect(fit, "wls.est"))
  names_g <- as_list(lavInspect(fit, "delta.rownames"))
  condx <- length(unlist(x)) > 0L
  nms <- c("cov", "mean", "th", "slopes")
  if (condx) nms <- c("res.cov", "res.int", "res.th", "res.slopes")
  same <- all.equal(lavInspect(fit, "h1", drop.list.single.group = FALSE), obs)
  stopifnot(isTRUE(same), length(obs) == 2L * length(wls_obs))
  for (b in seq_along(obs)) {
    g <- (b + 1) %/% 2
    l <- 2 - b %% 2
    want <- from_wls(setNames(wls_obs[[g]], names_g[[g]]), y[[l]], x[[l]], l,
                     th)
    diff <- from_wls(setNames(wls_obs[[g]] - wls_est[[g]], names_g[[g]]),
                     y[[l]], x[[l]], l, th, fixed = 0)
    for (i in seq_along(want)) {
      near(obs[[b]][[nms[i]]], want[[i]], 1e-10)
      near(res[[b]][[nms[i]]], diff[[i]], 1e-10)
    }
    stopifnot(identical(rownames(obs[[b]][[nms[1]]]), y[[l]]),
              identical(names(obs[[b]][[nms[2]]]), y[[l]]),
              identical(names(res[[b]][[nms[3]]]), names(th)),
              identical(colnames(res[[b]][[nms[4]]]), x[[l]]))
  }
}

y_w <- c("o1", "o2", "y3", "y4")
y_b <- c("o1", "o2", "y3")
within <- "fw =~ o1 + o2 + y3 + y4"
between <- "fb =~ o1 + o2 + y3"
fit <- fit_ord(two_level(within, between))
ord_check(fit, list(y_w, y_b))
stat <- lavInspect(fit, "sampstat")

# the implied moments, in the scale of the statistics (within variances of 1),
# from the estimates (theta parameterization)
implied_check <- function(fit, tol = 1e-10) {
  est <- lavInspect(fit, "est", drop.list.single.group = FALSE)
  est <- lapply(est, function(m) {
    total <- if (is.null(m$beta)) diag(ncol(m$psi)) else
      solve(diag(ncol(m$psi)) - m$beta)
    list(m = m, sigma = m$lambda %*% total %*% m$psi %*% t(total) %*%
           t(m$lambda) + m$theta)
  })
  implied <- fitted(fit)
  cov_ov <- lavInspect(fit, "cov.ov")
  cov_all <- lavInspect(fit, "cov.all")
  th <- lavInspect(fit, "th")
  for (b in seq_along(est)) {
    w <- est[[b - (b + 1) %% 2]]$sigma
    scale <- ifelse(grepl("^o", rownames(w)), 1 / sqrt(diag(w)), 1)
    v <- rownames(est[[b]]$sigma)
    scale <- scale[match(v, rownames(w))]
    own <- est[[b]]$sigma * outer(scale, scale)
    near(implied[[b]]$cov[v, v], own, tol)
    near(cov_ov[[b]][v, v], own, tol)
    f <- colnames(est[[b]]$m$psi)
    near(cov_all[[b]][v, f], scale * est[[b]]$m$lambda %*%
           lavInspect(fit, "cov.lv")[[b]][f, f], tol)
    if (b %% 2 == 0) {
      tau <- est[[b]]$m$tau
      tau <- tau * scale[match(sub("[|].*", "", rownames(tau)), v)]
      near(implied[[b]]$th, tau, tol)
      near(th[[b]], tau, tol)
    }
  }
}
implied_check(fit)
# saturated at both levels: the sample statistics
both <- fit_ord(two_level("fw =~ o1 + o2 + y3", between))
for (l in 1:2) for (i in c("cov", "mean", "th")) {
  near(fitted(both)[[l]][[i]], lavInspect(both, "sampstat")[[l]][[i]], 1e-05)
}

# the first stage for o1: the (univariate) loglikelihood by numerical
# integration has its maximum at these values
x_grid <- seq(-6, 6, 0.1)
w_grid <- dnorm(x_grid) * 0.1
uni_logl <- function(par) {
  p1 <- pnorm(par[1] - sqrt(par[2]) * x_grid)
  sum(vapply(split(Ord$o1, Ord$cluster), function(o) {
    log(sum(w_grid * p1^sum(o == 0) * (1 - p1)^sum(o == 1)))
  }, numeric(1L)))
}
near(ref_grad(uni_logl, c(stat[[2]]$th["o1|t1"], stat[[2]]$cov[1, 1])),
     c(0, 0), 0.05)
near(lavInspect(fit, "icc"),
     c(diag(stat[[2]]$cov) / (diag(stat[[1]]$cov)[1:3] + diag(stat[[2]]$cov)),
       0), 1e-10)
near(lavInspect(fit, "th_nox")[[2]], stat[[2]]$th, 1e-10)
# standardized residuals: the residual divided by its standard error; the
# standard errors belong to the elements with the same name in the matrix
std <- lavResiduals(fit, type = "raw", se = TRUE, acov = TRUE)
for (l in 1:2) {
  se <- std[[l]]$cov.se
  pairs <- which(lower.tri(se), arr.ind = TRUE)
  ab <- paste0(colnames(se)[pairs[, 2]], "~~", rownames(se)[pairs[, 1]],
               if (l == 2) ".l2")
  near(se[pairs]^2, diag(std$acov)[match(ab, colnames(std$acov))], 1e-10)
  near(std[[l]]$cov.z[pairs] * se[pairs], std[[l]]$cov[pairs], 2e-03)
  # SRMR (the variances of the ordered variables have no residuals)
  r <- lavResiduals(fit)[[l]]
  p <- nrow(r$cov)
  near(r$summary["srmr", "cov"],
       sqrt(sum(r$cov[lower.tri(r$cov, TRUE)]^2) / (p * (p + 1) / 2)), 1e-10)
}
# the information matrix of h1: the (diagonal) weight matrix
info <- lavInspect(fit, "h1.information")
stopifnot(identical(rownames(info), lavInspect(fit, "delta.rownames")),
          identical(unname(as.matrix(unclass(info))),
                    unname(as.matrix(unclass(lavInspect(fit, "wls.v"))))))
fails(lavInspect(fit, "h1.information.first.order"), "not available")
fails(lavInspect(fit, "ranef"), "not available")

# covariates: the statistics are conditional on the covariates
# (one ordered variable: faster)
y_w <- c("o1", "y3", "y4")
y_b <- c("o1", "y3")
fit <- fit_ord(two_level("fw =~ o1 + y3 + y4 \n fw ~ x1 + x2",
                         "fb =~ o1 + y3 \n fb ~ w1"))
ord_check(fit, list(y_w, y_b), th = c("o1|t1" = 0),
          x = list(c("x1", "x2"), "w1"))
stat <- lavInspect(fit, "sampstat")
near(stat[[1]]$cov.x, cov(Ord[c("x1", "x2")]) * (nrow(Ord) - 1) / nrow(Ord),
     1e-10)
near(stat[[2]]$mean.x, mean(Ord$w1[!duplicated(Ord$cluster)]), 1e-10)
# the intraclass correlation is not conditional
total <- lapply(stat, function(s) {
  diag(s$res.cov + s$res.slopes %*% s$cov.x %*% t(s$res.slopes))
})
near(lavInspect(fit, "icc"),
     c(total[[2]] / (total[[1]][1:2] + total[[2]]), 0, 0, 0), 1e-10)
fails(lavInspect(fit, "th_nox"), "not available for two-level models")
near(lavResiduals(fit)[[1]]$res.slopes,
     lavInspect(fit, "resid")[[1]]$res.slopes *
       outer(1 / sqrt(diag(stat[[1]]$res.cov)), sqrt(diag(stat[[1]]$cov.x))),
     1e-10)
# all the residuals of level 2 together: the intercept of o1 is fixed at zero
r <- lavResiduals(fit)[[2]]
near(r$summary["srmr", "total"],
     sqrt(mean(c(r$res.cov[lower.tri(r$res.cov, TRUE)], r$res.int["y3"],
                 r$res.th, r$res.slopes)^2)), 1e-10)
# thresholds of continuous variables: minus the intercept, as in the model
near(fit@h1$implied$res.th[[2]], c(stat[[2]]$res.th, -stat[[2]]$res.int["y3"]),
     1e-10)

# several groups
model <- two_level("fw =~ o1 + o2 + y3", between)
fit <- fit_ord(paste("group: a \n", model, "group: b \n", model), group = "g",
               integration.ngh = 7)
ord_check(fit, rep(list(c("o1", "o2", "y3")), 2))
implied_check(fit)
stopifnot(length(lavInspect(fit, "h1.information")) == 2L,
          length(lavResiduals(fit)) == 4L)

## one level: h1.information ------------------------------------------------

# DWLS: the inverse of the variances (the diagonal of Gamma) of the thresholds
# and the polychoric correlations
HS <- HolzingerSwineford1939
HS[paste0("x", 1:4)] <- lapply(HS[paste0("x", 1:4)], cut, 3, labels = FALSE)
fit <- cfa("f =~ x1 + x2 + x3 + x4", HS, ordered = TRUE)
info <- lavInspect(fit, "h1.information")
near(info, diag(1 / diag(lavInspect(fit, "gamma"))), 1e-08)
stopifnot(identical(colnames(info), colnames(lavInspect(fit, "gamma"))))

## one level: cov.all, cor.all ----------------------------------------------

# the covariances of the items with the factors, if the scaling factors (delta)
# are not one: the scaled loadings times the covariances of the factors
set.seed(1)
n <- 1000
g <- rep(1:2, n / 2)
f1 <- rnorm(n, 0, g)
f2 <- 0.5 * f1 + rnorm(n)
Ord1 <- as.data.frame(lapply(1:6, function(i) {
  findInterval(0.8 * (if (i < 4) f1 else f2) + rnorm(n), c(-1, 0, 1))
}))
names(Ord1) <- paste0("u", 1:6)
Ord1$g <- g
for (parameterization in c("delta", "theta")) {
  fit <- cfa("f1 =~ u1 + u2 + u3 \n f2 =~ u4 + u5 + u6 \n f2 ~ f1", Ord1,
             ordered = TRUE, group = "g", parameterization = parameterization,
             group.equal = c("loadings", "thresholds"))
  est <- lavInspect(fit, "est")[[2]]
  phi <- solve(diag(2) - est$beta) %*% est$psi %*% t(solve(diag(2) - est$beta))
  cov_yf <- est$delta[, 1] * est$lambda %*% phi
  stopifnot(any(abs(est$delta[, 1] - 1) > 0.1))
  near(lavInspect(fit, "cov.all")[[2]][1:6, 7:8], cov_yf, 1e-10)
  near(lavInspect(fit, "cov.all")[[2]][7:8, 1:6], t(cov_yf), 1e-10)
  sigma <- lavInspect(fit, "cov.ov")[[2]]
  near(lavInspect(fit, "cor.all")[[2]][1:6, 7:8],
       cov_yf / sqrt(outer(diag(sigma), diag(phi))), 1e-10)
}

## the saturated model, nearly singular covariance matrices ------------------

# complete data and clusters of equal size: the maximum of the loglikelihood,
# with positive semidefinite covariance matrices (S = LL')
own_h1 <- function(data, id) {
  data <- as.matrix(data)
  p <- ncol(data)
  n <- nrow(data)
  nj <- length(unique(id))
  size <- n / nj
  means <- rowsum(data, id) / size
  ss_w <- crossprod(data - means[match(id, rownames(means)), ])
  ss_b <- size * crossprod(sweep(means, 2, colMeans(means)))
  low <- lower.tri(diag(p), TRUE)
  parts <- function(x) {
    l_w <- l_b <- matrix(0, p, p)
    l_w[low] <- x[seq_len(sum(low))]
    l_b[low] <- x[-seq_len(sum(low))]
    w <- tcrossprod(l_w)
    list(l_w = l_w, l_b = l_b, w = w, v = w + size * tcrossprod(l_b))
  }
  minus_2_logl <- function(x) {
    s <- parts(x)
    n * p * log(2 * pi) + (n - nj) * log(det(s$w)) + nj * log(det(s$v)) +
      sum(solve(s$w) * ss_w) + sum(solve(s$v) * ss_b)
  }
  gradient <- function(x) {
    s <- parts(x)
    w1 <- solve(s$w)
    v1 <- solve(s$v)
    g_w <- (n - nj) * w1 - w1 %*% ss_w %*% w1
    g_v <- nj * v1 - v1 %*% ss_b %*% v1
    c((2 * (g_w + g_v) %*% s$l_w)[low], (2 * size * g_v %*% s$l_b)[low])
  }
  fit <- lapply(c(0.2, 0.5, 1), function(s) {
    nlminb(c(t(chol(ss_w / n))[low], (s * t(chol(ss_w / n)))[low]),
           minus_2_logl, gradient,
           control = list(rel.tol = 1e-13, iter.max = 2000, eval.max = 4000))
  })
  -min(vapply(fit, `[[`, numeric(1L), "objective")) / 2
}
logl_h1 <- function(fit) fit@h1$logl$loglik
small_model <- two_level("fw =~ y1 + y2 + y3 + y4", "fb =~ y1 + y2 + y3 + y4")
Sing_2 <- NULL
for (seed in 1:4) {
  set.seed(seed)
  id <- rep(1:50, each = 5)
  f <- rnorm(250) + rnorm(50, 0, 0.5)[id]
  y4 <- as.data.frame(lapply(1:4, function(i) f + rnorm(250)))
  names(y4) <- paste0("y", 1:4)
  data <- cbind(y4, cluster = id + 100 * seed, g = seed)
  Sing_2 <- rbind(Sing_2, data)
  fit <- quiet(fit_1(small_model, data, do.fit = FALSE))
  # (twice the loglikelihood is on the scale of the chi-square)
  near(2 * logl_h1(fit), 2 * own_h1(y4, id), 1e-03)
  stopifnot(min(eigen(lavInspect(fit, "h1")[[2]]$cov)$values) > -1e-10)
}
# several groups
Sing_2 <- Sing_2[Sing_2$g < 3, ]
fit <- quiet(fit_1(paste("group: 1 \n", small_model, "group: 2 \n",
                         small_model), Sing_2, group = "g", do.fit = FALSE))
near(2 * logl_h1(fit), 2 * sum(vapply(split(Sing_2, Sing_2$g), function(d) {
  own_h1(d[1:4], d$cluster)
}, numeric(1L))), 1e-03)

# missing values: the loglikelihood does not increase in the direction of the
# gradient, if this is a direction with positive semidefinite matrices
set.seed(1)
data <- Sing_2[Sing_2$g == 1, c(paste0("y", 1:3), "cluster")]
data[y] <- lapply(data[y], function(x) replace(x, runif(length(x)) < 0.1, NA))
fit <- quiet(fit_1(two_level("fw =~ y1 + y2 + y3", "fb =~ y1 + y2 + y3"), data,
                   missing = "ml", do.fit = FALSE))
h1 <- lavInspect(fit, "h1")
at <- function(mu, w, b) ref_logl(data[y], data$cluster, mu, w, b)
best <- at(h1[[2]]$mean, h1[[1]]$cov, h1[[2]]$cov)
near(logl_h1(fit), best, 1e-06)
vech <- function(s) s[lower.tri(s, TRUE)]
x <- c(h1[[2]]$mean, vech(h1[[1]]$cov), vech(h1[[2]]$cov))
g <- ref_grad(function(x) at(x[1:3], unvech(x[4:9]), unvech(x[10:15])), x,
              h = 1e-05)
half <- function(s) (s + diag(diag(s))) / 2
step <- function(size) {
  b <- eigen(h1[[2]]$cov + size * half(unvech(g[10:15])), symmetric = TRUE)
  at(h1[[2]]$mean + size * g[1:3],
     h1[[1]]$cov + size * half(unvech(g[4:9])),
     b$vectors %*% (pmax(b$values, 0) * t(b$vectors)))
}
stopifnot(vapply(10^(-6:-1), step, numeric(1L)) < best + 5e-04)
