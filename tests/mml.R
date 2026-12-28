# tests for estimator = "MML": the marginal likelihood is compared with an
# independent computation (that does not use any lavaan code)
library(lavaan)

near <- function(x, y, tol) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(as.numeric(x) - as.numeric(y)) < tol))
}

## independent computation -------------------------------------------------

# the marginal loglikelihood of a model with one factor, with a dense grid
# instead of Gauss-Hermite quadrature. Each element of 'items' has the values
# (y), the intercept/regression part for each case (m), the loading (l), and
# the thresholds (tau; residual variance 1), or the residual variance (v);
# 'mf' and 'vf' are the mean (for each case) and the variance of the factor;
# 'wt' are the weights of the cases (NULL: the casewise loglikelihoods)
ref_logl <- function(items, mf, vf, cdf = pnorm, step = 0.4, wt = 1) {
  node <- seq(-6, 6, by = step)
  n <- length(items[[1]]$y)
  logf <- matrix(dnorm(node, log = TRUE) + log(step), n, length(node),
                 byrow = TRUE)
  f <- outer(rep_len(mf, n), sqrt(vf) * node, "+")
  for (item in items) {
    m <- rep_len(item$m, n) + item$l * f
    if (is.null(item$tau)) {
      logf <- logf + dnorm(item$y, m, sqrt(item$v), log = TRUE)
    } else {
      cuts <- c(-Inf, item$tau, Inf)
      logf <- logf + log(pmax(cdf(cuts[item$y + 1] - m) -
                                cdf(cuts[item$y] - m), 1e-300))
    }
  }
  top <- apply(logf, 1, max)
  logl <- top + log(rowSums(exp(logf - top)))
  if (is.null(wt)) logl else sum(wt * logl)
}

## data --------------------------------------------------------------------

cut3 <- function(y, cuts = c(-0.7, 0.6)) findInterval(y, cuts) + 1L
set.seed(1)
n <- 300
x <- rnorm(n)
f <- 0.5 * x + rnorm(n)
Data <- data.frame(
  x = x,
  u1 = cut3(f + rnorm(n)),
  u2 = cut3(0.8 * f + rnorm(n)),
  u3 = cut3(1.2 * f + rnorm(n)),
  y4 = 0.3 + 0.9 * f + rnorm(n, sd = 0.8),
  g = rep(1:2, c(200, 100))
)
u <- c("u1", "u2", "u3")

# the thresholds of an item
tau <- function(est, item) est[paste0(item, "|t", 1:2)]

## logLik(), AIC() and BIC() ------------------------------------------------

# the ordered items, and a numeric item
fit <- cfa("f =~ u1 + u2 + u3 + y4", Data, ordered = u, estimator = "MML",
           se = "none")
est <- coef(fit)
logl <- ref_logl(list(
  list(y = Data$u1, m = 0, l = 1, tau = tau(est, "u1")),
  list(y = Data$u2, m = 0, l = est["f=~u2"], tau = tau(est, "u2")),
  list(y = Data$u3, m = 0, l = est["f=~u3"], tau = tau(est, "u3")),
  list(y = Data$y4, m = est["y4~1"], l = est["f=~y4"], v = est["y4~~y4"])
), mf = 0, vf = est["f~~f"])
# (the error of the quadrature with 21 nodes is about 0.02)
near(logLik(fit), logl, 0.05)
near(AIC(fit), -2 * logl + 2 * 12, 0.1)
near(BIC(fit), -2 * logl + log(n) * 12, 0.1)

## convergence --------------------------------------------------------------

# the gradient is checked on the scale of the other estimators (divided by the
# number of cases): a solution is accepted, also with a covariate
model <- "f =~ u1 + u2 + u3; f ~ x"
fit_x <- sem(model, Data, ordered = u, estimator = "MML")
stopifnot(lavInspect(fit_x, "converged"),
          max(abs(lavInspect(fit_x, "optim")$dx)) < 1e-05)
# it is a maximum of the independent marginal likelihood
ref_x <- function(est) {
  ref_logl(list(
    list(y = Data$u1, m = 0, l = 1, tau = tau(est, "u1")),
    list(y = Data$u2, m = 0, l = est["f=~u2"], tau = tau(est, "u2")),
    list(y = Data$u3, m = 0, l = est["f=~u3"], tau = tau(est, "u3"))
  ), mf = est["f~x"] * Data$x, vf = est["f~~f"])
}
num_grad <- function(fun, x, h = 1e-03) {
  vapply(seq_along(x), function(j) {
    f <- vapply(c(-2, -1, 1, 2), function(k) {
      fun(replace(x, j, x[j] + k * h))
    }, 0)
    sum(f * c(1, -8, 8, -1)) / (12 * h)
  }, 0)
}
near(logLik(fit_x), ref_x(coef(fit_x)), 0.01)
near(num_grad(ref_x, coef(fit_x)) / n, 0 * coef(fit_x), 1e-04)

# a real non-convergence is still reported: the optimizer stops too early
for (control in list(list(iter.max = 3), list(rel.tol = 0.01))) {
  fit_stop <- suppressWarnings(
    sem(model, Data, ordered = u, estimator = "MML", control = control)
  )
  stopifnot(!lavInspect(fit_stop, "converged"))
}

## direct effects of covariates on the indicators ---------------------------

# the analytic gradient (of the total loglikelihood) is equal to a numerical
# derivative, also if the parameter values are not a solution
check_gradient <- function(model, data, ...) {
  fit <- sem(model, data, ordered = intersect(ord, lavNames(model)),
             estimator = "MML", integration.ngh = 7, do.fit = FALSE, ...)
  set <- function(x) lavaan:::lav_model_set_parameters(fit@Model, x)
  objective <- function(x) {
    as.numeric(lavaan:::lav_model_objective(
      set(x), lavsamplestats = fit@SampleStats, lavdata = fit@Data,
      lavcache = fit@Cache))
  }
  x <- lavaan:::lav_model_get_parameters(fit@Model)
  x <- x + 0.1 + 0.05 * sin(seq_along(x))
  gradient <- lavaan:::lav_model_grad(
    set(x), lavsamplestats = fit@SampleStats, lavdata = fit@Data,
    lavcache = fit@Cache, ceq_simple = TRUE)
  stopifnot(max(abs(gradient)) > 1)
  near(gradient, num_grad(objective, x), 1e-05)
}

set.seed(2)
n2 <- 240
x <- rnorm(n2)
w <- rep(0:1, n2 / 2)
f1 <- 0.5 * x + 0.3 * w + rnorm(n2)
f2 <- 0.6 * f1 + rnorm(n2, sd = 0.8)
Data2 <- data.frame(
  x = x, w = w, g = rep(1:2, c(150, 90)),
  u1 = cut3(f1 + rnorm(n2)),
  u2 = cut3(0.8 * f1 + rnorm(n2)),
  u3 = cut3(1.2 * f1 + 0.6 * x + rnorm(n2)),
  y4 = 0.3 + 0.9 * f1 - 0.5 * w + rnorm(n2, sd = 0.8),
  v1 = cut3(f2 + rnorm(n2)),
  v2 = cut3(0.9 * f2 + 0.4 * x + rnorm(n2)),
  y3 = f2 + rnorm(n2, sd = 0.7)
)
ord <- c("u1", "u2", "u3", "v1", "v2")
model <- "f =~ u1 + u2 + u3 + y4
          f ~ x + w
          u3 ~ x + w
          y4 ~ w"
check_gradient(model, Data2)
check_gradient(model, Data2, group = "g",
               group.equal = c("loadings", "thresholds"))
check_gradient("f =~ u1 + u2 + u3 + y4; f ~ x; u3 ~ x", Data2, group = "g",
               group.equal = c("loadings", "regressions"), ceq.simple = TRUE)
check_gradient("f1 =~ u1 + u2 + y4
                f2 =~ v1 + v2 + y3
                f1 ~ x
                f2 ~ f1 + w
                v2 ~ x
                y3 ~ x + w", Data2)
check_gradient("f1 =~ u1 + u2 + u3; f1 ~ x; u2 ~ x", Data2, link = "logit")

# the solution is the maximum of the independent likelihood (with the same
# standard errors), and close to the WLSMV estimates and to the true values
check_solution <- function(fit, ref, pars, true, se = TRUE) {
  est <- coef(fit)
  stopifnot(lavInspect(fit, "converged"))
  near(logLik(fit), ref(est), 0.02)
  std_err <- sqrt(diag(vcov(fit)))
  # the distance to the maximum, in standard errors (it is not zero, because
  # of the error of the quadrature with 21 nodes)
  near(num_grad(ref, est) * std_err, 0 * est, 0.03)
  if (se) {
    hessian <- diag(length(est))
    for (i in seq_along(est)) {
      for (j in seq_len(i)) {
        f <- function(k, l) {
          d <- k * (seq_along(est) == i) + l * (seq_along(est) == j)
          ref(est + 1e-03 * d)
        }
        hessian[i, j] <- hessian[j, i] <-
          (f(1, 1) - f(1, -1) - f(-1, 1) + f(-1, -1)) / 4e-06
      }
    }
    near(sqrt(diag(solve(-hessian))) / std_err, 1 + 0 * est, 0.01)
  }
  if (length(pars) > 0L) {
    near((est[pars] - true) / std_err[pars], 0 * true, 3)
    wls <- coef(update(fit, estimator = "WLSMV", parameterization = "theta"))
    near((est[pars] - wls[pars]) / std_err[pars], 0 * true, 1.5)
  }
}
fit <- sem(model, Data2, ordered = c("u1", "u2", "u3"), estimator = "MML")
check_solution(fit, function(est) {
  ref_logl(list(
    list(y = Data2$u1, m = 0, l = 1, tau = tau(est, "u1")),
    list(y = Data2$u2, m = 0, l = est["f=~u2"], tau = tau(est, "u2")),
    list(y = Data2$u3, m = est["u3~x"] * x + est["u3~w"] * w,
         l = est["f=~u3"], tau = tau(est, "u3")),
    list(y = Data2$y4, m = est["y4~1"] + est["y4~w"] * w,
         l = est["f=~y4"], v = est["y4~~y4"])
  ), mf = est["f~x"] * x + est["f~w"] * w, vf = est["f~~f"])
}, pars = c("f=~u3", "f~x", "f~w", "u3~x", "u3~w", "y4~w"),
true = c(1.2, 0.5, 0.3, 0.6, 0, -0.5))

# two groups of different sizes, with equal loadings and an equal direct effect
fit <- sem("f =~ u1 + c(a, a) * u2 + c(b, b) * u3
            f ~ x
            u3 ~ c(d, d) * x",
           Data2, ordered = c("u1", "u2", "u3"), estimator = "MML",
           group = "g", se = "none")
ref_groups <- function(est) {
  sum(vapply(1:2, function(g) {
    par <- est[1:11 + 11 * (g - 1)]
    y <- Data2[Data2$g == g, ]
    ref_logl(list(
      list(y = y$u1, m = 0, l = 1, tau = par[5:6]),
      list(y = y$u2, m = 0, l = par[1], tau = par[7:8]),
      list(y = y$u3, m = par[4] * y$x, l = par[2], tau = par[9:10])
    ), mf = par[3] * y$x, vf = par[11])
  }, 0))
}
stopifnot(
  lavInspect(fit, "converged"),
  names(coef(fit))[c(1:5, 11)] == c("a", "b", "f~x", "d", "u1|t1", "f~~f")
)
near(logLik(fit), ref_groups(coef(fit)), 0.02)
near(attr(logLik(fit), "df"), 19, 1e-08)
gradient <- num_grad(ref_groups, coef(fit))
equal <- c(1, 2, 4)
gradient[equal] <- gradient[equal] + gradient[equal + 11]
near(gradient[-(equal + 11)] / n2, rep(0, 19), 1e-04)

## observed dependent variables that are not indicators ---------------------

# numeric (z, z2, z3) and ordered (o1, o2)
Data2$z <- 0.2 + 0.7 * f1 + rnorm(n2, sd = 0.8)
Data2$z2 <- 0.5 * Data2$z - 0.3 * x + rnorm(n2, sd = 0.7)
o1 <- 0.6 * f1 + rnorm(n2)
Data2$o1 <- cut3(o1)
Data2$z3 <- 0.5 * o1 + rnorm(n2, sd = 0.7)
Data2$o2 <- cut3(0.6 * Data2$z + rnorm(n2))
ord <- c(ord, "o1", "o2")
check_gradient("f =~ u1 + u2 + v1; f ~ x; z ~ f + x; z2 ~ z + w", Data2)
check_gradient("f =~ u1 + u2 + v1; o1 ~ f; z3 ~ o1; z ~ f", Data2, group = "g")
check_gradient("f =~ u1 + u2 + v1; f ~ z + w; z ~ x; u2 ~ z", Data2)
check_gradient("f1 =~ u1 + u2; f2 =~ v1 + v2 + y3
                f2 ~ f1 + z; z ~ f1; o2 ~ z + f2", Data2)
check_gradient("f =~ u1 + u2 + v1; f ~ x + w; z ~ f + x; o1 ~ z", Data2,
               conditional.x = FALSE, fixed.x = FALSE)
check_gradient("f =~ u1 + u2 + v1; z ~ f; o2 ~ z", Data2, link = "logit")

items <- function(est) {
  list(list(y = Data2$u1, m = 0, l = 1, tau = tau(est, "u1")),
       list(y = Data2$u2, m = 0, l = est["f=~u2"], tau = tau(est, "u2")))
}
# numeric variables
fit <- sem("f =~ u1 + u2; f ~ x; z ~ f; z2 ~ z + x", Data2,
           ordered = c("u1", "u2"), estimator = "MML")
check_solution(fit, function(est) {
  ref_logl(c(items(est), list(
    list(y = Data2$z, m = est["z~1"], l = est["z~f"], v = est["z~~z"]),
    list(y = Data2$z2, m = est["z2~1"] + est["z2~z"] * Data2$z +
           est["z2~x"] * x, l = 0, v = est["z2~~z2"])
  )), mf = est["f~x"] * x, vf = est["f~~f"])
}, pars = c("f~x", "z~f", "z2~z", "z2~x"), true = c(0.5, 0.7, 0.5, -0.3))

# an ordered variable, with an effect (of the latent response) on a numeric
# variable: the ordered variable is conditioned on the numeric variable
fit <- sem("f =~ u1 + u2; o1 ~ f; z3 ~ o1", Data2,
           ordered = c("u1", "u2", "o1"), estimator = "MML")
check_solution(fit, function(est) {
  b <- est["z3~o1"]
  v <- b^2 + est["z3~~z3"]
  s <- sqrt(1 - b^2 / v)
  ref_logl(c(items(est), list(
    list(y = Data2$z3, m = est["z3~1"], l = b * est["o1~f"], v = v),
    list(y = Data2$o1, m = b / v * (Data2$z3 - est["z3~1"]) / s,
         l = est["o1~f"] * (1 - b^2 / v) / s, tau = tau(est, "o1") / s)
  )), mf = 0, vf = est["f~~f"])
}, pars = c("o1~f", "z3~o1"), true = c(0.6, 0.5), se = FALSE)

# an observed variable with an effect on the latent variable
fit <- sem("f =~ u1 + u2; f ~ z; z ~ x", Data2, ordered = c("u1", "u2"),
           estimator = "MML")
ref <- function(est) {
  ref_logl(c(items(est), list(
    list(y = Data2$z, m = est["z~1"] + est["z~x"] * x, l = 0, v = est["z~~z"])
  )), mf = est["f~z"] * Data2$z, vf = est["f~~f"])
}
check_solution(fit, ref, pars = character(0L), se = FALSE)
# conditional.x = FALSE: the same likelihood
fit2 <- update(fit, conditional.x = FALSE)
check_solution(fit2, ref, pars = character(0L), se = FALSE)

# no latent variables: probit and logit regression, and a path model
Data2$b <- as.integer(Data2$o1 > 1) + 1L
for (link in c("probit", "logit")) {
  fit <- sem("b ~ x + z", Data2, ordered = "b", estimator = "MML", link = link)
  fit_glm <- glm(I(b - 1) ~ x + z, binomial(link), Data2, epsilon = 1e-12)
  near(coef(fit), coef(fit_glm)[c(2, 3, 1)] * c(1, 1, -1), 1e-04)
  near(logLik(fit), logLik(fit_glm), 1e-06)
}
fit <- sem("z ~ x + w; z2 ~ z", Data2, estimator = "MML")
fit_ml <- update(fit, estimator = "ML", meanstructure = TRUE)
near(coef(fit), coef(fit_ml), 1e-04)
near(logLik(fit), logLik(fit_ml), 1e-06)

# lavPredict(): the same results as for a WLSMV object with these estimates
fit <- sem("f =~ u1 + u2 + u3; f ~ x; u3 ~ x; z ~ f; o2 ~ z", Data2,
           ordered = c("u1", "u2", "u3", "o2"), estimator = "MML", se = "none")
fit_wls <- update(fit, estimator = "WLSMV", parameterization = "theta",
                  start = parTable(fit), do.fit = FALSE)
near(coef(fit), coef(fit_wls), 1e-08)
near(lavPredict(fit), lavPredict(fit_wls), 1e-06)
near(lavPredict(fit, type = "fy"), lavPredict(fit_wls, type = "fy"), 1e-06)

# not available: a clear error message, instead of the starting values (or of
# other standard errors)
is_error <- function(expr, pattern) {
  out <- try(expr, silent = TRUE)
  stopifnot(inherits(out, "try-error"), grepl(pattern, gsub("\\s+", " ", out)))
}
mml <- function(...) sem(..., ordered = ord, estimator = "MML")
is_error(mml("f =~ u1 + u2 + u3; o1 ~ f; o2 ~ o1", Data2),
         "depends on another ordered variable: \"o1\", \"o2\"")
is_error(mml("f =~ u1 + u2 + u3 + v1; u1 ~~ u2", Data2),
         "correlated residuals.*\"u1\", \"u2\"")
is_error(mml("f =~ u1 + u2 + u3; o1 ~ f; z3 ~ o1", Data2, link = "logit"),
         "logit.*\"o1\"")
is_error(mml("f =~ u1 + u2 + u3; fz =~ z; z ~~ 0*z; fz ~ f", Data2),
         "no residual variance")
for (args in list(
  list(information = "expected"), list(se = "expected"),
  list(observed.information = "h1"), list(h1.information = "unstructured"),
  list(se = "robust", information.bread = "expected"),
  list(se = "robust", information = "first.order")
)) {
  is_error(do.call(mml, c(list("f =~ u1 + u2 + u3", Data2), args)),
           "for estimator = .MML.")
}
Data2$u2[1:5] <- NA
is_error(mml("f =~ u1 + u2 + u3", Data2, missing = "pairwise"),
         "incomplete data")

## the accuracy of the quadrature ------------------------------------------

# the numeric variables do not need quadrature: the likelihood is also accurate
# if they are reliable (with a narrow density of the latent variable, given the
# numeric variables), and equal to the ML results without ordered variables
set.seed(2)
f <- rnorm(n)
Data3 <- data.frame(
  u1 = cut3(f + rnorm(n)), u2 = cut3(f + rnorm(n)),
  y1 = f + rnorm(n, sd = 0.4), y2 = f + rnorm(n, sd = 0.4),
  y3 = f + rnorm(n, sd = 0.4)
)
ref <- function(est, lab) {
  y <- lapply(paste0("y", 1:3), function(v) {
    list(y = Data3[[v]], m = est[paste0(v, "~1")], l = est[sprintf(lab, v)],
         v = est[paste0(v, "~~", v)])
  })
  ref_logl(c(list(
    list(y = Data3$u1, m = 0, l = 1, tau = tau(est, "u1")),
    list(y = Data3$u2, m = 0, l = est["f=~u2"], tau = tau(est, "u2"))
  ), y), mf = 0, vf = est["f~~f"], step = 0.1)
}
for (lab in c("f=~%s", "%s~f")) {
  model <- c("f =~ u1 + u2", sprintf(lab, paste0("y", 1:3)),
             if (lab == "%s~f") "y1 ~~ 0*y2 + 0*y3; y2 ~~ 0*y3")
  fit <- sem(model, Data3, ordered = c("u1", "u2"), estimator = "MML",
             se = "none")
  stopifnot(lavInspect(fit, "converged"))
  near(logLik(fit), ref(coef(fit), lab), 0.001)
  near(num_grad(function(est) ref(est, lab), coef(fit)) / n, 0 * coef(fit),
       1e-04)
}
fit <- cfa("f =~ y1 + y2 + y3", Data3, estimator = "MML")
fit_ml <- cfa("f =~ y1 + y2 + y3", Data3, meanstructure = TRUE)
near(coef(fit), coef(fit_ml), 1e-04)
near(logLik(fit), logLik(fit_ml), 1e-06)

## sampling weights ---------------------------------------------------------

# only numeric variables: the same results as for estimator = "ML"
set.seed(3)
Data2$wt <- runif(n2, 0.3, 2)
Data2$freq <- rep(c(1, 2, 1, 3), n2 / 4)
model <- "f =~ y4 + z + y3 + z2; f ~ x; z2 ~ x"
for (args in list(
  list(), list(se = "standard", information = "observed"),
  list(sampling.weights.normalization = "none"),
  list(group = "g", sampling.weights.normalization = "total",
       group.equal = "loadings"),
  list(group = "g", group.equal = "loadings", ceq.simple = TRUE)
)) {
  args <- c(list(model, Data2, sampling.weights = "wt"), args)
  fit <- do.call(sem, c(args, estimator = "MML"))
  fit_ml <- do.call(sem, c(args, estimator = "ML", meanstructure = TRUE))
  near(coef(fit), coef(fit_ml), 1e-04)
  near(sqrt(diag(vcov(fit)) / diag(vcov(fit_ml))), 1 + 0 * coef(fit), 1e-03)
  near(logLik(fit), logLik(fit_ml), 1e-06)
  near(BIC(fit), BIC(fit_ml), 1e-06)
  stopifnot(lavInspect(fit, "options")$se == lavInspect(fit_ml, "options")$se)
}

num_hess <- function(fun, x, h = 1e-03) {
  out <- diag(length(x))
  for (i in seq_along(x)) {
    for (j in seq_len(i)) {
      f <- function(k, l) {
        fun(x + h * (k * (seq_along(x) == i) + l * (seq_along(x) == j)))
      }
      out[i, j] <- out[j, i] <-
        (f(1, 1) - f(1, -1) - f(-1, 1) + f(-1, -1)) / (4 * h^2)
    }
  }
  out
}

# ordered variables: the weighted sum of the independent loglikelihoods, and
# the sandwich standard errors
ref_wt <- function(est, wt = Data2$wt / mean(Data2$wt)) {
  ref_logl(list(
    list(y = Data2$u1, m = 0, l = 1, tau = tau(est, "u1")),
    list(y = Data2$v1, m = est["v1~x"] * Data2$x, l = est["f=~v1"],
         tau = tau(est, "v1")),
    list(y = Data2$y4, m = est["y4~1"], l = est["f=~y4"], v = est["y4~~y4"])
  ), mf = est["f~x"] * Data2$x, vf = est["f~~f"], wt = wt)
}
model <- "f =~ u1 + v1 + y4; f ~ x; v1 ~ x"
fit <- sem(model, Data2, ordered = c("u1", "v1"), estimator = "MML",
           sampling.weights = "wt", integration.ngh = 41)
est <- coef(fit)
near(logLik(fit), ref_wt(est), 0.001)
near(num_grad(ref_wt, est) / n2, 0 * est, 1e-05)
jac <- vapply(seq_along(est), function(j) {
  vapply(c(-2, -1, 1, 2), function(k) {
    ref_wt(replace(est, j, est[j] + k * 1e-03), wt = NULL)
  }, numeric(n2)) %*% c(1, -8, 8, -1) / (12 * 1e-03)
}, numeric(n2))
bread <- solve(-num_hess(ref_wt, est))
meat <- crossprod(Data2$wt / mean(Data2$wt) * jac)
near(sqrt(diag(vcov(fit)) / diag(bread %*% meat %*% bread)), 1 + 0 * est, 1e-03)

# clusters: the scores are summed within the clusters
Data2$cl <- rep(1:40, 6)
args <- list(model, ordered = c("u1", "v1"), estimator = "MML",
             sampling.weights = "wt", integration.ngh = 41)
fit <- do.call(sem, c(args, list(data = Data2, cluster = "cl")))
near(coef(fit), est, 1e-06)
sums <- rowsum(Data2$wt / mean(Data2$wt) * jac, Data2$cl)
meat <- crossprod(sums) * 40 / 39
stopifnot(lavInspect(fit, "options")$se == "robust.cluster")
near(sqrt(diag(vcov(fit)) / diag(bread %*% meat %*% bread)), 1 + 0 * est, 1e-03)
# two groups without equality constraints: the results of each group
Data2$half <- rep(1:2, each = n2 / 2)
fit <- do.call(sem, c(args, list(data = Data2, cluster = "cl",
                                 group = "half")))
std_err <- lapply(1:2, function(g) {
  fit_g <- do.call(sem, c(args, list(data = Data2[Data2$half == g, ],
                                     cluster = "cl")))
  sqrt(diag(vcov(fit_g)))
})
near(sqrt(diag(vcov(fit))) / unlist(std_err), 1 + 0 * coef(fit), 5e-03)
# information = "first.order": the outer product of the casewise scores
fit <- do.call(sem, c(args, list(data = Data2, se = "first.order")))
meat <- crossprod(Data2$wt / mean(Data2$wt) * jac)
near(sqrt(diag(vcov(fit)) / diag(solve(meat))), 1 + 0 * est, 1e-03)

# clusters, with only numeric variables: the results of estimator = "ML"
for (args in list(
  list(cluster = "cl"), list(cluster = "cl", group = "g"),
  list(cluster = "cl", se = "robust.huber.white"),
  list(cluster = "cl", se = "standard"),
  list(cluster = "cl", group = "g", group.equal = "loadings",
       sampling.weights = "wt"),
  list(se = "standard", information = "first.order")
)) {
  fits <- lapply(c("MML", "ML"), function(estimator) {
    if (estimator == "ML" && is.null(args$information)) {
      args$information <- "observed"
    }
    do.call(sem, c(list("f =~ y4 + z + y3 + z2; f ~ x", Data2,
                        estimator = estimator, meanstructure = TRUE), args))
  })
  near(diag(vcov(fits[[1]])) / diag(vcov(fits[[2]])),
       1 + 0 * coef(fits[[1]]), 2e-03)
}
stopifnot(lavInspect(fits[[1]], "options")$information[1] == "first.order")

# the likelihood option is ignored: a warning, and the same results (N, and not
# N minus the number of groups, is the denominator of vcov())
args <- list("f =~ u1 + u2 + y4; f ~ x", Data2, ordered = c("u1", "u2"),
             estimator = "MML", group = "g", group.equal = "loadings")
fit <- do.call(sem, args)
msg <- NULL
fit_w <- withCallingHandlers(
  do.call(sem, c(args, likelihood = "wishart")),
  warning = function(w) {
    msg <<- c(msg, gsub("\\s+", " ", conditionMessage(w)))
    invokeRestart("muffleWarning")
  }
)
stopifnot(length(msg) == 1L,
          grepl("likelihood = .wishart. is not available", msg))
near(vcov(fit), vcov(fit_w), 1e-12)
info <- lavInspect(fit, "inverted.information")
near(diag(vcov(fit)) * lavInspect(fit, "ntotal") / diag(info),
     1 + 0 * coef(fit), 1e-06)

# weights that are frequencies: the same results as for replicated rows
Data_rep <- Data2[rep(seq_len(n2), Data2$freq), ]
args <- list(model, ordered = c("u1", "v1"), estimator = "MML",
             group = "g", group.equal = "loadings", se = "robust")
fit <- do.call(sem, c(args, list(
  data = Data2, sampling.weights = "freq",
  sampling.weights.normalization = "none", sampling.weights.type = "frequency"
)))
fit_rep <- do.call(sem, c(args, list(data = Data_rep)))
near(coef(fit), coef(fit_rep), 1e-04)
near(logLik(fit), logLik(fit_rep), 1e-06)
near(AIC(fit), AIC(fit_rep), 1e-06)
near(BIC(fit), BIC(fit_rep), 1e-06)
near(diag(vcov(fit)) / diag(vcov(fit_rep)), 1 + 0 * coef(fit), 1e-04)

# the gradient
check_gradient("f1 =~ u1 + u2 + y4; f2 =~ v1 + v2 + y3; f1 ~ x; v2 ~ x",
               Data2, group = "g", sampling.weights = "wt")

## correlated latent variables ----------------------------------------------

# the covariance matrix of the latent variables must be positive definite
# during the optimization. An independent likelihood for two factors, with
# three items each: a dense grid in two dimensions
ref_logl2 <- function(est, data, loadings) {
  grid <- as.matrix(expand.grid(seq(-5, 5, by = 0.5), seq(-5, 5, by = 0.5)))
  slope <- est["f1~~f2"] / est["f1~~f1"]
  res_var <- est["f2~~f2"] - slope * est["f1~~f2"]
  f1 <- sqrt(est["f1~~f1"]) * grid[, 1]
  f2 <- slope * f1 + sqrt(res_var) * grid[, 2]
  logf <- matrix(rowSums(dnorm(grid, log = TRUE)) + 2 * log(0.5), nrow(data),
                 nrow(grid), byrow = TRUE)
  for (j in 1:6) {
    cuts <- c(-Inf, est[paste0(names(data)[j], "|t", 1:2)], Inf)
    prob <- pnorm(outer(cuts, loadings[j] * (if (j <= 3) f1 else f2), "-"))
    logf <- logf + log(prob[-1, ] - prob[-4, ])[data[[j]], ]
  }
  top <- apply(logf, 1, max)
  sum(top + log(rowSums(exp(logf - top))))
}
two_factors <- function(seed, cor, n = 200) {
  set.seed(seed)
  f1 <- rnorm(n)
  f2 <- cor * f1 + sqrt(1 - cor^2) * rnorm(n)
  out <- lapply(1:6, function(j) cut3((if (j <= 3) f1 else f2) + rnorm(n)))
  names(out) <- c("u1", "u2", "u3", "v1", "v2", "v3")
  as.data.frame(out)
}
model <- "f1 =~ u1 + u2 + u3; f2 =~ v1 + v2 + v3"
# free (co)variances (this data set needs pd_lv = "auto", the default for
# MML), or an equality constraint for the variances
for (extra in c("", "; f1 ~~ a*f1; f2 ~~ a*f2")) {
  Data4 <- two_factors(seed = if (nzchar(extra)) 1 else 13,
                       cor = if (nzchar(extra)) 0.7 else 0.95)
  fit <- cfa(paste0(model, extra), Data4, ordered = names(Data4),
             estimator = "MML", se = "none", integration.ngh = 31)
  stopifnot(lavInspect(fit, "converged"),
            lavInspect(fit, "options")$pd.lv == "auto")
  est <- coef(fit)
  if (nzchar(extra)) {
    # (the two parameters with the same label)
    names(est)[names(est) == "a"] <- c("f1~~f1", "f2~~f2")
  }
  ref <- function(est) {
    ref_logl2(est, Data4,
              c(1, est[c("f1=~u2", "f1=~u3")], 1, est[c("f2=~v2", "f2=~v3")]))
  }
  near(logLik(fit), ref(est), 0.01)
  gradient <- num_grad(ref, est) / 200
  if (nzchar(extra)) {
    equal <- match(c("f1~~f1", "f2~~f2"), names(est))
    gradient[equal] <- sum(gradient[equal])
  }
  near(gradient, 0 * est, 5e-04)
}

# regressions, and covariates
Data4 <- two_factors(seed = 5, cor = 0.8)
Data4$x <- rep(0:1, 100)
fit <- sem(paste0(model, "; f1 ~ x; f2 ~ f1 + x"), Data4,
           ordered = names(Data4)[1:6], estimator = "MML", se = "none")
fit2 <- sem(paste0(model, "; f1 ~ x; f2 ~ x; f1 ~~ f2"), Data4,
            ordered = names(Data4)[1:6], estimator = "MML", se = "none")
stopifnot(lavInspect(fit, "converged"), lavInspect(fit2, "converged"))
near(logLik(fit), logLik(fit2), 1e-05)

# pd_lv = TRUE and equality constraints (for all estimators): the bounds were
# NA if the first attempt of the optimizer failed
Data5 <- HolzingerSwineford1939
for (v in c("x1", "x2", "x3")) {
  Data5[[v]] <- cut(Data5[[v]], 3, labels = FALSE)
}
fits <- lapply(c(TRUE, FALSE), function(pd_lv) {
  sem("f =~ x1 + c(a, a)*x2 + c(b, b)*x3; f ~ ageyr; x3 ~ c(d, d)*ageyr",
      Data5, ordered = c("x1", "x2", "x3"), group = "school", pd.lv = pd_lv)
})
stopifnot(lavInspect(fits[[1]], "converged"))
near(coef(fits[[1]]), coef(fits[[2]]), 1e-03)

## score tests, likelihood ratio tests and fit measures ---------------------

# only numeric variables: the same results as for estimator = "ML"
model <- "f =~ y4 + z + y3; f ~ x; z2 ~ f"
for (args in list(list(), list(sampling.weights = "wt"))) {
  args <- c(list(model, Data2), args)
  fit <- do.call(sem, c(args, estimator = "MML"))
  fit_ml <- do.call(sem, c(args, estimator = "ML", meanstructure = TRUE,
                           information = "observed"))
  for (info in c("observed", "first.order")) {
    score <- lapply(list(fit, fit_ml), lavTestScore, information = info,
                    add = "z2 ~ x; y3 ~ x", epc = TRUE)
    near(score[[1]]$test$X2, score[[2]]$test$X2, 1e-02)
    near(score[[1]]$uni$X2, score[[2]]$uni$X2, 1e-02)
    near(score[[1]]$uni$epc, score[[2]]$uni$epc, 1e-03)
  }
}
mi <- suppressWarnings(lapply(list(fit, fit_ml), modindices,
                              information = "observed"))
# (not the regressions of x: x is part of the likelihood in these models)
mi <- lapply(mi, function(out) out[out$lhs != "x", ])
stopifnot(nrow(mi[[1]]) > 5, identical(mi[[1]][, 1:3], mi[[2]][, 1:3]))
near(mi[[1]]$mi, mi[[2]]$mi, 1e-02)
near(mi[[1]]$mi.scaled, mi[[2]]$mi.scaled, 1e-02)
near(mi[[1]]$epc, mi[[2]]$epc, 1e-03)

# ordered variables: the score test with the derivatives of the independent
# likelihood (of the extended model), and (a small effect) the likelihood
# ratio test
fit0 <- sem("f =~ u1 + v1 + y4; f ~ x", Data2, ordered = c("u1", "v1"),
            estimator = "MML", integration.ngh = 41)
fit1 <- sem("f =~ u1 + v1 + y4; f ~ x; v1 ~ x", Data2,
            ordered = c("u1", "v1"), estimator = "MML", integration.ngh = 41)
est <- c(coef(fit0), "v1~x" = 0)
ref <- function(est) ref_wt(est, wt = 1)
gradient <- num_grad(ref, est)
stat <- drop(-gradient %*% solve(num_hess(ref, est), gradient))
score <- lavTestScore(fit0, add = "v1 ~ x")
near(score$test$X2, stat, 1e-03)
# (a warning: the hessian is not positive definite for some parameters)
mi <- suppressWarnings(suppressMessages(modindices(fit0)))
stopifnot(any(mi$rhs == "y4"), !any(mi$lhs == "u1" & mi$rhs == "v1"))
for (i in seq_len(nrow(mi))) {
  score <- lavTestScore(fit0, add = paste(mi$lhs[i], mi$op[i], mi$rhs[i]))
  near(mi$mi[i], score$test$X2, 1e-02)
}
lrt <- lavTestLRT(fit0, fit1)
near(lrt[["Chisq diff"]][2], 2 * (ref(coef(fit1)) - ref(est)), 1e-03)
near(lrt[["Chisq diff"]][2], stat, 0.1 * stat)
near(lrt[["Df diff"]][2], 1, 1e-08)
is_error(lavTestScore(fit0, add = "u1 ~~ v1"), "correlated residuals")
is_error(lavTestScore(fit0, add = "v1 ~ x", information = "expected"),
         "not available for estimator")

# a negative eigenvalue of the hessian of the extended model: NA, and a warning
fit <- cfa("f =~ x1 + x2 + x3 + x4; x1 ~~ 0*x2", HolzingerSwineford1939,
           estimator = "MML")
warn <- character(0L)
score <- withCallingHandlers(
  lavTestScore(fit, add = "x1 ~~ x4", epc = TRUE),
  warning = function(w) {
    warn <<- c(warn, conditionMessage(w))
    invokeRestart("muffleWarning")
  }
)
stopifnot(length(warn) == 1L, grepl("negative\\s+eigenvalue", warn),
          is.na(score$test$X2), is.na(score$test$p.value),
          is.na(score$uni$X2), is.na(score$uni$p.value), is.na(score$uni$epc),
          is.na(score$epc$epc))
score <- lavTestScore(fit, add = "x1 ~~ x4", information = "first.order")
stopifnot(is.finite(score$test$X2), score$test$X2 > 0)

# groups and equality constraints
args <- list("f =~ y4 + z + y3; f ~ x", Data2, group = "g")
fits <- lapply(list(NULL, "loadings"), function(equal) {
  lapply(c("MML", "ML"), function(estimator) {
    do.call(sem, c(args, list(group.equal = equal, estimator = estimator,
                              meanstructure = TRUE, information = "observed")))
  })
})
lrt <- lapply(1:2, function(i) anova(fits[[1]][[i]], fits[[2]][[i]]))
near(lrt[[1]][["Chisq diff"]][2], lrt[[2]][["Chisq diff"]][2], 1e-05)
near(lrt[[1]][["Df diff"]][2], 2, 1e-08)
score <- lapply(fits[[2]], lavTestScore, information = "observed")
near(score[[1]]$test$X2, score[[2]]$test$X2, 1e-02)
near(score[[1]]$uni$X2, score[[2]]$uni$X2, 1e-02)
is_error(anova(fits[[1]][[1]]), "at least two")
other <- update(fits[[2]][[1]], data = Data2[n2:1, ])
warn <- tryCatch(anova(fits[[1]][[1]], other), warning = conditionMessage)
stopifnot(grepl("same data", gsub("\\s+", " ", warn)))
is_error(anova(fits[[1]][[1]], fits[[2]][[2]]), "only be compared")

# fit measures
fit <- fits[[2]][[1]]
near(fitMeasures(fit, c("npar", "logl", "aic", "bic")),
     c(attr(logLik(fit), "df"), logLik(fit), AIC(fit), BIC(fit)), 1e-08)
is_error(fitMeasures(fit, "cfi"), "not available.*\"cfi\".*\"logl\"")
