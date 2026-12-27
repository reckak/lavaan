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
# 'mf' and 'vf' are the mean (for each case) and the variance of the factor
ref_logl <- function(items, mf, vf, cdf = pnorm, step = 0.4) {
  node <- seq(-7, 7, by = step)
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
  sum(top + log(rowSums(exp(logf - top))))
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
n2 <- 400
x <- rnorm(n2)
w <- rep(0:1, n2 / 2)
f1 <- 0.5 * x + 0.3 * w + rnorm(n2)
f2 <- 0.6 * f1 + rnorm(n2, sd = 0.8)
Data2 <- data.frame(
  x = x, w = w, g = rep(1:2, c(250, 150)),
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
check_solution <- function(fit, ref, pars, true, tol_logl = 0.02) {
  est <- coef(fit)
  stopifnot(lavInspect(fit, "converged"))
  near(logLik(fit), ref(est), tol_logl)
  se <- sqrt(diag(vcov(fit)))
  # the distance to the maximum, in standard errors
  near(num_grad(ref, est) * se, 0 * est, 0.01)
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
  near(sqrt(diag(solve(-hessian))) / se, 1 + 0 * est, 0.01)
  if (length(pars) > 0L) {
    near((est[pars] - true) / se[pars], 0 * true, 3)
    wls <- coef(update(fit, estimator = "WLSMV", parameterization = "theta"))
    near((est[pars] - wls[pars]) / se[pars], 0 * true, 1)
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
