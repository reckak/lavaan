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
ref_logl <- function(items, mf, vf, cdf = pnorm, step = 0.05) {
  node <- seq(-9, 9, by = step)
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
num_grad <- function(fun, x, h = 1e-04) {
  vapply(seq_along(x), function(j) {
    d <- replace(numeric(length(x)), j, h)
    (fun(x + d) - fun(x - d)) / (2 * h)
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
