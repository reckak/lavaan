# the units of the variables: the chi-square statistic does not depend on them,
# and an estimate has the units of the variables (loadings: none, covariances:
# the product). The results are compared with those for ordinary units, and the
# ULS estimates with the minimum of an own objective function.
library(lavaan)

near <- function(x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)),
            all(is.finite(y)), all(abs(x - y) < tol))
}
quiet <- suppressWarnings
loadings <- function(fit) {
  stopifnot(lavInspect(fit, "converged"))
  pt <- parTable(fit)
  pt$est[pt$free > 0 & pt$op == "=~"]
}
chisq <- function(fit) lavInspect(fit, "test")[[1]]$stat

d <- HolzingerSwineford1939[paste0("x", 1:6)]
con <- c("", "\n a == 1", "\n a*b == 0.9")

## ULS -----------------------------------------------------------------------

# own computation: 1/2 the sum of the squared differences of the covariances
# (divisor n) of the standardized model
model <- "f =~ x1 + a*x2 + b*x3 \n g =~ x4 + x5 + x6"
s <- cov(d) * (nrow(d) - 1) / nrow(d)
objective <- function(p) {
  l <- cbind(c(1, p[1:2], 0, 0, 0), c(0, 0, 0, 1, p[3:4]))
  psi <- matrix(p[c(5, 6, 6, 7)], 2)
  sigma <- l %*% psi %*% t(l) + diag(p[8:13])
  sum((s - sigma)[lower.tri(s, diag = TRUE)]^2) * 1e3
}
own <- nlminb(c(0.7, 0.7, 1, 1, 0.5, 0.3, 0.5, rep(0.5, 6)), objective,
              control = list(eval.max = 5000, iter.max = 5000, rel.tol = 1e-14))
for (unit in c(1, 100, 0.01, 1e-4)) {
  fit <- quiet(cfa(model, d * unit, estimator = "ULS"))
  near(loadings(fit), own$par[1:4], 1e-3)
  # the objective function and the gradient are the original ones
  near(chisq(fit) / unit^4, chisq(quiet(cfa(model, d, estimator = "ULS"))),
       1e-4)
  stopifnot(all(abs(lavInspect(fit, "gradient")) <= 1e-3 * max(1, unit^4)))
  # (the covariances of lavaan have the divisor n - 1, and the function has the
  # factor (n - 1) / n)
  near(fit@optim$fx / unit^4, own$objective / 2e3 * nrow(d) / (nrow(d) - 1),
       1e-5)
}
# the bootstrap samples are estimated in the same way (not with the original
# parameters if this does not work for the data)
boot <- lapply(c(1, 100), function(unit) {
  fit <- quiet(cfa(model, d * unit, estimator = "ULS", se = "bootstrap",
                   bootstrap = 5, iseed = 1))
  list(lavInspect(fit, "boot")[, 1:4],
       quiet(bootstrapLavaan(fit, R = 3, iseed = 1))[, 1:4])
})
near(unlist(boot[[2]]), unlist(boot[[1]]), 1e-3)
# with constraints: also the lagrange multipliers have the right size
for (k in con[-1]) {
  a <- quiet(cfa(paste0(model, k), d, estimator = "ULS"))
  b <- quiet(cfa(paste0(model, k), d * 1e-2, estimator = "ULS"))
  near(loadings(b), loadings(a), 1e-3)
}

## ordered and continuous indicators (WLSMV) ---------------------------------

m <- d
for (v in c("x1", "x2", "x3")) m[[v]] <- as.integer(cut(m[[v]], 3))
ordered_fit <- function(unit, k = "", ...) {
  m[c("x4", "x5", "x6")] <- m[c("x4", "x5", "x6")] * unit
  quiet(cfa(paste0(model, k), m, ordered = c("x1", "x2", "x3"), ...))
}
for (k in con) {
  a <- ordered_fit(1, k)
  b <- ordered_fit(1000, k)
  near(loadings(b), loadings(a), 1e-3)
  near(chisq(b), chisq(a), 1e-3)
}

## a nonlinear constraint, ML ------------------------------------------------

a <- quiet(cfa(paste0(model, con[3]), d))
b <- quiet(cfa(paste0(model, con[3]), d * 1000, rescale_data = FALSE))
near(loadings(b), loadings(a), 1e-3)
near(chisq(b), chisq(a), 1e-3)

## a constraint for one parameter, and the internal rescaling -----------------

# a > 1 is an active bound, so the result is the same as with a == 1
fixed <- quiet(cfa("f =~ x1 + 1*x2 + x3 \n g =~ x4 + x5 + x6", d))
for (unit in list(rep(1000, 6), c(1000, 4000, 1, 1, 1, 0.01))) {
  bound <- unit[2] / unit[1]
  e <- as.data.frame(Map(`*`, d, unit))
  for (syntax in c("a*x2 + x3 \n a > %s", "x3 + lower(%s)*x2")) {
    fit <- quiet(suppressMessages(cfa(paste0(
      "g =~ x4 + x5 + x6 \n f =~ x1 + ", sprintf(syntax, bound)
    ), e)))
    stopifnot(!is.null(fit@Options$.rescale.cj)) # it was rescaled
    pt <- parTable(fit)
    near(pt$est[pt$op == "=~" & pt$rhs == "x2"] / bound, 1, 1e-5)
    near(chisq(fit), chisq(fixed), 1e-3)
  }
}
# an upper bound, and a bound that is not active
free <- quiet(cfa(model, d))
fit <- quiet(suppressMessages(cfa(paste(model, "\n a < 0.3"), d * 1000)))
near(coef(fit)["a"], 0.3, 1e-5)
fit <- quiet(suppressMessages(cfa(paste(model, "\n a < 5"), d * 1000)))
near(loadings(fit), loadings(free), 1e-3)
near(sqrt(vcov(fit)["a", "a"]), sqrt(vcov(free)["a", "a"]), 1e-4)

## two levels ----------------------------------------------------------------

model <- "level: 1 \n fw =~ y1 + a*y2 + b*y3 \n fw ~ x1 + x2
          level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1"
all_v <- c("y1", "y2", "y3", "x1", "x2", "w1")
two <- function(unit, v = all_v, k = "") {
  e <- Demo.twolevel[Demo.twolevel$cluster <= 100, ]
  e[v] <- e[v] * unit
  quiet(sem(paste0(model, k), e, cluster = "cluster", se = "none"))
}
for (k in con) {
  a <- two(1, k = k)
  for (unit in if (k == "") c(100, 0.01, 0.001) else 100) {
    b <- two(unit, k = k)
    near(loadings(b), loadings(a), 2e-3)
    near(chisq(b), chisq(a), 2e-3)
  }
}
# a covariate with a small variance (fixed.x = TRUE)
a <- two(1)
for (v in c("x1", "w1")) near(chisq(two(0.02, v = v)), chisq(a), 1e-3)
# the saturated model: the covariance matrices have the units of the data
h1 <- function(fit) lapply(lavTech(fit, "h1")[1:2], function(x) x$cov)
near(unlist(h1(two(0.001))) / 1e-6, unlist(h1(a)), 0.01)
# bootstrap samples: the scaling of the parameters without the saturated model
boot <- lapply(c(1, 100, 0.01), function(unit) {
  e <- Demo.twolevel[Demo.twolevel$cluster <= 60, ]
  e[all_v] <- e[all_v] * unit
  fit <- quiet(sem(model, e, cluster = "cluster", se = "bootstrap",
                   bootstrap = 3, iseed = 1))
  lavInspect(fit, "boot")[, 1:4]
})
near(boot[[2]], boot[[1]], 2e-3)
near(boot[[3]], boot[[1]], 2e-3)

## no false alarms -----------------------------------------------------------

# ULS for one factor and variables with very different units (data with two
# factors): the gradient in the standardized metric is not zero, but all
# attempts have the same solution, so it must not be rejected
set.seed(502)
eta <- matrix(rnorm(600), 300)
eta[, 2] <- 0.5 * eta[, 1] + eta[, 2]
y <- eta %*% rbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, 1, 1)) +
  matrix(rnorm(1800), 300)
y <- as.data.frame(sweep(y, 2, c(1, 10, 100, 0.1, 30, 3), "*") + 3)
names(y) <- paste0("y", 1:6)
fit <- quiet(cfa("f =~ NA*y1 + y2 + y3 + y4 + y5 + y6 \n f ~~ 1*f", y,
                 estimator = "ULS", se = "none"))
stopifnot(lavInspect(fit, "converged"))
