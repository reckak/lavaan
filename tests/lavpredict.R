# tests for lavPredict(): the factor scores are compared with an independent
# computation (that does not use any lavaan code), and with properties that
# must always hold
library(lavaan)

# all scores are compared on the scale of the factors (with variance 1)
check <- function(x, y, tol) {
  x <- unname(matrix(as.numeric(x), NROW(x)))
  y <- unname(matrix(as.numeric(y), NROW(y)))
  stopifnot(identical(dim(x), dim(y)), identical(is.na(x), is.na(y)))
  same <- is.na(x) | x == y # including infinite scores
  stopifnot(all(is.finite(x[!same])), all(abs(x[!same] - y[!same]) < tol))
}

## independent computation -------------------------------------------------

# log(pnorm(b) - pnorm(a)), also far in the tails
log_interval <- function(a, b) {
  flip <- a > 0
  lo <- ifelse(flip, -b, a)
  up <- ifelse(flip, -a, b)
  l1 <- pnorm(up, log.p = TRUE)
  l1 + log1p(-exp(pnorm(lo, log.p = TRUE) - l1))
}

# minus the log-posterior, with gradient and Hessian, for one case; 'par' has
# the loadings, the thresholds (NULL for a numeric item), the intercepts, the
# residual variances, and the inverse of the factor covariance matrix; the
# means of the factors are zero
posterior <- function(eta, y, par) {
  f <- 0.5 * sum(eta * (par$vinv %*% eta))
  g <- as.numeric(par$vinv %*% eta)
  h <- par$vinv
  for (j in which(!is.na(y))) {
    l <- par$lambda[j, ]
    s <- sqrt(par$theta[j])
    m <- par$nu[j] + sum(l * eta)
    if (is.null(par$tau[[j]])) {
      z <- (y[j] - m) / s
      f <- f - dnorm(z, log = TRUE)
      d1 <- z
      d2 <- 1
    } else {
      cuts <- (c(-Inf, par$tau[[j]], Inf)[y[j] + 0:1] - m) / s
      logp <- log_interval(cuts[1], cuts[2])
      dens <- exp(dnorm(cuts, log = TRUE) - logp)
      f <- f - logp
      d1 <- dens[1] - dens[2]
      cuts[is.infinite(cuts)] <- 0
      d2 <- d1^2 + cuts[2] * dens[2] - cuts[1] * dens[1]
    }
    g <- g - l * d1 / s
    h <- h + tcrossprod(l) * d2 / s^2
  }
  list(f = f, g = g, h = h)
}

# posterior mode (EBM), and the standard errors
ref_mode <- function(y, par) {
  eta <- numeric(ncol(par$lambda))
  cur <- posterior(eta, y, par)
  for (i in 1:200) {
    step <- solve(cur$h, cur$g)
    if (max(abs(step)) < 1e-10) break
    a <- 1
    repeat {
      new <- posterior(eta - a * step, y, par)
      if (is.finite(new$f) && new$f <= cur$f + 1e-12) break
      a <- a / 2
    }
    eta <- eta - a * step
    cur <- new
  }
  c(eta, sqrt(diag(solve(cur$h))))
}

# posterior mean (EAP), and the standard deviations: a fine grid around the mode
ref_mean <- function(y, par) {
  mode <- ref_mode(y, par)
  d <- length(mode) / 2
  grid <- as.matrix(expand.grid(lapply(seq_len(d), function(k) {
    mode[k] + mode[d + k] * seq(-7, 7, length.out = c(281, 71)[d])
  })))
  f <- apply(grid, 1, function(eta) posterior(eta, y, par)$f)
  w <- exp(min(f) - f)
  w <- w / sum(w)
  m <- colSums(w * grid)
  c(m, sqrt(colSums(w * grid^2) - m^2))
}

## models with known (fixed) parameters ------------------------------------

make_model <- function(lambda, psi, theta, tau, nu = numeric(length(theta)),
                       extra = NULL) {
  item <- paste0("y", seq_along(theta))
  ord <- !vapply(tau, is.null, NA)
  nf <- ncol(lambda)
  model <- c(
    vapply(seq_len(nf), function(k) {
      i <- which(lambda[, k] != 0)
      paste0("f", k, " =~ ", paste0(lambda[i, k], "*", item[i],
                                    collapse = " + "))
    }, ""),
    outer(seq_len(nf), seq_len(nf), function(i, j) {
      ifelse(i <= j, paste0("f", i, " ~~ ", psi[cbind(c(i), c(j))], "*f", j),
             "")
    }),
    paste0(item, " ~~ ", theta, "*", item),
    paste0(item, " ~ ", nu, "*1"),
    unlist(lapply(which(ord), function(j) {
      paste0(item[j], " | ", paste0(tau[[j]], "*t", seq_along(tau[[j]]),
                                    collapse = " + "))
    })),
    extra
  )
  # data with all categories, only needed to set up the model
  dat <- as.data.frame(lapply(seq_along(theta), function(j) {
    if (ord[j]) {
      sample(rep_len(seq_len(length(tau[[j]]) + 1L), 100L))
    } else {
      rnorm(100L, nu[j])
    }
  }), col.names = item)
  fit <- suppressWarnings(lavaan(
    paste(model, collapse = "\n"), dat,
    ordered = if (any(ord)) item[ord], do.fit = FALSE, meanstructure = TRUE,
    parameterization = if (any(ord)) "theta" else "default",
    missing = if (any(ord)) "pairwise" else "ml"
  ))
  list(fit = fit, par = list(
    lambda = lambda, theta = theta, tau = tau, nu = nu, vinv = solve(psi)
  ))
}

# responses, for given scores
responses <- function(eta, par, fraction_missing = 0.2) {
  y <- vapply(seq_along(par$theta), function(j) {
    x <- par$nu[j] + eta %*% par$lambda[j, ] +
      rnorm(nrow(eta), 0, sqrt(par$theta[j]))
    if (is.null(par$tau[[j]])) x else findInterval(x, par$tau[[j]]) + 1
  }, numeric(nrow(eta)))
  y[runif(length(y)) < fraction_missing] <- NA
  y[nrow(y), ] <- NA # an empty row
  colnames(y) <- paste0("y", seq_along(par$theta))
  as.data.frame(y)
}

scores <- function(fit, ...) {
  out <- lavPredict(fit, se = "standard", ...)
  cbind(unclass(out), attr(out, "se")[[1]])
}

reference <- function(fun, dat, par) {
  t(apply(dat, 1, function(y) {
    if (all(is.na(y))) rep(NA_real_, 2 * ncol(par$lambda)) else fun(y, par)
  }))
}

set.seed(20261227)
t4 <- c(-1, 0.1, 1.2)
lambda1 <- matrix(c(0.8, 0.7, 0.6, 0.9, 0.5))
lambda2 <- cbind(c(0.8, 0.7, 0.9, 0.3, 0, 0), c(0, 0, 0, 0.6, 0.8, 0.7))
psi2 <- matrix(c(1, 0.4, 0.4, 1), 2)
extreme <- rbind(c(8, 8), c(-8, -8), c(8, -8), c(0, 6))
eta2 <- rbind(matrix(rnorm(24), 12), extreme, 0)

models <- list(
  one_factor = make_model(lambda1, matrix(1), 1 - lambda1[, 1]^2,
                          list(0, t4, 0.5, t4, c(-0.5, 0.5))),
  two_factors = make_model(lambda2, psi2, rep(0.5, 6), rep(list(t4), 6)),
  mixed = make_model(lambda2, psi2, c(0.4, 0.5, 0.5, 0.6, 0.3, 0.5),
                     list(NULL, t4, 0, NULL, t4, t4),
                     nu = c(3, 0, 0, -2, 0, 0)),
  # high loadings, thresholds that are far away or (almost) the same
  difficult = make_model(lambda1 * 5, matrix(1), rep(0.25, 5), list(
    c(-6, 6), t4, c(0, 1e-05, 1), c(-20, 0, 20), c(2, 3)
  ))
)

## 1. scores and standard errors: EBM and EAP -------------------------------

for (name in names(models)) {
  x <- models[[name]]
  dat <- responses(eta2[, seq_len(ncol(x$par$lambda)), drop = FALSE], x$par)
  check(scores(x$fit, newdata = dat), reference(ref_mode, dat, x$par), 1e-06)
  if (name != "difficult") { # (needs more nodes)
    check(scores(x$fit, newdata = dat, method = "EAP"),
          reference(ref_mean, dat, x$par), 1e-03)
  }
}

## 2. residual covariances ---------------------------------------------------

# y1 and y2 are correlated, given the factor
rho <- 0.5
x <- make_model(lambda1, matrix(1), rep(0.5, 5), rep(list(t4), 5),
                extra = paste0("y1 ~~ ", rho * 0.5, "*y2"))
dat <- rbind(responses(matrix(c(-1, 0, 1, 2, 0)), x$par, 0), 1, 4)[-5, ]
s <- scores(x$fit, newdata = dat)
par3 <- x$par
par3$lambda <- lambda1[3:5, , drop = FALSE]
par3$theta <- rep(0.5, 3)
objective <- function(eta, y) {
  cuts <- c(-Inf, t4, Inf)
  a <- (cuts[y[1:2]] - lambda1[1:2] * eta) / sqrt(0.5)
  b <- (cuts[y[1:2] + 1] - lambda1[1:2] * eta) / sqrt(0.5)
  pair <- integrate(function(z) {
    dnorm(z) * (pnorm((b[2] - rho * z) / sqrt(1 - rho^2)) -
                  pnorm((a[2] - rho * z) / sqrt(1 - rho^2)))
  }, max(a[1], -10), min(b[1], 10), rel.tol = 1e-12)$value
  posterior(eta, y[3:5], par3)$f - log(pair)
}
for (i in seq_len(nrow(dat))) {
  y <- as.numeric(dat[i, ])
  f <- vapply(s[i, 1] + c(-0.01, 0, 0.01), objective, 0, y = y)
  h <- (f[1] - 2 * f[2] + f[3]) / 1e-04
  stopifnot(abs(f[3] - f[1]) / 0.02 / h < 1e-04) # distance from the mode
  stopifnot(abs(s[i, 2] - 1 / sqrt(h)) < 1e-04)
}

## 3. ML: infinite scores ----------------------------------------------------

x <- models$one_factor
dat <- as.data.frame(rbind(
  c(1, 1, 1, 1, 1), c(2, 4, 2, 4, 3), c(1, NA, 1, NA, NA),
  c(2, 1, 1, 1, 1), c(1, 2, 2, 3, 2), NA
))
names(dat) <- paste0("y", 1:5)
ml <- lavPredict(x$fit, newdata = dat, method = "ML")
stopifnot(identical(as.numeric(ml)[1:3], c(-Inf, Inf, -Inf)))
stopifnot(is.finite(ml[4:5]), is.na(ml[6]))
# the finite scores: the maximum of the likelihood
flat <- x$par
flat$vinv <- matrix(0)
for (i in 4:5) {
  stopifnot(abs(posterior(ml[i], as.numeric(dat[i, ]), flat)$g) < 1e-03)
}
# a second factor is not affected by an infinite score for the first factor
x <- make_model(lambda2 * (lambda2 > 0.3), psi2, rep(0.5, 6),
                rep(list(t4), 6))
dat <- as.data.frame(rbind(c(1, 1, 1, 2, 3, 2), c(4, 4, 4, 2, 3, 2)))
names(dat) <- paste0("y", 1:6)
ml <- lavPredict(x$fit, newdata = dat, method = "ML")
stopifnot(identical(as.numeric(ml[, 1]), c(-Inf, Inf)))
stopifnot(is.finite(ml[, 2]), abs(ml[1, 2] - ml[2, 2]) < 1e-06)

## 4. numeric data: closed form, with missing values -------------------------

x <- make_model(lambda2, psi2, rep(0.5, 6), vector("list", 6), nu = 1:6)
dat <- responses(eta2, x$par)
dat[1, 1:4] <- NA # nothing is observed for the first factor
closed_form <- function(y, par, vinv) {
  o <- which(!is.na(y))
  a <- t(par$lambda[o, , drop = FALSE]) / rep(par$theta[o], each = 2)
  h <- a %*% par$lambda[o, , drop = FALSE] + vinv
  k <- which(diag(h) > 0)
  out <- rep(NA_real_, 4)
  if (length(o) > 0L && (length(k) == 1L || rcond(h) > 1e-10)) {
    v <- solve(h[k, k])
    out[c(k, 2 + k)] <- c(v %*% a[k, , drop = FALSE] %*% (y - par$nu)[o],
                          sqrt(diag(v)))
  }
  out
}
s <- scores(x$fit, newdata = dat)
check(s, t(apply(dat, 1, closed_form, x$par, x$par$vinv)), 1e-08)
s <- scores(x$fit, newdata = dat, method = "ML")
r <- t(apply(dat, 1, closed_form, x$par, matrix(0, 2, 2)))
i <- which(rowSums(is.na(r)) == 0L)
check(s[i, ], r[i, ], 1e-08)

## 5. properties, for an estimated model --------------------------------------

n <- 300
eta <- matrix(rnorm(2 * n), n) %*% chol(psi2)
dat <- responses(eta, models$two_factors$par, 0.1)[-n, ]
n <- n - 1
items <- paste0("y", 1:6)
model <- "f1 =~ y1 + y2 + y3 \n f2 =~ y4 + y5 + y6 \n y1 ~~ y4"
fit_cfa <- function(dat, model, ...) {
  suppressWarnings(cfa(model, dat, ordered = items, missing = "pairwise", ...))
}
fit <- fit_cfa(dat, model, std.lv = TRUE)
fit_marker <- fit_cfa(dat, model)
fit_theta <- fit_cfa(dat, model, std.lv = TRUE, parameterization = "theta")
reversed <- as.data.frame(5 - as.matrix(dat))
fit_reversed <- fit_cfa(reversed, model, std.lv = TRUE)
sds <- sqrt(diag(lavInspect(fit_marker, "cov.lv")))
rows <- c(5, 1, 5, 77)
for (method in c("EBM", "ML", "EAP")) {
  s <- lavPredict(fit, method = method)
  check(lavPredict(fit_marker, method = method) / rep(sds, each = n), s, 1e-03)
  check(lavPredict(fit_theta, method = method), s, 1e-03)
  check(-lavPredict(fit_reversed, method = method), s, 1e-03)
  # new data: a few rows, one row, another order of the variables
  check(lavPredict(fit, newdata = dat, method = method), s, 1e-10)
  check(lavPredict(fit, newdata = dat[rows, 6:1], method = method),
        s[rows, ], 1e-10)
  check(lavPredict(fit, newdata = dat[77, ], method = method),
        s[77, , drop = FALSE], 1e-10)
}
# the other optimizer: the same scores, but less accurate
check(lavPredict(fit, newdata = dat[1:20, ], optim_method = "bfgs"),
      lavPredict(fit, newdata = dat[1:20, ]), 1e-02)

# an item that is missing for all cases: the same as a model without this item
x <- models$two_factors
part <- make_model(lambda2[-6, ], psi2, rep(0.5, 5), rep(list(t4), 5))
new <- dat[1:20, ]
new$y6 <- NA
for (method in c("EBM", "ML", "EAP")) {
  check(lavPredict(x$fit, newdata = new, method = method),
        lavPredict(part$fit, newdata = new[-6], method = method), 1e-08)
}

## 6. groups with other items, or with another order of the items -------------

n <- 200
f <- rnorm(2 * n)
dat <- outer(f, c(0.8, 0.7, 0.6, 0.8, 0.7)) + matrix(rnorm(10 * n, 0, 0.6), 2 * n)
dat[, -2] <- apply(dat[, -2], 2, findInterval, t4) + 1 # y2 is numeric
dat <- as.data.frame(dat)
names(dat) <- paste0("y", 1:5)
dat$g <- rep(1:2, each = n)
items <- c("y1", "y3", "y4", "y5")
for (model2 in c("f =~ y1 + y3 + y4 + y5", "f =~ y4 + y3 + y2 + y1")) {
  fit <- suppressWarnings(cfa(
    paste("group: 1 \n f =~ y1 + y2 + y3 + y4 \n group: 2 \n", model2),
    dat, ordered = items, group = "g", std.lv = TRUE
  ))
  fit2 <- suppressWarnings(cfa(model2, dat[dat$g == 2, ], ordered = items,
                               std.lv = TRUE))
  for (method in c("EBM", "ML", "EAP")) {
    check(lavPredict(fit, method = method)[[2]],
          lavPredict(fit2, method = method), 1e-03)
  }
  check(lavPredict(fit, optim_method = "bfgs")[[2]][1:20, ],
        lavPredict(fit2)[1:20, ], 1e-02)
}

## 7. a covariate with a direct effect on an item (conditional.x = TRUE) ------

n <- 200
dat <- as.data.frame(matrix(0, n, 4, dimnames = list(NULL, paste0("y", 1:4))))
dat[] <- lapply(1:4, function(j) sample(rep_len(1:4, n)))
dat$x <- rnorm(n, 5)
loadings <- c(0.8, 0.7, 0.6, 0.9)
fit <- suppressWarnings(sem(paste(
  "f =~ 0.8*y1 + 0.7*y2 + 0.6*y3 + 0.9*y4 \n f ~~ 1*f \n y3 ~ 0.4*x",
  paste0("y", 1:4, " ~~ 0.5*y", 1:4, collapse = "\n"),
  paste0("y", 1:4, " | ", t4[1], "*t1 + ", t4[2], "*t2 + ", t4[3], "*t3",
         collapse = "\n"),
  sep = "\n"
), dat, ordered = paste0("y", 1:4), do.fit = FALSE, conditional.x = TRUE,
parameterization = "theta"))
stopifnot(isTRUE(lavInspect(fit, "options")$conditional.x))
ref <- vapply(1:30, function(i) {
  par <- list(lambda = matrix(loadings), theta = rep(0.5, 4), vinv = matrix(1),
              nu = c(0, 0, 0.4 * dat$x[i], 0), tau = rep(list(t4), 4))
  ref_mode(as.numeric(dat[i, 1:4]), par)[1]
}, 0)
check(lavPredict(fit)[1:30, 1], ref, 1e-06)
check(lavPredict(fit, newdata = dat[1:30, ], optim_method = "bfgs"), ref, 1e-02)
yhat <- lavPredict(fit, type = "yhat")[, "y3"]
scale <- lavInspect(fit, "est")$delta["y3", 1]
check(yhat, scale * (0.6 * lavPredict(fit)[, 1] + 0.4 * dat$x), 1e-06)

## 8. a latent variable with a large variance, and scores that are far away ---

for (sd in c(100, 1000, 1e5)) {
  x <- make_model(lambda1 / sd, matrix(sd^2), 1 - lambda1[, 1]^2,
                  models$one_factor$par$tau)
  dat <- responses(eta2[, 1, drop = FALSE], models$one_factor$par)
  for (method in c("EBM", "ML", "EAP")) {
    check(
      lavPredict(x$fit, newdata = dat, method = method) / sd,
      lavPredict(models$one_factor$fit, newdata = dat, method = method),
      1e-03
    )
  }
}
x <- models$mixed
dat <- responses(eta2, x$par, 0)
dat$y1[1] <- 1e4
# (the scores only: the second derivatives are less accurate, in both)
check(lavPredict(x$fit, newdata = dat[1, ]),
      reference(ref_mode, dat[1, ], x$par)[, 1:2, drop = FALSE], 1e-05)

## 9. (almost) perfect residual correlations -----------------------------------

pbinorm <- getFromNamespace("pbinorm", "lavaan")
for (rho in c(-0.999, -0.95, -0.5, 0.5, 0.95, 0.999)) {
  for (h in c(-1, 0.5)) {
    pair <- integrate(function(z) {
      dnorm(z) * pnorm((rho * z - 0.2) / sqrt(1 - rho^2))
    }, h, 10, rel.tol = 1e-10, subdivisions = 1000)$value
    stopifnot(abs(pbinorm(upper_x = Inf, upper_y = Inf, lower_x = h,
                          lower_y = 0.2, rho = rho) - pair) < 1e-08)
  }
}
stopifnot(abs(pbinorm(upper_x = Inf, upper_y = 0, rho = -0.99) - 0.5) < 1e-12)

## 10. two levels: a within covariate with a non-zero mean ---------------------

ncluster <- 60
size <- 5
cl <- rep(seq_len(ncluster), each = size)
n <- ncluster * size
x <- rnorm(n)
y <- outer(0.5 * x + rnorm(n) + rnorm(ncluster, 0, 0.7)[cl], c(1, 0.8, 0.7)) +
  matrix(rnorm(3 * ncluster, 0, 0.3), ncluster)[cl, ] +
  matrix(rnorm(3 * n, 0, 0.6), n)
dat <- data.frame(y, x, cl)
names(dat)[1:3] <- paste0("y", 1:3)
model <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x
          level: 2 \n fb =~ y1 + y2 + y3"
for (missing in c("listwise", "ml")) {
  if (missing == "ml") dat[cbind(1:20 * 7, 1:20 %% 3 + 1)] <- NA
  shifted <- transform(dat, x = x + 5)
  fit <- suppressWarnings(sem(model, dat, cluster = "cl", missing = missing))
  fit5 <- suppressWarnings(sem(model, shifted, cluster = "cl",
                               missing = missing))
  slope <- lavInspect(fit, "est")$within$beta["fw", "x"]
  # adding a constant to the covariate only shifts the level-1 scores
  check(lavPredict(fit5, level = 2), lavPredict(fit, level = 2), 1e-03)
  check(lavPredict(fit5, level = 1), lavPredict(fit, level = 1) + 5 * slope,
        1e-02)
  stopifnot(abs(mean(lavPredict(fit5, level = 2))) < 0.05)
}

## 11. parallel = "snow": the nodes must use this version of lavaan -----------

x <- models$one_factor
dat <- responses(eta2[, 1, drop = FALSE], x$par)
for (optim_method in c("newton", "bfgs")) {
  check(lavPredict(x$fit, newdata = dat, optim_method = optim_method,
                   parallel = "snow", ncpus = 2),
        lavPredict(x$fit, newdata = dat, optim_method = optim_method), 1e-10)
}

## 12. two levels and multiple groups: the same as separate models -------------

ncluster <- 80
cl <- rep(seq_len(ncluster), each = size)
n <- ncluster * size
g <- rep(1:2, each = n / 2)
x <- rnorm(n, 2)
w <- rnorm(ncluster)[cl]
y <- outer(0.4 * x + rnorm(n) + (0.5 * w + rnorm(ncluster, 0, 0.7)[cl]),
           c(1, 0.8, 0.7)) +
  matrix(rnorm(3 * ncluster, 0, 0.3), ncluster)[cl, ] +
  matrix(rnorm(3 * n, 0, 0.6), n)
dat <- data.frame(y, x, w, cl, g)
names(dat)[1:3] <- paste0("y", 1:3)
within <- "level: 1 \n fw =~ y1 + y2 + y3"
between <- "level: 2 \n fb =~ y1 + y2 + y3"
models2 <- list(
  c(paste(within, "\n", between), paste(within, "\n", between)),
  # other variables in the second group
  c(paste(within, "\n", between, "\n fb ~ w"),
    paste(within, "\n fw ~ x \n", between))
)
for (model in models2) {
  fit <- suppressWarnings(sem(
    paste("group: 1 \n", model[1], "\n group: 2 \n", model[2]),
    dat, group = "g", cluster = "cl"
  ))
  for (group in 1:2) {
    fit1 <- suppressWarnings(sem(model[group], dat[dat$g == group, ],
                                 cluster = "cl"))
    for (level in 1:2) {
      s <- lavPredict(fit, level = level, rel = TRUE)
      s1 <- lavPredict(fit1, level = level, rel = TRUE)
      check(s[[group]], s1, 5e-03)
      check(attr(s, "rel")[[group]], unlist(attr(s1, "rel")), 5e-03)
      check(lavPredict(fit, level = level, newdata = dat)[[group]],
            s[[group]], 1e-08)
    }
  }
}
fit <- suppressWarnings(sem(
  paste("group: 1 \n", models2[[1]][1], "\n group: 2 \n", models2[[1]][2]),
  dat, group = "g", cluster = "cl"
))
fit1 <- suppressWarnings(sem(models2[[1]][2], dat[dat$g == 2, ],
                             cluster = "cl"))
for (level in 1:2) {
  check(attr(lavPredict(fit, level = level, mdist = TRUE), "mdist")[[2]],
        unlist(attr(lavPredict(fit1, level = level, mdist = TRUE), "mdist")),
        5e-02)
}

## 13. two levels: standard errors --------------------------------------------

size <- rep(c(1, 3, 8), 30)
cl <- rep(seq_along(size), size)
n <- length(cl)
y <- outer(rnorm(n) + rnorm(90, 0, 0.7)[cl], c(1, 0.8, 0.7)) +
  matrix(rnorm(3 * 90, 0, 0.3), 90)[cl, ] + matrix(rnorm(3 * n, 0, 0.6), n)
dat <- data.frame(y, cl)
names(dat)[1:3] <- paste0("y", 1:3)
for (missing in c("listwise", "ml")) {
  if (missing == "ml") dat[cbind(1:40 * 7, 1:40 %% 3 + 1)] <- NA
  fit <- suppressWarnings(cfa(paste(within, "\n", between), dat,
                              cluster = "cl", missing = missing))
  est <- lavInspect(fit, "est")
  sigma <- lapply(lavInspect(fit, "implied"), "[[", "cov")
  cov_y_eta <- lapply(est, function(x) x$lambda %*% x$psi)
  se1 <- attr(lavPredict(fit, level = 1, se = "standard"), "se")[[1]]
  se2 <- attr(lavPredict(fit, level = 2, se = "standard"), "se")[[1]]
  stopifnot(nrow(se1) == n, nrow(se2) == 90)
  for (j in 1:9) {
    # all the observed values of this cluster
    rows <- which(dat$cl == j)
    obs <- which(!is.na(t(dat[rows, 1:3])))
    s <- matrix(1, size[j], size[j]) %x% sigma[[2]] +
      diag(size[j]) %x% sigma[[1]]
    s_inv <- solve(s[obs, obs])
    v <- rep(cov_y_eta[[2]], size[j])[obs]
    check(se2[j, 1], sqrt(est[[2]]$psi - v %*% s_inv %*% v), 1e-06)
    v <- (diag(size[j]) %x% cov_y_eta[[1]])[obs, , drop = FALSE]
    check(se1[rows, 1],
          sqrt(est[[1]]$psi[1] - diag(t(v) %*% s_inv %*% v)), 1e-06)
  }
}

## 14. ML scores of factors without observed indicators -----------------------

items <- paste0("y", 1:6)
g <- c(0.7, 0.6)
model <- paste(
  "f1 =~ 0.8*y1 + 0.7*y2 + 0.6*y3 \n f2 =~ 0.9*y4 + 0.7*y5 + 0.5*y6",
  "h =~ 0.7*f1 + 0.6*f2 \n h ~~ 1*h \n f1 ~~ 0.51*f1 \n f2 ~~ 0.64*f2",
  paste0(items, " ~~ 0.5*", items, collapse = "\n"),
  paste0(items, " | ", t4[1], "*t1 + ", t4[2], "*t2 + ", t4[3], "*t3",
         collapse = "\n"),
  sep = "\n"
)
dat <- as.data.frame(matrix(rep_len(1:4, 6 * 40), 40))
dat[] <- lapply(dat, sample)
names(dat) <- items
fit <- suppressWarnings(cfa(model, dat, ordered = items, do.fit = FALSE,
                            parameterization = "theta", missing = "pairwise"))
dat <- dat[1:12, ]
dat[1, 1:3] <- NA
dat[2, 2:6] <- NA
dat[3, ] <- NA
dat[4, ] <- 4
dat[5, ] <- 1
s <- lavPredict(fit, newdata = dat, method = "ML", se = "standard")
se <- attr(s, "se")[[1]]
stopifnot(is.na(s[1, "f1"]), is.finite(s[1, "f2"]), is.na(s[2, "f2"]),
          all(is.na(s[3, ])), all(s[4, ] == Inf), all(s[5, ] == -Inf))
# given h, the indicators of f1 and f2 are independent: integrate over f1/f2
z <- seq(-8, 8, 0.02)
lambda <- c(0.8, 0.7, 0.6, 0.9, 0.7, 0.5)
minus_loglik <- function(h, y) {
  out <- 0.5e-05 * h^2
  for (k in 1:2) {
    f <- g[k] * h + sqrt(1 - g[k]^2) * z
    lik <- dnorm(z)
    for (i in 3 * k - 2:0) {
      if (is.na(y[i])) next
      b <- (c(-Inf, t4, Inf)[y[i] + 0:1] - rep(lambda[i] * f, each = 2)) /
        sqrt(0.5)
      lik <- lik * (pnorm(b[c(FALSE, TRUE)]) - pnorm(b[c(TRUE, FALSE)]))
    }
    out <- out - log(sum(lik) * 0.02)
  }
  out
}
for (i in 6:12) {
  y <- as.numeric(dat[i, ])
  ref <- optimize(minus_loglik, c(-20, 20), y = y, tol = 1e-08)$minimum
  check(s[i, "h"], ref, 1e-05)
  hess <- (minus_loglik(ref + 0.01, y) + minus_loglik(ref - 0.01, y) -
             2 * minus_loglik(ref, y)) / 1e-04
  check(se[i, "h"], 1 / sqrt(hess), 1e-03)
}
# "bfgs" does not return infinite scores for f1 and f2
s2 <- lavPredict(fit, newdata = dat[1:8, ], method = "ML",
                 optim_method = "bfgs")
stopifnot(identical(is.na(s2), is.na(s[1:8, ])))
check(s2[, "h"], s[1:8, "h"], 1e-08)

## 15. mdist: covariates, higher-order factors, observed dependent variables --

HS <- HolzingerSwineford1939
d2 <- function(fit, ...) {
  unlist(attr(lavPredict(fit, mdist = TRUE, ...), "mdist"))
}
model <- "f =~ x1 + x2 + x3 \n f ~ ageyr \n x4 ~ f"
fit <- sem(model, HS)
s <- lavPredict(fit, se = "standard")
psi <- lavInspect(fit, "cov.lv")[1]
ref <- (s[, 1] - lavInspect(fit, "mean.lv")[1])^2 /
  (psi - attr(s, "se")[[1]][1]^2)
check(d2(fit), ref, 1e-06)
fit2 <- sem(model, HS, conditional.x = TRUE, fixed.x = TRUE)
for (type in c("lv", "resid")) {
  for (method in c("EBM", "ML")) {
    check(d2(fit2, type = type, method = method),
          d2(fit, type = type, method = method), 1e-03)
  }
}
# with three factors, the second-order model is equivalent to the first-order
# model
model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f3 =~ x7 + x8 + x9"
fit <- cfa(model, HS)
fit2 <- cfa(paste(model, "\n h =~ f1 + f2 + f3"), HS)
for (type in c("lv", "resid", "yhat")) {
  check(d2(fit2, type = type), d2(fit, type = type), 1e-03)
}
check(d2(fit, type = "yhat"), d2(fit), 1e-06)

## 16. input that can not be used ---------------------------------------------

message_of <- function(expr) {
  tryCatch({
    expr
    ""
  }, error = function(e) gsub("[[:space:]]+", " ", conditionMessage(e)))
}
for (k in c(1, 2, 4)) {
  stopifnot(grepl(paste("eta has", k, "column"), message_of(
    lavPredict(fit, type = "yhat", eta = matrix(0, nrow(HS), k))
  )))
}
stopifnot(message_of(lavPredict(fit, type = "yhat", eta = c(0, 0, 0))) == "")
# rows without any observed value
fit <- cfa(model, HS, missing = "ml")
new <- HS[1:2, ]
new[paste0("x", 1:9)] <- NA
s <- lavPredict(fit, newdata = new)
stopifnot(identical(dim(s), c(2L, 3L)), all(is.na(s)))
# ordered variables, two levels
dat <- Demo.twolevel
items <- paste0("y", 1:3)
dat[items] <- lapply(dat[items], function(x) findInterval(x, c(-1, 1)) + 1L)
fit <- suppressWarnings(cfa(paste(within, "\n", between), dat,
                            cluster = "cluster", ordered = items,
                            estimator = "WLSMV"))
stopifnot(grepl("two-level models with ordered",
                message_of(lavPredict(fit, level = 2))))

## 17. type = "yhat": regressions among the latent variables ------------------

# given the latent variables, the predicted values do not depend on these
# regressions (also if there is an observed dependent variable)
model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f2 ~ f1 \n x9 ~ f2"
items <- paste0("x", c(1:6, 9))
dat <- HS
dat[items] <- lapply(HS[items], function(x) {
  findInterval(x, quantile(x, c(0.3, 0.7))) + 1L
})
for (ordered in c(FALSE, TRUE)) {
  if (ordered) {
    fit <- suppressWarnings(sem(model, dat, ordered = items))
  } else {
    fit <- sem(model, HS, meanstructure = TRUE)
  }
  est <- lavInspect(fit, "est")
  s <- lavPredict(fit)
  yhat <- lavPredict(fit, type = "yhat")
  slopes <- est$lambda[items, 1:2]
  slopes["x9", ] <- est$beta["x9", 1:2]
  nu <- est$nu[items, 1] + c(rep(0, 6), est$alpha["x9", 1])
  delta <- if (ordered) est$delta[items, 1] else rep(1, 7)
  ref <- t((tcrossprod(slopes, s) + nu) * delta)
  check(yhat[, items], ref, 1e-08)
  if (!ordered) {
    check(lavPredict(fit, type = "resid")[, items],
          as.matrix(HS[items]) - ref, 1e-08)
  }
}

## 18. observed dependent variables -------------------------------------------

# if an observed variable depends on a latent variable, it has a residual
# covariance with the other dependent variables (added by default)
# continuous data: E(eta | y) and V(eta | y)
model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n"
models <- c(
  covariance = paste(model, "f2 ~ f1 \n x9 ~ f1"),
  chain = paste(model, "f2 ~ f1 \n x8 ~ f1 \n x9 ~ x8 + f1"),
  mediator = paste(model, "x9 ~ f1 \n f2 ~ x9 + f1")
)
lv <- c("f1", "f2")
for (model in models) {
  fit <- sem(model, HS, meanstructure = TRUE)
  est <- lavInspect(fit, "est")
  ib_inv <- solve(diag(nrow(est$psi)) - est$beta)
  veta <- ib_inv %*% est$psi %*% t(ib_inv)
  dimnames(veta) <- dimnames(est$psi)
  sigma <- unclass(fitted(fit)$cov)
  cov_y_eta <- (est$lambda %*% veta)[rownames(sigma), lv]
  weights <- t(solve(sigma, cov_y_eta))
  y <- t(as.matrix(HS[rownames(sigma)])) - as.numeric(fitted(fit)$mean)
  mu <- drop(ib_inv %*% est$alpha)
  names(mu) <- rownames(veta)
  s <- lavPredict(fit, se = "standard")
  check(s, t(weights %*% y + mu[lv]), 1e-06)
  check(attr(s, "se")[[1]][1, lv],
        sqrt(diag(veta[lv, lv] - weights %*% cov_y_eta)), 1e-06)
}
# all these models are equivalent to a model where the observed dependent
# variables are indicators of the latent variables
items2 <- paste0("x", c(1:6, 8:9))
dat[items2] <- lapply(HS[items2], function(x) {
  findInterval(x, quantile(x, c(0.3, 0.7))) + 1L
})
models <- list(
  c("f2 ~ f1 \n x9 ~ f1", "f1 =~ x9 \n f2 =~ x9 \n f2 ~ f1"),
  c("f2 ~ f1 \n x8 ~ f1 \n x9 ~ x8 + f1 \n x8 + x9 ~~ 0*f2",
    "f1 =~ x8 + x9 \n x8 ~~ x9 \n f2 ~ f1")
)
model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n"
for (ordered in c(FALSE, TRUE)) {
  for (m in models) {
    fits <- lapply(paste(model, m), function(model) {
      if (ordered) {
        suppressWarnings(sem(model, dat, ordered = items2, estimator = "ULS"))
      } else {
        sem(model, HS)
      }
    })
    for (method in c("EBM", "ML", if (ordered) "EAP")) {
      s <- lapply(fits, lavPredict, method = method, se = "standard")
      ok <- is.finite(s[[2]])
      stopifnot(identical(is.finite(s[[1]]), ok))
      check(s[[1]][ok], s[[2]][ok], 1e-02)
      check(attr(s[[1]], "se")[[1]], attr(s[[2]], "se")[[1]], 1e-02)
    }
  }
}

## 19. type = "yhat", "resid" and "fy": two levels -----------------------------

# z: at both levels, v and w: between only, x: within only
size <- rep(c(2, 5, 8), 20)
cl <- sample(rep(seq_along(size), size))
n <- length(cl)
x <- rnorm(n, 2)
w <- rnorm(60, 1)[cl]
fw <- 0.5 * x + rnorm(n)
fb <- 0.5 * w + rnorm(60)[cl]
y <- outer(fw + fb, c(1, 0.8, 0.7)) + matrix(rnorm(180, 5, 0.5), 60)[cl, ] +
  matrix(rnorm(3 * n), n)
dat <- data.frame(y, z = 3 + fw + 0.4 * x + 0.5 * fb + rnorm(n) +
                    rnorm(60)[cl],
                  x, v = fb + 0.4 * w + rnorm(60)[cl], w, cl)
names(dat)[1:3] <- paste0("y", 1:3)
level1 <- paste(within, "\n fw ~ x \n z ~ fw + x")
level2 <- paste(between, "\n fb ~ w \n v ~ fb + w \n z ~ fb + v")
# the reference, for the parameters of the two levels ('est') and the scores
ref_2l <- function(est, s, dat) {
  a <- lapply(est, function(e) e$alpha[, 1])
  b <- lapply(est, "[[", "beta")
  rows <- match(dat$cl, unique(dat$cl))
  w <- dat$w[!duplicated(dat$cl)]
  y <- paste0("y", 1:3)
  between <- cbind(
    t(est[[2]]$nu[y, 1] + outer(est[[2]]$lambda[y, "fb"], s[[2]][, 1])),
    z = 0, v = a[[2]]["v"] + b[[2]]["v", "fb"] * s[[2]][, 1] +
      b[[2]]["v", "w"] * w, w = w
  )
  # (the observed value of v, if there is one)
  obs_v <- tapply(dat$v, factor(dat$cl, unique(dat$cl)), mean, na.rm = TRUE)
  no_v <- !is.finite(obs_v)
  obs_v[no_v] <- between[no_v, "v"]
  between[, "z"] <- a[[2]]["z"] + b[[2]]["z", "fb"] * s[[2]][, 1] +
    b[[2]]["z", "v"] * obs_v
  yhat <- cbind(outer(s[[1]][, 1], est[[1]]$lambda[y, "fw"]),
                z = b[[1]]["z", "fw"] * s[[1]][, 1] +
                  b[[1]]["z", "x"] * dat$x,
                v = 0, w = 0) + between[rows, ]
  # the means of the within part
  m_x <- a[[1]]["x"]
  m_f <- b[[1]]["fw", "x"] * m_x
  m <- c(est[[1]]$lambda[y, "fw"] * m_f,
         b[[1]]["z", "fw"] * m_f + b[[1]]["z", "x"] * m_x, 0, 0)
  var_e <- c(diag(est[[1]]$theta)[y] + diag(est[[2]]$theta)[y],
             est[[1]]$psi["z", "z"] + est[[2]]$psi["z", "z"],
             diag(est[[2]]$psi)[c("v", "w")])
  # z ~ v at level 2: including the residual of v, if v is missing
  slope <- b[[2]]["z", "v"]
  var_e <- matrix(var_e, nrow(dat), 6, byrow = TRUE)
  var_e[, 4] <- var_e[, 4] + no_v[rows] *
    (slope^2 * est[[2]]$psi["v", "v"] + 2 * slope * est[[2]]$psi["v", "z"])
  list(yhat = yhat, yhat2 = t(t(between) + m), sd = sqrt(var_e))
}
sem_fast <- function(...) {
  suppressWarnings(sem(..., se = "none", test = "none", baseline = FALSE,
                       h1 = FALSE))
}
check_2l <- function(fit, dat, est = lavInspect(fit, "est"), group = NULL,
                     ...) {
  pred <- function(...) {
    out <- lavPredict(fit, ...)
    if (is.null(group)) out else out[[group]]
  }
  y <- as.matrix(dat[c("y1", "y2", "y3", "z", "v", "w")])
  means <- apply(y, 2, function(x) {
    tapply(x, factor(dat$cl, unique(dat$cl)), mean, na.rm = TRUE)
  })
  means[is.nan(means)] <- NA
  for (method in c("EBM", "ML")) {
    s <- lapply(1:2, function(level) pred(level = level, method = method, ...))
    ref <- ref_2l(est, s, dat)
    v <- colnames(y)
    yhat <- pred(type = "yhat", method = method, ...)
    resid <- pred(type = "resid", method = method, ...)
    stopifnot(ncol(yhat) == 7L)
    check(yhat[, v], ref$yhat, 1e-08)
    check(yhat[, "x"], dat$x, 1e-08)
    check(resid[, v], y - ref$yhat, 1e-08)
    check(pred(type = "fy", method = method, ...)[, v],
          dnorm(y, ref$yhat, ref$sd), 1e-08)
    yhat <- pred(type = "yhat", level = 2, method = method, ...)
    stopifnot(ncol(yhat) == 6L)
    check(yhat[, v], ref$yhat2, 1e-08)
    check(pred(type = "resid", level = 2, method = method, ...)[, v],
          means - ref$yhat2, 1e-08)
  }
}
model <- paste(level1, "\n", level2)
fit <- sem_fast(model, dat, cluster = "cl")
check_2l(fit, dat)
# (not exactly zero: the clusters have different sizes)
stopifnot(abs(colMeans(lavPredict(fit, type = "resid"))) < 0.3)
check_2l(fit, dat[1:100, ], newdata = dat[1:100, ])
for (type in c("yhat", "resid", "fy")) {
  stopifnot(grepl("eta=", message_of(lavPredict(fit, type = type, eta = 0))))
}
stopifnot(
  grepl("mdist", message_of(lavPredict(fit, type = "fy", mdist = TRUE))),
  grepl("mdist", message_of(
    lavPredict(fit, type = "yhat", mdist = TRUE, level = 2)
  ))
)
stopifnot(grepl("fy", message_of(lavPredict(fit, type = "fy", level = 2))))
check(residuals(fit, type = "casewise"), lavPredict(fit, type = "resid"),
      1e-08)
# missing values: also a variable without any value in a cluster
dat2 <- dat
dat2[cbind(1:40 * 7, 1:40 %% 4 + 1)] <- NA
dat2$y1[dat2$cl == 1] <- NA
dat2$v[dat2$cl %in% 2:3] <- NA
check_2l(sem_fast(model, dat2, cluster = "cl", missing = "ml"), dat2)
# two groups (four blocks)
dat$g <- 1 + (dat$cl > 30)
fit <- sem_fast(paste("group: 1 \n", model, "\n group: 2 \n", model),
                dat, group = "g", cluster = "cl")
est <- lavInspect(fit, "est")
for (g in 1:2) {
  check_2l(fit, dat[dat$g == g, ], group = as.character(g),
           est = est[startsWith(names(est), paste0(g, "."))])
}
# latent variables at one level only
fit <- sem_fast(paste(within, "\n level: 2 \n y1 ~~ y2 + y3 \n y2 ~~ y3"),
                dat, cluster = "cl")
est <- lavInspect(fit, "est")
nu <- est[[2]]$nu[, 1]
check(lavPredict(fit, type = "yhat"),
      t(outer(est[[1]]$lambda[, 1], lavPredict(fit)[, 1]) + nu), 1e-08)
check(lavPredict(fit, type = "yhat", level = 2),
      matrix(nu, 60, 3, byrow = TRUE), 1e-08)

## 20. type = "yhat" and "fy": direct effects of covariates -------------------

# the predicted value of an observed dependent variable is its expected value,
# given the latent variables and the covariates: if it depends on another
# observed dependent variable (x5 ~ x4), the observed value of the latter is
# used. If the latter is ordered (or missing, see below), its predicted value is
# used, and the variance includes its residual variance
dat <- HS
items <- paste0("x", 1:5)
dat[items] <- lapply(HS[items], function(x) {
  findInterval(x, quantile(x, c(0.3, 0.7))) + 1L
})
HS$sex <- dat$sex <- HS$sex - 1
model <- "f =~ x1 + x2 + x3 \n f ~ ageyr \n x3 ~ sex
          x4 ~ f + ageyr \n x5 ~ x4 + sex"
covariates <- c("ageyr", "sex")
density <- function(y, mean, sd, tau) { # tau: NULL if numeric
  if (is.null(tau)) return(dnorm(y, mean, sd))
  tau <- c(-Inf, tau, Inf)
  pnorm((tau[y + 1] - mean) / sd) - pnorm((tau[y] - mean) / sd)
}
for (ordered in c(FALSE, TRUE)) {
  for (group in list(NULL, "school")) {
    fits <- lapply(c(FALSE, TRUE), function(conditional_x) {
      args <- list(model, data = if (ordered) dat else HS, group = group,
                   conditional.x = conditional_x, fixed.x = TRUE,
                   meanstructure = TRUE)
      if (ordered) args <- c(args, list(ordered = items, estimator = "ULS"))
      do.call(sem_fast, args)
    })
    yhat <- lapply(fits, function(fit) {
      yhat <- lavPredict(fit, type = "yhat", drop_list_single_group = FALSE)
      fy <- lavPredict(fit, type = "fy", drop_list_single_group = FALSE)
      s <- lavPredict(fit, drop_list_single_group = FALSE)
      est <- lavInspect(fit, "est", drop.list.single.group = FALSE)
      for (g in seq_along(est)) {
        e <- est[[g]]
        idx <- fit@Data@case.idx[[g]]
        x <- as.matrix(HS[idx, covariates])
        slopes <- if (is.null(e$gamma)) e$beta else e$gamma
        ref <- t(outer(e$lambda[items[1:2], "f"], s[[g]][, 1]) +
                   e$nu[items[1:2], 1])
        direct <- x %*% t(slopes[items[3:5], covariates]) +
          outer(s[[g]][, 1], e$beta[items[3:5], "f"])
        direct <- t(t(direct) + e$alpha[items[3:5], 1])
        direct[, "x5"] <- direct[, "x5"] + e$beta["x5", "x4"] *
          (if (ordered) direct[, "x4"] else HS$x4[idx])
        ref <- cbind(ref, direct)
        slope <- e$beta["x5", "x4"]
        psi <- e$psi[items[3:5], items[3:5]]
        var_e <- c(diag(e$theta)[1:2], diag(psi))
        if (ordered) {
          var_e[5] <- var_e[5] + slope^2 * psi["x4", "x4"] +
            2 * slope * psi["x4", "x5"]
        }
        y <- (if (ordered) dat else HS)[idx, items]
        tau <- if (ordered) matrix(e$tau[, 1], 2)
        ref_fy <- vapply(1:5, function(j) {
          density(y[[j]], ref[, j], sqrt(var_e[j]), tau[, j])
        }, numeric(nrow(y)))
        check(fy[[g]][, items], ref_fy, 1e-08)
        # x5: integrate over the residual of x4
        for (i in if (ordered) 1:2) {
          p <- integrate(function(u) {
            density(y$x5[i], ref[i, "x5"] + slope * u, sqrt(psi["x5", "x5"]),
                    tau[, 5]) * dnorm(u, 0, sqrt(psi["x4", "x4"]))
          }, -Inf, Inf, rel.tol = 1e-10)$value
          check(fy[[g]][i, "x5"], p, 1e-08)
        }
        if (ordered) ref <- t(t(ref) * e$delta[items, 1])
        check(yhat[[g]][, items], ref, 1e-08)
      }
      do.call(rbind, lapply(yhat, function(x) x[, items]))
    })
    if (!ordered) {
      check(yhat[[1]], yhat[[2]], 1e-03)
      check(d2(fits[[1]], type = "resid"), d2(fits[[2]], type = "resid"),
            1e-02)
    }
  }
}
# mdist: yhat is a linear function of the data
fit <- sem(model, HS, meanstructure = TRUE)
yhat <- lavPredict(fit, type = "yhat")
sigma <- unclass(fitted(fit)$cov)
y <- as.matrix(HS[rownames(sigma)])
slopes <- coef(lm(unclass(yhat) ~ y))
eig <- eigen(t(slopes[-1, ]) %*% sigma %*% slopes[-1, ], symmetric = TRUE)
dev <- t(t(yhat) - drop(fitted(fit)$mean %*% slopes[-1, ]) - slopes[1, ])
check(d2(fit, type = "yhat"),
      (dev %*% eig$vectors[, 1:4])^2 %*% (1 / eig$values[1:4]), 1e-06)
# a chain with missing values: replace each value by a sum over the errors, so
# that x6 is a function of the observed predictors, and of the residuals of the
# predictors that are missing
dat <- HS[c("x1", "x2", "x3", "x4", "x5", "x6", "ageyr")]
dat$x4[1:40] <- NA
dat$x5[c(21:60, 100)] <- NA
dat$x6[c(1, 21, 41, 61)] <- NA
model <- "f =~ x1 + x2 + x3 \n x4 ~ f + ageyr \n x5 ~ x4 + f
          x6 ~ x5 + x4 + ageyr"
fits <- lapply(c(FALSE, TRUE), function(cond_x) {
  sem_fast(model, dat, missing = "ml", conditional.x = cond_x)
})
for (fit in fits) {
  e <- lavInspect(fit, "est")
  s <- lavPredict(fit)[, 1]
  b <- cbind(e$beta, e$gamma)
  p4 <- e$alpha["x4", 1] + b["x4", "f"] * s + b["x4", "ageyr"] * dat$ageyr
  no4 <- is.na(dat$x4)
  v4 <- ifelse(no4, p4, dat$x4)
  p5 <- e$alpha["x5", 1] + b["x5", "f"] * s + b["x5", "x4"] * v4
  no5 <- is.na(dat$x5)
  v5 <- ifelse(no5, p5, dat$x5)
  p6 <- e$alpha["x6", 1] + b["x6", "x5"] * v5 + b["x6", "x4"] * v4 +
    b["x6", "ageyr"] * dat$ageyr
  ref <- cbind(x4 = p4, x5 = p5, x6 = p6)
  v <- colnames(ref)
  psi <- diag(e$psi)[v]
  var_e <- cbind(psi[1], psi[2] + no4 * b["x5", "x4"]^2 * psi[1],
                 psi[3] + no5 * b["x6", "x5"]^2 * psi[2] + no4 * psi[1] *
                   (b["x6", "x4"] + no5 * b["x6", "x5"] * b["x5", "x4"])^2)
  y <- as.matrix(dat[v])
  check(lavPredict(fit, type = "yhat")[, v], ref, 1e-08)
  check(lavPredict(fit, type = "yhat", eta = cbind(s))[, v], ref, 1e-08)
  check(lavPredict(fit, type = "resid")[, v], y - ref, 1e-08)
  check(lavPredict(fit, type = "fy")[, v], dnorm(y, ref, sqrt(var_e)), 1e-08)
  # mdist, for every missing data pattern: the predicted values and the
  # residuals are a linear function of the observed values. The residuals: only
  # the combinations that do not depend on the latent variable
  y <- as.matrix(dat[1:6])
  im <- fitted(fit)
  cond_x <- fit@Model@conditional.x
  sigma <- if (cond_x) im$res.cov else im$cov
  sigma <- unclass(sigma)[colnames(y), colnames(y)]
  l <- c(e$lambda[1:3, "f"], b["x4", "f"], 0, 0)
  l[5] <- b["x5", "f"] + b["x5", "x4"] * l[4]
  l[6] <- b["x6", "x5"] * l[5] + b["x6", "x4"] * l[4]
  l_x <- c(0, 0, 0, b["x4", "ageyr"], 0, 0)
  l_x[5] <- b["x5", "x4"] * l_x[4]
  l_x[6] <- b["x6", "ageyr"] + b["x6", "x5"] * l_x[5] + b["x6", "x4"] * l_x[4]
  sigma <- sigma - (if (cond_x) 0 else tcrossprod(l_x) * var(dat$ageyr) *
                      300 / 301)
  mu <- outer(dat$ageyr - mean(dat$ageyr), l_x) +
    rep(unlist(lapply(1:6, function(j) {
      if (j < 4) e$nu[j, 1] else NA
    })), each = 301)
  m4 <- e$alpha["x4", 1] + b["x4", "ageyr"] * mean(dat$ageyr)
  m5 <- e$alpha["x5", 1] + b["x5", "x4"] * m4
  mu[, 4] <- m4 + (dat$ageyr - mean(dat$ageyr)) * l_x[4]
  mu[, 5] <- m5 + (dat$ageyr - mean(dat$ageyr)) * l_x[5]
  mu[, 6] <- e$alpha["x6", 1] + b["x6", "ageyr"] * mean(dat$ageyr) +
    b["x6", "x5"] * m5 + b["x6", "x4"] * m4 +
    (dat$ageyr - mean(dat$ageyr)) * l_x[6]
  ref <- vapply(1:301, function(i) {
    o <- which(!is.na(y[i, ]))
    basis <- qr.Q(qr(l[o]), complete = TRUE)[, -1, drop = FALSE]
    r <- drop((y[i, o] - mu[i, o]) %*% basis)
    sum(r * solve(t(basis) %*% sigma[o, o] %*% basis, r))
  }, 0)
  check(d2(fit, type = "resid"), ref, 1e-05)
}
check(d2(fits[[1]], type = "yhat"), d2(fits[[2]], type = "yhat"), 1e-03)
# a covariate is missing, but the value of the variable that depends on it is
# known
fit <- sem_fast("f =~ x1 + x2 + x3 \n x4 ~ ageyr + f \n x5 ~ x4 + f", HS,
                missing = "ml.x")
new <- HS[1:5, ]
new$ageyr[2:3] <- NA
new$x4[3] <- NA
yhat <- lavPredict(fit, type = "yhat", newdata = new)
est <- lavInspect(fit, "est")
ref <- est$alpha["x5", 1] + est$beta["x5", "x4"] * new$x4 +
  est$beta["x5", "f"] * lavPredict(fit, newdata = new)[, "f"]
stopifnot(is.na(yhat[2:3, "x4"]), is.na(ref[3]))
check(yhat[, "x5"], ref, 1e-08)

## 21. ML scores (numeric data): all the indicators of a factor are missing ---

# a general factor and three specific factors
items <- paste0("y", 1:9)
lambda <- cbind(g = 0.7, s1 = rep(c(0.5, 0, 0), each = 3),
                s2 = rep(c(0, 0.6, 0), each = 3),
                s3 = rep(c(0, 0, 0.4), each = 3))
lambda[c(2, 5, 9), "g"] <- c(0.5, 0.9, 0.6)
lambda[c(3, 4, 8), c("s1", "s2", "s3")] <- diag(c(0.8, 0.3, 0.7))
load <- function(k) {
  i <- which(lambda[, k] != 0)
  paste(k, "=~", paste0(lambda[i, k], "*", items[i], collapse = " + "))
}
model <- paste(c(sapply(colnames(lambda), load),
                 paste0(items, " ~~ 0.4*", items), paste0(items, " ~ 0*1")),
               collapse = "\n")
set.seed(1)
dat <- as.data.frame(tcrossprod(matrix(rnorm(40 * 4), 40), lambda) +
                       sqrt(0.4) * matrix(rnorm(40 * 9), 40))
names(dat) <- items
dat[1:3, 1:3] <- NA
dat[4, 4:9] <- NA
dat[5, c(1, 7:9)] <- NA
fit <- cfa(model, dat, std.lv = TRUE, orthogonal = TRUE, missing = "ml",
           do.fit = FALSE)
ref <- se <- matrix(as.numeric(NA), 40, 4)
for (i in 1:40) {
  obs <- !is.na(dat[i, ])
  k <- colSums(lambda[obs, ] != 0) > 0
  if (i == 4) k[] <- FALSE # g and s1: three items, see below
  if (!any(k)) next
  l <- lambda[obs, k]
  v <- solve(crossprod(l) / 0.4)
  ref[i, k] <- v %*% crossprod(l, as.numeric(dat[i, obs])) / 0.4
  se[i, k] <- sqrt(diag(v))
}
s <- lavPredict(fit, method = "ML", se = "standard", acov = "standard")
check(s[-4, ], ref[-4, ], 1e-08)
check(attr(s, "se")[[1]][-4, ], se[-4, ], 1e-08)
stopifnot(identical(unname(is.na(s[4, ])), c(FALSE, FALSE, TRUE, TRUE)))
idx <- which(vapply(attr(s, "acov")[[1]], anyNA, logical(1)))
stopifnot(length(idx) == 3L)
for (acov in attr(s, "acov")[[1]][idx]) {
  na <- is.na(diag(acov))
  stopifnot(identical(unname(is.na(acov)), unname(outer(na, na, "|"))))
}
check(lavPredict(fit, newdata = dat[1:5, ], method = "ML"), s[1:5, ], 1e-08)
s2 <- suppressWarnings(lavPredict(fit, method = "ML", transform = TRUE))
stopifnot(identical(is.na(s2), is.na(s)))
# a third-order factor: the loadings of the observed variables on 'b' are only
# zero up to rounding errors for y1-y4
model <- "h =~ 0.84*a + 2.73*b \n f3 =~ 1*y5 + 1*y6 \n f2 =~ 1*y3 + 1*y4
  b =~ 1.85*f3 + 2.75*f4 \n f4 =~ 1*y7 + 1*y8 \n f1 =~ 1*y1 + 1*y2
  a =~ 1.02*f1 + 1.3*f2"
fit4 <- cfa(model, dat[6:40, 1:8], missing = "ml", do.fit = FALSE)
dat[6, 5:8] <- NA
s <- lavPredict(fit4, newdata = dat[6:7, 1:8], method = "ML")
stopifnot(identical(colnames(s)[is.na(s[1, ])], c("f3", "b", "f4")),
          !anyNA(s[2, ]))

## 22. newdata without rows ---------------------------------------------------

fit2 <- suppressWarnings(cfa(paste(within, "\n", between), Demo.twolevel,
                             cluster = "cluster", do.fit = FALSE))
dat2 <- HS
dat2[paste0("x", 1:3)] <- lapply(HS[paste0("x", 1:3)], function(x) {
  findInterval(x, quantile(x, c(0.3, 0.7))) + 1L
})
fit3 <- cfa("f =~ x1 + x2 + x3", dat2, ordered = TRUE)
stopifnot(
  grepl("newdata has no rows",
        message_of(lavPredict(fit, newdata = dat[0, ]))),
  grepl("newdata has no rows",
        message_of(lavPredict(fit2, newdata = Demo.twolevel[0, ]))),
  grepl("newdata has no rows",
        message_of(lavPredict(fit3, newdata = dat2[0, ])))
)

## 23. mdist: very improbable response patterns -------------------------------

# one factor: given the factor, the latent responses are independent
# (truncated) normal variables; integrate over the factor
items <- paste0("y", 1:8)
mdist_exact <- function(y, lambda) {
  eta <- seq(-9, 9, 0.001)
  s <- sqrt(1 - lambda^2)
  w <- solve(tcrossprod(rep(lambda, 8)) + diag(s^2, 8), rep(lambda, 8))
  logp <- dnorm(eta, log = TRUE)
  m <- v <- 0 # the mean and the variance of the factor score, given eta
  for (j in 1:8) {
    a <- (c(-Inf, t4, Inf)[y[j]] - lambda * eta) / s
    b <- (c(-Inf, t4, Inf)[y[j] + 1] - lambda * eta) / s
    lp <- log_interval(a, b)
    da <- exp(dnorm(a, log = TRUE) - lp)
    db <- exp(dnorm(b, log = TRUE) - lp)
    a[is.infinite(a)] <- 0
    b[is.infinite(b)] <- 0
    m <- m + w[j] * (lambda * eta + s * (da - db))
    v <- v + w[j]^2 * s^2 * (1 + a * da - b * db - (da - db)^2)
    logp <- logp + lp
  }
  p <- exp(logp - max(logp))
  sum(p * (m^2 + v)) / sum(p) / (lambda * sum(w))
}
pat <- rbind(c(1, 1, 1, 1, 1, 1, 1, 4), c(4, 4, 4, 4, 4, 4, 4, 1),
             c(1, 1, 1, 1, 4, 4, 4, 4), c(2, 2, 2, 2, 2, 2, 4, 2),
             c(2, 1, 2, 3, 2, 1, 2, 2))
colnames(pat) <- items
for (lambda in c(0.7, 0.97)) {
  model <- paste(
    paste("f =~", paste0(lambda, "*", items, collapse = " + ")),
    paste0(items, " | ", t4[1], "*t1 + ", t4[2], "*t2 + ", t4[3], "*t3",
           collapse = "\n"),
    sep = "\n"
  )
  dat <- as.data.frame(matrix(rep_len(1:4, 8 * 40), 40))
  names(dat) <- items
  fit <- suppressWarnings(cfa(model, dat, ordered = items, std.lv = TRUE,
                              do.fit = FALSE))
  set.seed(1)
  s <- lavPredict(fit, newdata = as.data.frame(pat), mdist = TRUE,
                  mdist_draws = 20000)
  ref <- apply(pat, 1, mdist_exact, lambda = lambda)
  check(attr(s, "mdist")[[1]], ref, 0.03)
}

## 24. type = "fy": very small probabilities ----------------------------------

# (the last fit of section 23: the loadings are 0.97)
eta <- c(-9, -3, 0, 2, 9)
y <- matrix(rep_len(1:4, 5 * 8), 5, 8, byrow = TRUE,
            dimnames = list(NULL, items))
fy <- lavPredict(fit, newdata = as.data.frame(y), type = "fy",
                 eta = matrix(eta))
a <- (c(-Inf, t4)[y] - 0.97 * eta) / sqrt(1 - 0.97^2)
b <- (c(t4, Inf)[y] - 0.97 * eta) / sqrt(1 - 0.97^2)
ref <- log_interval(a, b)
stopifnot(min(ref) < -500, max(ref[ref < -40]) > -300)
ok <- ref > log(.Machine$double.xmin)
check(log(fy)[ok], ref[ok], 1e-06)
stopifnot(all(fy[!ok] < 1e-307))

## 25. sampling weights, missing values and a (fixed) covariate ---------------

# with sampling weights, the 'size' of a missing-data pattern is the sum of
# the weights: larger than 1 for a single case, or smaller than 1 for a few
# cases
dat <- HS[c("x1", "x2", "x3", "ageyr")]
dat$w <- rep(c(0.8, 1.2), length.out = nrow(dat))
dat[1:40, "x3"] <- NA
one <- few <- dat
one[2, "x1"] <- NA
few[41:43, "x1"] <- NA
few$w[41:43] <- 0.1
for (dat in list(one, few)) {
  fit <- sem("f =~ x1 + x2 + x3 \n f ~ ageyr", dat, missing = "ml",
             sampling.weights = "w")
  mu <- as.numeric(fitted(fit)$mean)
  sigma <- unclass(fitted(fit)$cov)
  logl <- function(idx) { # weighted loglikelihood of these variables
    out <- apply(dat[colnames(sigma)], 1, function(y) {
      i <- idx[!is.na(y[idx])]
      z <- y[i] - mu[i]
      s <- sigma[i, i, drop = FALSE]
      -0.5 * (length(i) * log(2 * pi) + log(det(s)) + sum(z * solve(s, z)))
    })
    sum(out * dat$w) * nrow(dat) / sum(dat$w)
  }
  check(fitMeasures(fit, "logl"), logl(1:4) - logl(4), 1e-06)
}

## 26. mdist, type = "resid": missing values ----------------------------------

# the distance is based on the observed variables only: the same as for the
# model without the missing variables
items <- paste0("y", 1:7)
lambda <- c(0.8, 0.6, 0.9, 0.5, 0.7, 0.9, 0.8)
model <- function(items) {
  i <- match(items, paste0("y", 1:7))
  paste(paste(c("f1", "f2")[1 + (i > 4)], "=~", lambda[i], "*", items,
              collapse = "\n"), "\n f1 ~~ 1*f1 + 0.4*f2 \n f2 ~~ 1*f2 \n",
        paste(items, "~~ 0.5*", items, "\n", items, "~ 1*1", collapse = "\n"))
}
set.seed(1)
dat <- as.data.frame(matrix(rnorm(60 * 7, 1), 60))
names(dat) <- items
miss <- list("y1", c("y2", "y6"), c("y1", "y2", "y7"))
for (i in 1:3) dat[i, miss[[i]]] <- NA
dat[4, ] <- NA
fit <- suppressWarnings(cfa(model(items), dat, missing = "ml", do.fit = FALSE))
for (method in c("ML", "EBM")) {
  d <- d2(fit, type = "resid", method = method)
  stopifnot(identical(which(is.na(d)), 4L))
  for (i in c(1:3, 5)) {
    obs <- items[!is.na(dat[i, ])]
    fit2 <- cfa(model(obs), dat[obs], do.fit = FALSE, meanstructure = TRUE)
    check(d[i], d2(fit2, type = "resid", method = method,
                   newdata = dat[i, obs]), 1e-06)
  }
}
check(lavInspect(fit, "mdist2.resid"), d2(fit, type = "resid", method = "ML"),
      1e-08)

## 27. type = "yhat": a score is missing or infinite --------------------------

# only the variables that depend on this latent variable are affected
model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f2 ~ ageyr
  x7 ~ f1 \n x8 ~ x7 \n x9 ~ f2 + ageyr
  x7 ~~ 0*f2 + 0*x9 \n x8 ~~ 0*f2 + 0*x9 \n x9 ~~ 0*f1"
dat <- HS
dat[1:2, c("x1", "x2", "x3", "x7")] <- NA
dat[2, "x8"] <- NA
for (conditional_x in c(FALSE, TRUE)) {
  fit <- sem(model, dat, missing = "ml", fixed.x = TRUE,
             conditional.x = conditional_x)
  est <- lavInspect(fit, "est")
  s <- lavPredict(fit, method = "ML")
  yhat <- lavPredict(fit, method = "ML", type = "yhat")
  stopifnot(!is.na(s[1, "f1"]), is.na(s[2, "f1"]), !anyNA(yhat[-2, ]),
            identical(setdiff(colnames(yhat)[is.na(yhat[2, ])], "ageyr"),
                      c("x1", "x2", "x3", "x7", "x8")))
  items <- c("x4", "x5", "x6")
  check(yhat[2, items], est$nu[items, 1] + est$lambda[items, "f2"] *
          s[2, "f2"], 1e-08)
}
# higher-order factor: these scores do not have a direct effect
model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f3 =~ x7 + x8 + x9
  h =~ f1 + f2 + f3"
fit <- cfa(model, HS, missing = "ml")
fit2 <- cfa(model, HS, meanstructure = TRUE)
check(lavPredict(fit, method = "ML", type = "yhat"),
      lavPredict(fit2, method = "ML", type = "yhat"), 1e-03)
# bifactor model
items <- paste0("y", 1:9)
lambda <- cbind(0.7, diag(3)[rep(1:3, each = 3), ] * c(0.3, 0.6, 0.8))
sigma <- tcrossprod(lambda) + diag(0.4, 9)
model <- paste(c("g =~", "s1 =~", "s2 =~", "s3 =~"),
               apply(lambda, 2, function(l) {
                 paste0(l, "*", items, collapse = " + ")
               }), collapse = "\n")
model <- paste(model, paste0(items, " ~~ 0.4*", items, collapse = "\n"),
               paste0(items, " ~ 0*1", collapse = "\n"), sep = "\n")
dat <- as.data.frame(matrix(rnorm(20 * 9), 20) %*% chol(sigma))
names(dat) <- items
dat[1, 1:3] <- NA
fit <- cfa(model, dat, std.lv = TRUE, orthogonal = TRUE, missing = "ml",
           do.fit = FALSE)
l <- lambda[4:9, -2]
ref <- l %*% solve(crossprod(l), crossprod(l, as.numeric(dat[1, 4:9])))
check(lavPredict(fit, method = "ML", type = "yhat")[1, ],
      c(NA, NA, NA, ref), 1e-08)
check(lavPredict(fit, method = "ML", type = "fy")[1, ],
      c(NA, NA, NA, dnorm(as.numeric(dat[1, 4:9]), ref, sqrt(0.4))), 1e-08)
# ordered variables, and values that are given by the user
items <- paste0("x", 1:6)
dat <- HS
dat[items] <- lapply(HS[items], function(x) {
  findInterval(x, quantile(x, c(0.3, 0.7))) + 1L
})
dat[1, 1:3 + match("x1", names(dat)) - 1] <- NA
fit <- cfa("f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6", dat, ordered = items,
           missing = "pairwise")
yhat <- lavPredict(fit, method = "ML", type = "yhat")
stopifnot(identical(unname(which(is.na(yhat))), 1L + 301L * 0:2))
eta <- matrix(c(NA, Inf, -Inf, 1, 1, 1, 1, NA), 4)
yhat <- lavPredict(fit, type = "yhat", eta = eta, newdata = dat[2:5, ])
lambda <- lavInspect(fit, "est")$lambda
check(yhat, cbind(outer(eta[, 1], lambda[1:3, 1]),
                  outer(eta[, 2], lambda[4:6, 2])), 1e-08)

## 30. method = "EAP": accuracy ----------------------------------------------

# ordered items that load on a single factor each, where all the correlations
# between the factors are r. Given u, the factors sqrt(r) u + sqrt(1 - r) e_k
# are independent: one-dimensional sums on a fine grid. If higher = TRUE, u (a
# second-order factor) is the last latent variable
ref_eap <- function(dat, par, r = 0, step = 0.01, higher = FALSE) {
  d <- ncol(par$lambda)
  x <- seq(-7, 7, by = step)
  u <- if (r > 0) seq(-7, 7, by = 0.2) else 0
  prior <- outer(x, sqrt(r) * u, function(x, m) dnorm(x, m, sqrt(1 - r)))
  t(apply(dat, 1, function(y) {
    lw <- dnorm(u, log = TRUE)
    m1 <- m2 <- matrix(0, length(u), d)
    for (k in seq_len(d)) {
      logp <- numeric(length(x))
      for (j in which(par$lambda[, k] != 0 & !is.na(y))) {
        cuts <- c(-Inf, par$tau[[j]], Inf)[y[j] + 0:1]
        z <- lapply(cuts, function(a) {
          (a - par$lambda[j, k] * x) / sqrt(par$theta[j])
        })
        logp <- logp + log_interval(z[[1]], z[[2]])
      }
      w <- prior * exp(logp - max(logp))
      m1[, k] <- colSums(w * x) / colSums(w)
      m2[, k] <- colSums(w * x^2) / colSums(w)
      lw <- lw + log(colSums(w))
    }
    w <- exp(lw - max(lw))
    w <- w / sum(w)
    if (higher) {
      m1 <- cbind(m1, u)
      m2 <- cbind(m2, u^2)
    }
    m <- colSums(w * m1)
    c(m, sqrt(colSums(w * m2) - m^2))
  }))
}
simple <- function(loadings, d, r = 0, tau = t4) {
  nitem <- length(loadings) * d
  lambda <- matrix(0, nitem, d)
  lambda[cbind(seq_len(nitem), rep(seq_len(d), each = nitem / d))] <- loadings
  make_model(lambda, r + diag(1 - r, d), 1 - rep(loadings, d)^2,
             rep(list(tau), nitem))
}
patterns <- function(x, r, n = 8, ...) {
  d <- ncol(x$par$lambda)
  n <- n + 1
  eta <- sqrt(r) * rnorm(n) + sqrt(1 - r) * matrix(rnorm(n * d), n)
  dat <- responses(rbind(eta, 3, -3, 0), x$par, ...)
  dat[rowSums(!is.na(dat)) > 0, ]
}

# very high loadings (the posterior is almost uniform), or a few of them
for (loadings in list(rep(0.99, 4), rep(0.9999, 4), c(0.3, 0.6, 0.9, 0.9999))) {
  for (d in 1:2) {
    r <- if (d == 2) 0.5 else 0
    x <- simple(loadings, d, r)
    dat <- patterns(x, r)
    check(scores(x$fit, newdata = dat, method = "EAP"),
          ref_eap(dat, x$par, r, step = 0.002), 0.01)
  }
}
# three and four factors with high loadings
for (d in 3:4) {
  x <- simple(c(0.95, 0.9, 0.97), d, 0.4)
  dat <- patterns(x, 0.4)
  check(scores(x$fit, newdata = dat, method = "EAP"),
        ref_eap(dat, x$par, 0.4), 0.01)
}
# many factors, only a few items per factor, and missing values
for (d in 5:6) {
  x <- simple(c(0.7, 0.8, 0.6), d, 0.4)
  dat <- patterns(x, 0.4)
  check(scores(x$fit, newdata = dat, method = "EAP"),
        ref_eap(dat, x$par, 0.4), 0.005)
}
# a second-order factor
x <- simple(c(0.7, 0.8, 0.6), 5, 0.4)
dat <- patterns(x, 0.4, n = 25)
model <- parTable(x$fit)
model <- model[!(model$op == "~~" & grepl("^f", model$lhs)), ]
model <- c(
  paste(model$lhs, model$op, paste0(model$ustart, "*", model$rhs))[
    model$op == "=~"],
  paste0("g =~ ", sqrt(0.4), "*f", 1:5), paste0("f", 1:5, " ~~ 0.6*f", 1:5),
  "g ~~ 1*g", paste0("y", 1:15, " ~~ ", x$par$theta, "*y", 1:15),
  paste0("y", 1:15, " | ", paste0(t4, "*t", 1:3, collapse = " + "))
)
cal <- as.data.frame(matrix(rep(1:4, length.out = 60 * 15), 60))
names(cal) <- names(dat)
fit <- suppressWarnings(lavaan(
  model, cal, ordered = TRUE, do.fit = FALSE, missing = "pairwise",
  parameterization = "theta"
))
check(scores(fit, newdata = dat, method = "EAP"),
      ref_eap(dat, x$par, 0.4, higher = TRUE), 0.005)

# an ordered item with an (almost) perfect residual correlation with a numeric
# item: given y1, the residual standard deviation of y2 is very small
r <- -0.999
x <- make_model(matrix(c(0.7, 0.7, 0.5)), matrix(1), rep(0.5, 3),
                list(NULL, t4, t4), extra = paste0("y1 ~~ ", r * 0.5, "*y2"))
dat <- data.frame(y1 = c(-1, 0, 1, 2), y2 = c(2, 3, 3, 1), y3 = c(1, 2, 4, 3))
eta <- seq(-9, 9, by = 0.001)
ref <- t(apply(dat, 1, function(y) {
  m <- 0.7 * eta + r * (y[1] - 0.7 * eta)
  cuts <- c(-Inf, t4, Inf)
  lw <- dnorm(eta, log = TRUE) + dnorm(y[1], 0.7 * eta, sqrt(0.5), log = TRUE) +
    log_interval((cuts[y[2]] - m) / sqrt(0.5 * (1 - r^2)),
                 (cuts[y[2] + 1] - m) / sqrt(0.5 * (1 - r^2))) +
    log_interval((cuts[y[3]] - 0.5 * eta) / sqrt(0.5),
                 (cuts[y[3] + 1] - 0.5 * eta) / sqrt(0.5))
  w <- exp(lw - max(lw))
  m <- sum(w * eta) / sum(w)
  c(m, sqrt(sum(w * eta^2) / sum(w) - m^2))
}))
check(scores(x$fit, newdata = dat, method = "EAP"), ref, 0.005)

# the same accuracy with the other optimizers, and the random number generator
# is not used
x <- simple(rep(0.99, 3), 2, 0.5)
dat <- patterns(x, 0.5, n = 3)
set.seed(1)
seed <- .Random.seed
for (optim_method in c("nlminb", "bfgs")) {
  check(scores(x$fit, newdata = dat, method = "EAP",
               optim_method = optim_method),
        ref_eap(dat, x$par, 0.5, step = 0.002), 0.01)
}
stopifnot(identical(seed, .Random.seed))
# nodes= is used as it is: one node is the posterior mode
check(lavPredict(x$fit, newdata = dat, method = "EAP",
                 eap_args = list(nodes = 1)),
      lavPredict(x$fit, newdata = dat), 1e-10)

## 31. two levels: ML (Bartlett) scores ---------------------------------------

# the factors that are scored are constants, everything else is random (given
# the covariate x): generalized least squares, based on all the values of the
# cluster. All the variables are part of both levels
items <- c(paste0("y", 1:6), "x")
size <- rep(c(1, 2, 4, 9), 15)
cl <- rep(seq_along(size), size)
n <- length(cl)
x <- rnorm(n, 1) + rnorm(60, 0, 0.7)[cl]
fw <- 0.5 * x + rnorm(n)
fb <- rnorm(60, 0, 0.8)
f <- cbind(fw + fb[cl],
           0.4 * fw + rnorm(n) + (0.5 * fb + rnorm(60, 0, 0.7))[cl])
y <- f[, rep(1:2, each = 3)] %*% diag(c(1, 0.8, 0.7, 1, 0.9, 0.8)) +
  matrix(rnorm(6 * 60, 0, 0.4), 60)[cl, ] + matrix(rnorm(6 * n), n)
dat_2l <- data.frame(y, x, cl)
names(dat_2l)[1:6] <- paste0("y", 1:6)
dat_2l_na <- dat_2l
dat_2l_na[1:6][matrix(rbinom(6 * n, 1, 0.2), n) == 1] <- NA
dat_2l_na[dat_2l$cl == 4, c("y1", "y2", "y3")] <- NA
lv_2l <- list(c("fw", "fw2"), c("fb", "fb2"))
model_2l <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw2 =~ y4 + y5 + y6
             fw ~ x \n fw2 ~ fw
             level: 2 \n fb =~ y1 + y2 + y3 \n fb2 =~ y4 + y5 + y6
             fb ~ x \n fb2 ~ fb + x"
# the scores, standard errors, reliabilities and distances for one cluster
gls_2l <- function(est, y, level, ml) {
  lv <- lv_2l[[level]]
  mom <- lapply(est, function(e) {
    ib_inv <- solve(diag(nrow(e$beta)) - e$beta)
    v <- ib_inv %*% e$psi %*% t(ib_inv)
    dimnames(v) <- dimnames(e$psi)
    m <- drop(ib_inv %*% e$alpha)
    names(m) <- rownames(v)
    list(v = v, m = m, cov = (e$lambda %*% v)[items, ],
         s = (e$lambda %*% v %*% t(e$lambda) + e$theta)[items, items],
         mu = (e$nu + e$lambda %*% m)[items, 1])
  })
  k <- nrow(y)
  s <- matrix(1, k, k) %x% mom[[2]]$s + diag(k) %x% mom[[1]]$s
  dev <- c(t(y[items])) - rep(mom[[1]]$mu + mom[[2]]$mu, k)
  item <- rep(1:7, k)
  obs <- which(!is.na(dev) & item < 7)
  x <- which(item == 7)
  v <- mom[[level]]$v[lv, lv]
  mu <- mom[[level]]$m[lv]
  units <- if (level == 1) seq_len(k) else 1
  t(vapply(units, function(i) {
    unit <- if (level == 1) seq_len(k) == i else rep(TRUE, k)
    cov1 <- unit %x% mom[[level]]$cov[, lv]
    score <- se <- rel <- c(NA_real_, NA_real_)
    d2 <- NA_real_
    # factors without any observed indicator: NA (ML)
    ok <- 1:2 %in% ceiling(item[obs][rep(unit, each = 7)[obs]] / 3) | !ml
    if (!ml) {
      obs <- c(obs, x)
      b <- t(solve(s[obs, obs], cov1[obs, ]))
      score <- mu + drop(b %*% dev[obs])
      cov_f <- b %*% cov1[obs, ]
      se <- sqrt(diag(v - cov_f))
      rel <- diag(cov_f) / diag(v)
    } else if (any(ok)) {
      # all the moments are conditional on the covariate
      b_y <- s[obs, x] %*% solve(s[x, x])
      b_lv <- t(solve(s[x, x], cov1[x, ok, drop = FALSE]))
      s_x <- s[obs, obs] - b_y %*% s[x, obs]
      cov_x <- cov1[obs, ok, drop = FALSE] - b_y %*% cov1[x, ok, drop = FALSE]
      v_x <- v[ok, ok] - b_lv %*% cov1[x, ok, drop = FALSE]
      z <- cov_x %*% solve(v_x)
      r_inv <- solve(s_x - z %*% v_x %*% t(z))
      acov <- solve(t(z) %*% r_inv %*% z)
      score[ok] <- mu[ok] + drop(b_lv %*% dev[x]) +
        drop(acov %*% t(z) %*% r_inv %*% (dev[obs] - b_y %*% dev[x]))
      cov_f <- v[ok, ok] + acov
      se[ok] <- sqrt(diag(acov))
      rel[ok] <- diag(v)[ok] / diag(cov_f)
    }
    if (all(ok)) {
      d2 <- sum((score - mu) * solve(cov_f, score - mu))
    }
    c(score, se, rel, d2)
  }, numeric(7)))
}
fits_2l <- list(
  sem_fast(model_2l, dat_2l, cluster = "cl"),
  sem_fast(model_2l, dat_2l_na, cluster = "cl", missing = "ml")
)
rows_2l <- dat_2l$cl <= 16
ref_2l_all <- lapply(1:2, function(i) {
  est <- lavInspect(fits_2l[[i]], "est")
  dat <- list(dat_2l, dat_2l_na)[[i]][rows_2l, ]
  lapply(1:2, function(level) {
    lapply(c(ML = TRUE, EBM = FALSE), function(ml) {
      do.call(rbind, lapply(split(dat, dat$cl), gls_2l, est = est,
                            level = level, ml = ml))
    })
  })
})
for (i in 1:2) {
  dat <- list(dat_2l, dat_2l_na)[[i]]
  for (level in 1:2) {
    rows <- if (level == 1) which(rows_2l) else 1:16
    for (method in c("ML", "EBM")) {
      ref <- ref_2l_all[[i]][[level]][[method]]
      s <- lavPredict(fits_2l[[i]], level = level, method = method,
                      se = "standard")
      check(s[rows, ], ref[, 1:2], 1e-08)
      check(attr(s, "se")[[1]][rows, ], ref[, 3:4], 1e-08)
      s <- lavPredict(fits_2l[[i]], level = level, method = method,
                      newdata = dat[rows_2l, ])
      check(s, ref[, 1:2], 1e-08)
    }
  }
}
stopifnot(anyNA(ref_2l_all[[2]][[1]]$ML[, 1:2]),
          is.na(ref_2l_all[[2]][[2]]$ML[4, 1]))
# not biased: a regression slope of one, also for small clusters
model <- "level: 1 \n fw =~ 1*y1 + 1*y2 + 1*y3 \n fw ~~ 1*fw
          y1 ~~ 1*y1 \n y2 ~~ 1*y2 \n y3 ~~ 1*y3
          level: 2 \n fb =~ 1*y1 + 1*y2 + 1*y3 \n fb ~~ 0.5*fb
          y1 ~~ 0.1*y1 \n y2 ~~ 0.1*y2 \n y3 ~~ 0.1*y3 \n y1 + y2 + y3 ~ 0*1"
cl <- rep(1:5000, each = 2)
fb <- rnorm(5000, 0, sqrt(0.5))
fw <- rnorm(10000)
y <- fw + fb[cl] + matrix(rnorm(15000, 0, sqrt(0.1)), 5000)[cl, ] +
  matrix(rnorm(30000), 10000)
dat <- data.frame(y, cl)
names(dat)[1:3] <- paste0("y", 1:3)
fit <- sem_fast(model, dat, cluster = "cl", do.fit = FALSE)
s <- lapply(1:2, function(level) {
  lavPredict(fit, level = level, method = "ML", se = "standard")
})
stopifnot(
  abs(cov(s[[2]][, 1], fb) / var(fb) - 1) < 0.08,
  abs(cov(s[[1]][, 1], fw) / var(fw) - 1) < 0.08,
  abs(sqrt(mean((s[[2]][, 1] - fb)^2)) / attr(s[[2]], "se")[[1]][1] - 1) < 0.05
)

## 32. two levels: reliabilities and distances of the scores ------------------

# they depend on the size of the cluster and on the missing values
for (i in 1:2) {
  for (level in 1:2) {
    rows <- if (level == 1) which(rows_2l) else 1:16
    for (method in c("ML", "EBM")) {
      ref <- ref_2l_all[[i]][[level]][[method]]
      s <- lavPredict(fits_2l[[i]], level = level, method = method,
                      rel = TRUE, mdist = TRUE)
      check(attr(s, "rel")[[1]][rows, lv_2l[[level]]], ref[, 5:6], 1e-08)
      check(attr(s, "mdist")[[1]][rows], ref[, 7], 1e-06)
    }
  }
}
check(lavInspect(fits_2l[[1]], "fs.reliability"),
      attr(lavPredict(fits_2l[[1]], rel = TRUE), "rel")[[1]], 1e-10)
# transformed scores: they have the model-implied covariance matrix for every
# cluster size (the transformation is a linear function of the scores)
fit <- sem_fast(gsub("fw ~ x|fb ~ x|[+] x", "", model_2l), dat_2l,
                cluster = "cl")
for (level in 1:2) {
  v <- unclass(lavInspect(fit, "cov.lv")[[level]])
  unit_size <- if (level == 1) size[dat_2l$cl] else size
  for (method in c("ML", "EBM")) {
    s <- lavPredict(fit, level = level, method = method, acov = "standard")
    s2 <- lavPredict(fit, level = level, method = method, transform = TRUE)
    for (k in unique(size)) {
      rows <- which(unit_size == k)
      slopes <- t(coef(lm(s2[rows, ] ~ s[rows, ]))[-1, ])
      acov <- attr(s, "acov")[[1]][[rows[1]]]
      cov_s <- if (method == "ML") v + acov else v - acov
      check(slopes %*% cov_s %*% t(slopes), v, 1e-06)
    }
  }
}

## 33. two levels: conditional.x = TRUE ---------------------------------------

# the same as conditional.x = FALSE, for the same (given) parameters
dat <- dat_2l
dat$w <- rnorm(60)[dat$cl]
items <- paste0("y", 1:4)
model <- paste(
  "level: 1 \n fw =~ 1*y1 + 0.8*y2 + 0.7*y3 \n fw ~ 0.5*x \n fw ~~ 1*fw
   y4 ~ 0.6*fw + 0.3*x", paste(items, "~~ 0.8*", items, collapse = "\n"),
  "level: 2 \n fb =~ 1*y1 + 0.8*y2 + 0.7*y3 \n fb ~ 0.4*w \n fb ~~ 0.5*fb
   y4 ~ 0.7*fb", paste(items, "~~ 0.2*", items, collapse = "\n"),
  paste(items, "~ 1*1", collapse = "\n"), sep = "\n"
)
fits <- lapply(c(FALSE, TRUE), function(conditional_x) {
  suppressWarnings(sem(
    model, dat, cluster = "cl", conditional.x = conditional_x, fixed.x = TRUE,
    do.fit = FALSE
  ))
})
for (level in 1:2) {
  for (method in c("EBM", "ML")) {
    s <- lapply(fits, lavPredict, level = level, method = method,
                se = "standard", rel = TRUE, mdist = TRUE)
    check(s[[2]], s[[1]], 1e-08)
    for (a in c("se", "rel", "mdist")) {
      check(attr(s[[2]], a)[[1]], attr(s[[1]], a)[[1]], 1e-08)
    }
    for (type in c("yhat", "resid")) {
      s <- lapply(fits, lavPredict, level = level, method = method,
                  type = type)
      check(s[[2]][, colnames(s[[1]])], s[[1]], 1e-08)
    }
  }
  check(lavPredict(fits[[2]], level = level, newdata = dat),
        lavPredict(fits[[2]], level = level), 1e-10)
}

## 34. two levels: no latent variables at level 2 -----------------------------

fit <- sem_fast(paste(within, "\n level: 2 \n y1 ~~ y2 + y3 \n y2 ~~ y3"),
                dat_2l, cluster = "cl")
for (method in c("EBM", "ML")) {
  s <- lavPredict(fit, level = 2, method = method)
  stopifnot(identical(dim(s), c(60L, 0L)))
}

## 35. mdist, type = "lv" and "yhat": missing values --------------------------

# as section 26: the same as for the model without the missing variables
items <- paste0("y", 1:7)
lambda <- c(0.8, 0.6, 0.9, 0.5, 0.7, 0.9, 0.8)
model <- function(items) {
  i <- match(items, paste0("y", 1:7))
  paste(paste(c("f1", "f2")[1 + (i > 4)], "=~", lambda[i], "*", items,
              collapse = "\n"), "\n f1 ~~ 1*f1 + 0.4*f2 \n f2 ~~ 1*f2 \n",
        paste(items, "~~ 0.5*", items, "\n", items, "~ 1*1", collapse = "\n"))
}
dat <- as.data.frame(matrix(rnorm(20 * 7, 1), 20))
names(dat) <- items
miss <- list("y1", c("y2", "y6"), c("y1", "y2", "y7"), c("y5", "y6", "y7"))
for (i in 1:4) dat[i, miss[[i]]] <- NA
fit <- suppressWarnings(cfa(model(items), dat, missing = "ml", do.fit = FALSE))
for (method in c("ML", "EBM")) {
  for (type in c("lv", "yhat")) {
    d <- d2(fit, type = type, method = method)
    for (i in c(1:3, 5)) {
      obs <- items[!is.na(dat[i, ])]
      fit2 <- cfa(model(obs), dat[obs], do.fit = FALSE, meanstructure = TRUE)
      check(d[i], d2(fit2, type = type, method = method,
                     newdata = dat[i, obs]), 1e-06)
    }
  }
}
# all the indicators of f2 are missing: NA (ML), or the scores are linearly
# dependent (EBM)
stopifnot(is.na(d2(fit, method = "ML")[4]))
s <- lavPredict(fit, se = "standard")
check(d2(fit)[4], s[4, 1]^2 / (1 - attr(s, "se")[[1]][4, 1]^2), 1e-06)
check(lavInspect(fit, "mdist2.fs"), d2(fit, method = "ML"), 1e-08)

## 36. type = "yhat", "resid" and "fy": the indicators of composites ----------

# the expected value of an indicator, given the score of its composite
model <- "c1 <~ x1 + x2 + x3 \n c2 <~ x9 + x8 \n c3 <~ x7
  f =~ x4 + x5 + x6 \n f ~ c1 + c2 + c3"
dat <- HolzingerSwineford1939
dat[cbind(1:20, rep(match(c("x1", "x3", "x5", "x8"), names(dat)), 5))] <- NA
for (std_lv in c(FALSE, TRUE)) {
  fits <- list(
    sem_fast(model, HolzingerSwineford1939, std.lv = std_lv),
    sem_fast(model, HolzingerSwineford1939, std.lv = std_lv, group = "school",
             meanstructure = TRUE),
    sem_fast(model, dat, std.lv = std_lv, missing = "ml")
  )
  for (i in 1:3) {
    fit <- fits[[i]]
    pred <- function(...) lavPredict(fit, ..., drop_list_single_group = FALSE)
    est <- lavInspect(fit, "est", drop.list.single.group = FALSE)
    for (method in c("EBM", "ML")) {
      s <- pred(method = method)
      yhat <- pred(method = method, type = "yhat")
      resid <- pred(method = method, type = "resid")
      fy <- pred(method = method, type = "fy")
      for (g in seq_along(est)) {
        idx <- fit@Data@case.idx[[g]]
        for (k in c("c1", "c2", "c3")) {
          w <- est[[g]]$wmat[, k]
          w <- w[w != 0]
          y <- as.matrix((if (i == 3) dat else HS)[idx, names(w), drop = FALSE])
          sigma <- unclass(est[[g]]$theta)[names(w), names(w), drop = FALSE]
          # (without a meanstructure, the scores have mean zero)
          mu <- if (i == 1) colMeans(y) else est[[g]]$nu[names(w), 1]
          score <- s[[g]][, k] - (if (i == 1) 0 else sum(w * mu))
          if (method == "ML" && !anyNA(y)) {
            check(score, drop(t(t(y) - mu) %*% w), 1e-08)
          }
          cov_y <- drop(sigma %*% w)
          ref <- t(mu + outer(cov_y / sum(w * cov_y), score))
          check(yhat[[g]][, names(w)], ref, 1e-08)
          check(resid[[g]][, names(w)], y - ref, 1e-08)
          sd <- sqrt(diag(sigma) - cov_y^2 / sum(w * cov_y))
          if (k == "c3") {
            stopifnot(all(is.na(fy[[g]][, "x7"]))) # no residual variance
          } else {
            check(fy[[g]][, names(w)],
                  dnorm(y, ref, rep(sd, each = nrow(y))), 1e-08)
          }
        }
      }
    }
  }
}
# the distances are based on the same slopes
fit <- fits[[1]]
sigma <- unclass(lavInspect(fit, "sigma.hat"))
y <- as.matrix(HS[colnames(sigma)])
for (type in c("yhat", "resid")) {
  pred <- unclass(lavPredict(fit, type = type, method = "ML"))
  slopes <- coef(lm(pred ~ y))[-1, ]
  eig <- eigen(t(slopes) %*% sigma %*% slopes, symmetric = TRUE)
  k <- if (type == "yhat") 1:4 else 1:5 # 9 variables, 4 latent variables
  dev <- if (type == "yhat") t(t(pred) - colMeans(y)) else pred
  check(d2(fit, type = type, method = "ML"),
        (dev %*% eig$vectors[, k])^2 %*% (1 / eig$values[k]), 1e-06)
}

## 37. type = "fy": infinite values for the latent variables -------------------

items <- paste0("x", 1:3)
dat <- HS[1:200, items]
dat[] <- lapply(dat, function(x) findInterval(x, quantile(x, c(0.3, 0.7))) + 1L)
fit <- cfa("f =~ x1 + x2 + x3", dat, ordered = items)
new <- as.data.frame(matrix(1:3, 3, 3, dimnames = list(NULL, items)))
for (value in c(-Inf, Inf)) {
  fy <- lavPredict(fit, newdata = new, type = "fy", eta = value)
  check(fy, matrix(as.numeric(1:3 == (if (value < 0) 1 else 3)), 3, 3), 1e-12)
}

## 38. ordered data, ML: type = "yhat" and "fy" if a score is infinite --------

# the predicted values are based on the scores of type = "lv"; x6 depends on
# both latent variables
x <- make_model(cbind(c(0.8, 0.7, 0.6, 0, 0, 0.3), c(0, 0, 0, 0.6, 0.8, 0.7)),
                psi2, rep(0.5, 6), rep(list(t4), 6))
dat <- as.data.frame(rbind(
  c(1, 1, 1, 2, 3, 1), c(4, 4, 4, 4, 4, 4), c(4, 4, 4, 1, 1, 1),
  c(1, 2, 3, 2, 3, 2), c(NA, NA, NA, 2, 3, NA)
))
names(dat) <- paste0("y", 1:6)
s <- lavPredict(x$fit, newdata = dat, method = "ML")
stopifnot(identical(as.numeric(s[1:3, 1]), c(-Inf, Inf, Inf)),
          is.finite(s[1, 2]), identical(as.numeric(s[2:3, 2]), c(Inf, -Inf)),
          all(is.finite(s[4, ])), is.na(s[5, 1]), is.finite(s[5, 2]))
ref <- t(apply(s, 1, function(eta) {
  apply(x$par$lambda, 1, function(l) sum((l * eta)[l != 0]))
}))
ref[is.nan(ref)] <- NA
yhat <- lavPredict(x$fit, newdata = dat, method = "ML", type = "yhat")
stopifnot(!any(is.nan(yhat)), any(is.infinite(yhat)), is.na(yhat[3, "y6"]))
scale <- lavInspect(x$fit, "est")$delta[names(dat), 1]
check(yhat[, names(dat)], t(t(ref) * scale), 1e-10)
y <- as.matrix(dat)
up <- (c(t4, Inf)[y] - ref) / sqrt(0.5)
low <- (c(-Inf, t4)[y] - ref) / sqrt(0.5)
up[y == 4 & !is.na(ref)] <- Inf
low[y == 1 & !is.na(ref)] <- -Inf
fy <- lavPredict(x$fit, newdata = dat, method = "ML", type = "fy")
check(fy[, names(dat)], pnorm(up) - pnorm(low), 1e-10)

## 39. mdist, type = "resid": no latent variables ------------------------------

mdist_cat <- getFromNamespace("lav_predict_mdist_cat", "lavaan")
model <- "x3 ~ x1 + x2 \n x4 ~ x3 + x1"
dat <- HS
dat$x3[1:3] <- NA
dat$x4[3:5] <- NA
dat$x2[6:8] <- NA # affects both dependent variables
dat$x1[9] <- NA
fits <- list(
  sem_fast(model, HS, meanstructure = TRUE),
  sem_fast(model, HS, conditional.x = TRUE, meanstructure = TRUE),
  sem_fast(model, dat, missing = "ml.x", fixed.x = FALSE),
  sem_fast(model, dat[-(6:9), ], missing = "ml", conditional.x = TRUE)
)
for (i in 1:4) {
  est <- lavInspect(fits[[i]], "est")
  slopes_x <- if (is.null(est$gamma)) est$beta else est$gamma
  y <- c("x3", "x4")
  x <- c("x1", "x2")
  ib_inv <- solve(diag(2) - est$beta[y, y])
  slopes <- ib_inv %*% slopes_x[y, x]
  v <- ib_inv %*% est$psi[y, y] %*% t(ib_inv)
  new <- list(HS, HS, dat, dat[-(6:9), ])[[i]]
  r <- as.matrix(new[y]) - tcrossprod(as.matrix(new[x]), slopes) -
    rep(drop(ib_inv %*% est$alpha[y, 1]), each = nrow(new))
  ref <- apply(r, 1, function(r) {
    o <- !is.na(r)
    if (any(o)) sum(r[o] * solve(v[o, o], r[o])) else NA
  })
  for (method in c("EBM", "ML")) {
    check(suppressWarnings(d2(fits[[i]], type = "resid", method = method)),
          ref, 1e-08)
  }
  if (i < 3) {
    stopifnot(abs(mean(ref) - 2) < 1e-04)
    # the function for ordered variables (exact, if there are none)
    check(mdist_cat(lavobject = fits[[i]], type = "resid")[[1]]$d2, ref, 1e-08)
  }
}

## 40. ML scores: an observed dependent variable affects a latent variable ----

# the latent variables are constants: generalized least squares, without 'm'
n <- 300
x <- rnorm(n, 1)
m <- 0.6 * x + rnorm(n)
f <- 0.7 * m + rnorm(n, 0, 0.8)
z <- 0.6 * f + rnorm(n)
f2 <- 0.5 * z + 0.4 * m + rnorm(n)
dat <- data.frame(outer(f, c(1, 0.8, 0.7)), outer(f2, c(1, 0.9, 0.8))) +
  matrix(rnorm(6 * n), n)
items <- paste0("y", 1:6)
names(dat) <- items
dat <- cbind(dat, x, m, z)
dat_na <- dat
dat_na[matrix(rbinom(9 * n, 1, 0.15), n) == 1 & col(dat) != 7] <- NA
dat_na[1, 1:3] <- NA
dat_na[2, c(1:3, 9)] <- NA
gls <- function(y, lambda, theta, nu) {
  out <- rep(NA_real_, 2 * ncol(lambda))
  o <- which(!is.na(y))
  k <- which(colSums(lambda[o, , drop = FALSE] != 0) > 0)
  if (length(k) > 0) {
    b <- t(lambda[o, k, drop = FALSE] / diag(theta)[o])
    v <- solve(b %*% lambda[o, k, drop = FALSE])
    out[c(k, ncol(lambda) + k)] <- c(v %*% b %*% (y - nu)[o], sqrt(diag(v)))
  }
  out
}
model <- "f =~ y1 + y2 + y3 \n f2 =~ y4 + y5 + y6 \n m ~ x \n f ~ m \n z ~ f
          f2 ~ z + m \n z ~~ 0*m + 0*f2"
lv <- c("f", "f2")
for (missing in c("listwise", "ml")) {
  new <- if (missing == "ml") dat_na else dat
  for (conditional_x in c(FALSE, TRUE)) {
    fit <- sem_fast(model, new, missing = missing, meanstructure = TRUE,
                    conditional.x = conditional_x, fixed.x = TRUE)
    est <- lavInspect(fit, "est")
    # z is an indicator of f (but its effect on f2 is not used)
    lambda <- rbind(unclass(est$lambda)[items, lv], c(est$beta["z", "f"], 0))
    theta <- diag(c(diag(est$theta)[items], est$psi["z", "z"]))
    nu <- c(est$nu[items, 1], est$alpha["z", 1])
    ref <- t(apply(new[c(items, "z")], 1, gls, lambda, theta, nu))
    s <- lavPredict(fit, method = "ML", se = "standard", mdist = TRUE,
                    rel = TRUE)
    check(s, ref[, 1:2], 1e-08)
    se <- attr(s, "se")[[1]]
    check(se[rep_len(seq_len(nrow(se)), n), ], ref[, 3:4], 1e-08)
    check(lavPredict(fit, method = "ML", newdata = new[1:9, ]), ref[1:9, 1:2],
          1e-08)
    if (missing == "listwise" && conditional_x) {
      check(attr(s, "mdist")[[1]], dist, 1e-03) # the same model
    } else if (missing == "listwise") {
      # (not the usual expression for the covariance matrix of the scores: the
      # residual of z affects f2)
      v_all <- unclass(lavInspect(fit, "cov.all"))
      y <- c(items, "z")
      b <- t(lambda) %*% solve(theta)
      b <- solve(b %*% lambda, b)
      v_s <- b %*% v_all[y, y] %*% t(b)
      dev <- t(ref[, 1:2]) - lavInspect(fit, "mean.lv")[lv]
      dist <- colSums(dev * solve(v_s, dev))
      check(attr(s, "mdist")[[1]], dist, 1e-06)
      check(mdist_cat(lavobject = fit, type = "lv")[[1]]$d2, dist, 1e-06)
      cov_s <- b %*% v_all[y, lv]
      check(attr(s, "rel")[[1]][1:2],
            diag(cov_s)^2 / (diag(v_s) * diag(v_all[lv, lv])), 1e-08)
      # transformed scores: a linear function of the scores and x
      s2 <- suppressWarnings(
        lavPredict(fit, method = "ML", transform = TRUE)
      )
      slopes <- t(coef(lm(s2 ~ s + x))[-1, ])
      cov_x <- b %*% v_all[y, "x"]
      v_s <- rbind(cbind(v_s, cov_x), c(cov_x, v_all["x", "x"]))
      check(slopes %*% v_s %*% t(slopes), v_all[lv, lv], 1e-05)
    }
  }
}
# data from the model: the slope is one, and the standard errors are correct
model <- "f =~ 1*y1 + 0.8*y2 + 0.7*y3 \n m ~ 0.6*x \n f ~ 0.8*m
          f ~~ 0.4*f \n m ~~ 1*m \n y1 ~~ 1*y1 \n y2 ~~ 1*y2 \n y3 ~~ 1*y3
          y1 + y2 + y3 + m ~ 0*1"
n <- 10000
x <- rnorm(n)
m <- 0.6 * x + rnorm(n)
f <- 0.8 * m + rnorm(n, 0, sqrt(0.4))
dat <- data.frame(outer(f, c(1, 0.8, 0.7)) + matrix(rnorm(3 * n), n), m, x)
names(dat)[1:3] <- items[1:3]
fit <- sem_fast(model, dat, do.fit = FALSE)
s <- lavPredict(fit, method = "ML", se = "standard")
stopifnot(abs(cov(s[, 1], f) / var(f) - 1) < 0.04,
          abs(sqrt(mean((s[, 1] - f)^2)) / attr(s, "se")[[1]][1] - 1) < 0.03)

## 41. two levels: assemble = TRUE --------------------------------------------

# level = 2: one row per cluster (the groups and the clusters are not sorted)
dat <- dat_2l
dat$id <- paste0("c", dat$cl)
dat$g <- c("b", "a", "b")[1 + dat$cl %% 3]
dat <- dat[order(sin(seq_len(nrow(dat)))), ]
model <- "level: 1 \n fw =~ y1 + y2 + y3 \n level: 2 \n fb =~ y1 + y2 + y3"
fits <- list(
  sem_fast(model, dat, cluster = "id"),
  sem_fast(paste("group: 1 \n", model, "\n group: 2 \n", model), dat,
           cluster = "id", group = "g")
)
for (type in c("lv", "yhat")) {
  for (i in 1:2) {
    s <- lavPredict(fits[[i]], level = 2, type = type,
                    drop_list_single_group = FALSE)
    s2 <- lavPredict(fits[[i]], level = 2, type = type, assemble = TRUE)
    # the clusters of every group, in the order of the data
    id <- list(unique(dat$id))
    if (i == 2) id <- lapply(names(s), function(g) unique(dat$id[dat$g == g]))
    stopifnot(is.data.frame(s2), nrow(s2) == 60,
              identical(names(s2), c(colnames(s[[1]]), if (i == 2) "g", "id")),
              identical(s2$id, unlist(id)))
    if (i == 2) {
      stopifnot(identical(s2$g, dat$g[match(s2$id, dat$id)]))
    }
    check(as.matrix(s2[colnames(s[[1]])]), do.call(rbind, s), 1e-12)
  }
}
# level = 1: one row per case, as before
s <- lavPredict(fits[[2]], assemble = TRUE)
check(s$fw[dat$g == "a"], lavPredict(fits[[2]])$a, 1e-12)

## 42. composites with very different scales ----------------------------------

# the scores are weighted sums of the indicators, for every scale; the
# (co)variances and the means of the indicators are the sample values
w <- cbind(c(1, 0.5, 0.3, 0, 0, 0), c(0, 0, 0, 1, 0.4, 0.8))
x_names <- paste0("x", 1:6)
fixed <- function(lhs, op, value, rhs) {
  paste0(lhs, op, sprintf("%.17g", value), "*", rhs, collapse = "\n")
}
for (k in c(1e-08, 1e-05, 1, 1e+05, 1e+08)) {
  dat <- HS
  dat[x_names[4:6]] <- k * dat[x_names[4:6]]
  y <- as.matrix(dat[x_names])
  s <- y %*% w
  sds <- apply(s, 2, sd)
  idx <- rbind(cbind(1:3, 1:3), cbind(4:6, 4:6), c(1, 2), c(1, 3), c(2, 3),
               c(4, 5), c(4, 6), c(5, 6))
  model <- paste(sep = "\n",
    "c1 <~ 1*x1 + 0.5*x2 + 0.3*x3 \n c2 <~ 1*x4 + 0.4*x5 + 0.8*x6",
    "x7 + x8 ~ c1 + c2",
    fixed(x_names[idx[, 1]], "~~", cov(y)[idx], x_names[idx[, 2]]),
    fixed(x_names, "~", colMeans(y), "1"),
    fixed("c1", "~~", cov(s)[1, 2], "c2")
  )
  fit <- sem_fast(model, dat, meanstructure = TRUE, do.fit = FALSE)
  slopes <- t(w) %*% cov(y) * (t(w) != 0) / sds^2
  yhat <- t(colMeans(y) + t(slopes) %*% (t(s) - colMeans(s)))
  for (method in c("EBM", "ML")) {
    check(t(t(lavPredict(fit, method = method)) / sds), t(t(s) / sds), 1e-10)
    pred <- lavPredict(fit, method = method, type = "yhat")
    check(t(t(pred[, 1:6]) / apply(y, 2, sd)), t(t(yhat) / apply(y, 2, sd)),
          1e-10)
  }
}

## 43. composites with ordered indicators -------------------------------------

n <- 300
v <- matrix(c(1, 0.5, 0.3, 0.5, 1, 0.4, 0.3, 0.4, 1), 3)
x <- matrix(rnorm(3 * n), n) %*% chol(v)
f <- drop(x %*% c(1, 0.8, 0.6))
dat <- data.frame(x, 0.5 * f + rnorm(n), 0.4 * f + rnorm(n))
names(dat) <- c("x1", "x2", "x3", "y1", "y2")
ord <- dat
ord[1:3] <- lapply(ord[1:3], function(x) findInterval(x, c(-1, 0, 1)) + 1L)

# Gauss-Legendre nodes and weights on (a, b)
legendre <- function(a, b, n = 30) {
  i <- seq_len(n - 1)
  m <- matrix(0, n, n)
  m[cbind(i, i + 1)] <- m[cbind(i + 1, i)] <- i / sqrt(4 * i^2 - 1)
  e <- eigen(m, symmetric = TRUE)
  list(x = a + (b - a) * (e$values + 1) / 2, w = (b - a) * e$vectors[1, ]^2)
}
# the parameters, the limits of the latent responses for one case, and the
# log-density of the other variables, given the composite
comp_case <- function(fit, y) {
  est <- lavInspect(fit, "est")
  x_names <- rownames(est$wmat)[est$wmat[, "c1"] != 0]
  tau <- function(v) {
    c(-Inf, est$tau[startsWith(rownames(est$tau), paste0(v, "|")), 1], Inf)
  }
  y <- unlist(y)
  lim <- vapply(x_names, function(v) {
    if (is.na(y[v])) c(-Inf, Inf)
    else if (v %in% lavNames(fit, "ov.ord")) tau(v)[y[v] + 0:1]
    else rep(y[v], 2)
  }, c(0, 0))
  dep <- intersect(c("y1", "y2"), names(y)[!is.na(y)])
  a <- est$alpha[dep, 1]
  b <- est$beta[dep, "c1"]
  v_inv <- if (length(dep) > 0) solve(est$psi[dep, dep])
  list(lim = lim, w = est$wmat[x_names, "c1"],
       v = unclass(est$theta)[x_names, x_names, drop = FALSE],
       mu = est$nu[x_names, 1],
       log_dep = function(c) {
         vapply(c, function(c) {
           r <- y[dep] - a - b * c
           if (length(dep) > 0) -0.5 * sum(r * (v_inv %*% r)) else 0
         }, 0)
       })
}
# posterior mean and standard deviation: integrate over the latent responses
comp_mean <- function(k) {
  nodes <- lapply(seq_along(k$w), function(j) {
    if (k$lim[1, j] == k$lim[2, j]) return(list(x = k$lim[1, j], w = 1))
    sd <- sqrt(k$v[j, j])
    legendre(max(k$lim[1, j], k$mu[j] - 7 * sd),
             min(k$lim[2, j], k$mu[j] + 7 * sd))
  })
  x <- as.matrix(expand.grid(lapply(nodes, "[[", "x")))
  p <- apply(expand.grid(lapply(nodes, "[[", "w")), 1, prod)
  dev <- t(t(x) - k$mu)
  c <- drop(x %*% k$w)
  u <- match(c, unique(c))
  lp <- k$log_dep(unique(c))[u] - 0.5 * rowSums((dev %*% solve(k$v)) * dev)
  p <- p * exp(lp - max(lp))
  p <- p / sum(p)
  m <- sum(p * c)
  c(m, sqrt(sum(p * (c - m)^2)))
}
# three ordered indicators: the log-posterior of the composite, or its
# log-likelihood (ml = TRUE)
comp_log <- function(c, k, ml = FALSE) {
  s <- k$v - tcrossprod(k$v %*% k$w) / sum(k$w * (k$v %*% k$w))
  m <- drop(k$v %*% k$w) * c / sum(k$w * (k$v %*% k$w)) # (zero means)
  g <- s[1, 2] / s[1, 1]
  s2 <- sqrt(s[2, 2] - g * s[1, 2])
  inner <- function(x1) { # x2 is limited by its own limits, and those of x3
    rest <- c - k$w[1] * x1
    lo <- pmax(k$lim[1, 2], (rest - k$w[3] * k$lim[2, 3]) / k$w[2])
    up <- pmin(k$lim[2, 2], (rest - k$w[3] * k$lim[1, 3]) / k$w[2])
    m2 <- m[2] + g * (x1 - m[1])
    dnorm(x1, m[1], sqrt(s[1, 1])) *
      pmax(pnorm((up - m2) / s2) - pnorm((lo - m2) / s2), 0)
  }
  # the values of x1 where 'inner' is not smooth
  cuts <- (c - outer(k$w[2] * k$lim[, 2], k$w[3] * k$lim[, 3], "+")) / k$w[1]
  a <- max(k$lim[1, 1], m[1] - 8 * sqrt(s[1, 1]))
  b <- min(k$lim[2, 1], m[1] + 8 * sqrt(s[1, 1]))
  cuts <- sort(c(a, pmin(pmax(cuts[is.finite(cuts)], a), b), b))
  p <- sum(vapply(seq_along(cuts)[-1], function(i) {
    q <- legendre(cuts[i - 1], cuts[i])
    sum(q$w * inner(q$x))
  }, 0))
  prior <- if (ml) 0 else -0.5 * c^2 / sum(k$w * (k$v %*% k$w))
  log(p) + prior + k$log_dep(c)
}

mod <- "c1 <~ x1 + x2 + x3 \n y1 ~ c1 \n y2 ~ c1"
new <- ord[1:12, ]
new[9, c("y1", "y2")] <- NA
new[10, "x2"] <- NA
new[11, c("x1", "x3", "y1")] <- NA
new[12, ] <- list(4, 4, 4, NA, NA)
fit_ord <- function(model, dat, ordered) {
  suppressWarnings(sem(model, dat, ordered = ordered, missing = "pairwise"))
}
pred <- function(fit, new, method, ...) {
  s <- suppressWarnings(
    lavPredict(fit, newdata = new, method = method, se = "standard", ...)
  )
  cbind(unclass(s), attr(s, "se")[[1]])
}
fit <- fit_ord(mod, ord, c("x1", "x2", "x3"))
# posterior means
ref <- t(vapply(1:12, function(i) comp_mean(comp_case(fit, new[i, ])), c(0, 0)))
check(pred(fit, new, "EAP"), ref, 3e-03)
# posterior modes and ML scores: the derivative is zero, and the curvature
for (ml in c(FALSE, TRUE)) {
  s <- pred(fit, new, if (ml) "ML" else "EBM")
  if (ml) stopifnot(s[12, 1] == Inf, is.na(s[12, 2]))
  for (i in 1:9) {
    # (a small step: the second derivative is not continuous)
    f <- vapply(s[i, 1] + c(-1e-04, 0, 1e-04), comp_log, 0,
                k = comp_case(fit, new[i, ]), ml = ml)
    h <- -(f[1] - 2 * f[2] + f[3]) / 1e-08
    stopifnot(abs(f[3] - f[1]) / 2e-04 / h < 1e-03,
              abs(s[i, 2] - 1 / sqrt(h)) < 1e-03)
  }
}
# the predicted values are based on these scores
est <- lavInspect(fit, "est")
b <- drop(est$theta[1:3, 1:3] %*% est$wmat[1:3, 1]) / est$psi[1, 1]
s <- lavPredict(fit)
yhat <- lavPredict(fit, type = "yhat")
check(yhat[, 1:3], s %*% b, 1e-08)
# numeric indicators, one or two indicators
mixed <- transform(ord, x2 = dat$x2)
fit2 <- fit_ord(mod, mixed, c("x1", "x3"))
new2 <- mixed[1:8, ]
new2$x3[7] <- NA
new2$x2[8] <- NA
check(pred(fit2, new2, "EAP"), t(vapply(1:8, function(i) {
  comp_mean(comp_case(fit2, new2[i, ]))
}, c(0, 0))), 3e-03)
for (rhs in c("x1 + x2", "x1")) {
  fit3 <- fit_ord(paste("c1 <~", rhs, "\n y1 ~ c1 \n y2 ~ c1"), ord,
                  c("x1", "x2"))
  ref <- t(vapply(1:8, function(i) comp_mean(comp_case(fit3, ord[i, ])),
                  c(0, 0)))
  check(pred(fit3, ord[1:8, ], "EAP"), ref, 3e-03)
  # the posterior distribution has a single mode, within the limits
  s <- pred(fit3, ord[1:8, ], "EBM")[, 1]
  stopifnot(all(abs(s - ref[, 1]) < 2 * ref[, 2]))
}
# (the last model, with a single indicator) the mode is the mode for the other
# variables, or the nearest threshold
for (i in 1:8) {
  k <- comp_case(fit3, ord[i, ])
  o <- optimize(function(c) k$log_dep(c) - 0.5 * c^2 / k$v[1], pmax(pmin(
    k$lim[, 1], 9), -9), maximum = TRUE, tol = 1e-09)$maximum
  stopifnot(abs(s[i] - o) < 1e-05)
}
# only numeric indicators: the scores are known
part <- transform(ord, y1 = findInterval(y1, c(-1, 1)) + 1L)
part[1:3] <- dat[1:3]
fit4 <- fit_ord(mod, part, "y1")
for (method in c("EBM", "ML", "EAP")) {
  check(suppressWarnings(lavPredict(fit4, method = method)),
        as.matrix(part[1:3]) %*% lavInspect(fit4, "est")$wmat[1:3, 1], 1e-08)
}

# several composites and a factor, known parameters: if the data are from the
# model, the EAP scores have the smallest errors, and the posterior standard
# deviations are correct
n <- 1500
t1 <- matrix(c(1, 0.5, 0.5, 1), 2)
draw <- function(c) { # two indicators, given their (unweighted) sum
  c / 2 + outer(rnorm(n, 0, 0.5), c(1, -1))
}
c1 <- rnorm(n, 0, sqrt(3))
c2 <- 0.5 * c1 + rnorm(n, 0, sqrt(3 - 0.75))
f <- 0.4 * c1 + 0.3 * c2 + rnorm(n)
dat <- data.frame(draw(c1), draw(c2),
                  outer(f, c(1, 1, 1)) + matrix(rnorm(3 * n), n))
names(dat) <- c("x1", "x2", "x3", "x4", "y1", "y2", "y3")
dat[1:4] <- lapply(dat[1:4], function(x) findInterval(x, c(-0.8, 0.8)) + 1L)
fit <- suppressWarnings(sem(paste(
  "c1 <~ 1*x1 + 1*x2 \n c2 <~ 1*x3 + 1*x4 \n x1 ~~ 0.5*x2 \n x3 ~~ 0.5*x4
  f =~ 1*y1 + 1*y2 + 1*y3 \n c2 ~ 0.5*c1 \n f ~ 0.4*c1 + 0.3*c2 \n f ~~ 1*f
  y1 ~~ 1*y1 \n y2 ~~ 1*y2 \n y3 ~~ 1*y3 \n y1 + y2 + y3 ~ 0*1 \n",
  paste0("x", 1:4, " | -0.8*t1 + 0.8*t2", collapse = "\n")
), dat, ordered = paste0("x", 1:4), do.fit = FALSE))
true <- cbind(c1, c2, f)
eap <- lavPredict(fit, method = "EAP", se = "standard")
z <- (true - eap) / attr(eap, "se")[[1]]
stopifnot(all(abs(colMeans(z)) < 0.1), all(abs(apply(z, 2, sd) - 1) < 0.07))
ebm <- lavPredict(fit)
stopifnot(all(colMeans((true - eap)^2) < colMeans((true - ebm)^2)),
          all(diag(cor(true, ebm)) > 0.87))

## 44. a chain of composites: means -------------------------------------------

comps <- "c1 <~ x1 + x2 + x3 \n c2 <~ x4 + x5 + x6 \n c3 <~ x9 + x7 + x8"
for (paths in c("c2 ~ c1 \n c3 ~ c2", "c3 ~ c2 + c1 \n c2 ~ c1")) {
  fit <- sem_fast(paste(comps, "\n", paths), HS, meanstructure = TRUE)
  x <- as.matrix(HS[paste0("x", 1:9)]) %*%
    lavInspect(fit, "est")$wmat[paste0("x", 1:9), paste0("c", 1:3)]
  # the estimated means of the indicators are the sample means
  check(lavInspect(fit, "mean.lv")[1:3], colMeans(x), 1e-04)
  check(diag(lavInspect(fit, "cov.lv"))[1:3], colMeans(t(t(x) - colMeans(x))^2),
        1e-04)
  for (method in c("EBM", "ML")) {
    check(lavPredict(fit, method = method)[, 1:3], x, 1e-04)
  }
}

## 45. no latent variables: regressions, and covariances of other variables ---

# the observed values for the variables in the regression, and the means for
# the other variables
fit <- sem_fast("x3 ~ x1 + x2 \n x4 ~~ x5", HS, meanstructure = TRUE)
y_names <- c("x1", "x2", "x3", "x4", "x5")
y <- as.matrix(HS[y_names])
yhat <- cbind(y[, 1:3], mean(HS$x4), mean(HS$x5))
check(lavPredict(fit, type = "yhat")[, y_names], yhat, 1e-04)
check(lavPredict(fit, type = "resid")[, y_names], y - yhat, 1e-04)
sds <- sqrt(colMeans((y - yhat)^2))
check(lavPredict(fit, type = "fy")[, y_names[4:5]],
      cbind(dnorm(y[, 4], yhat[, 4], sds[4]), dnorm(y[, 5], yhat[, 5], sds[5])),
      1e-04)
# conditional.x = TRUE: the regression is used
fit <- sem_fast("x3 ~ x1 + x2 \n x4 ~~ x5", HS, conditional.x = TRUE)
yhat <- cbind(fitted(lm(x3 ~ x1 + x2, HS)), mean(HS$x4), mean(HS$x5))
check(lavPredict(fit, type = "yhat")[, y_names[3:5]], yhat, 1e-04)

## 46. residuals(type = "casewise"): conditional.x = TRUE ----------------------

fit <- sem_fast("f =~ x1 + x2 + x3 \n f ~ ageyr", HS, conditional.x = TRUE)
est <- lavInspect(fit, "est")
y <- t(HS[c("x1", "x2", "x3")])
l <- est$lambda[, "f"]
mean_f <- est$gamma["f", "ageyr"] * HS$ageyr
dev <- y - est$nu[, 1] - outer(l, mean_f)
w <- l / diag(est$theta)
s <- mean_f + drop(w %*% dev) / (sum(w * l) + 1 / est$psi["f", "f"])
check(residuals(fit, type = "casewise")[, c("x1", "x2", "x3")],
      t(y - est$nu[, 1] - outer(l, s)), 1e-06)

## 47. marginal reliabilities: conditional.x = TRUE ---------------------------

# the squared correlations between the scores and the latent variables
model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f1 + f2 ~ ageyr + grade"
dat <- HS[!is.na(HS$grade), ]
fit <- sem_fast(model, dat, conditional.x = TRUE)
est <- lavInspect(fit, "est")
f_names <- c("f1", "f2")
l <- est$lambda[paste0("x", 1:6), f_names]
psi <- est$psi[f_names, f_names]
theta <- diag(diag(est$theta[paste0("x", 1:6), paste0("x", 1:6)]))
b <- matrix(coef(fit)[c("f1~ageyr", "f2~ageyr", "f1~grade", "f2~grade")], 2)
v_x <- b %*% cov.wt(dat[c("ageyr", "grade")], method = "ML")$cov %*% t(b)
v_y <- l %*% psi %*% t(l) + theta
k <- psi %*% t(l) %*% solve(v_y)
ebm <- diag(v_x + k %*% l %*% psi)^2 / diag(v_x + k %*% v_y %*% t(k)) /
  diag(v_x + psi)
ml <- diag(v_x + psi) /
  diag(v_x + psi + solve(t(l) %*% solve(theta) %*% l))
rel <- function(...) attr(lavPredict(fit, rel = TRUE, ...), "rel")[[1]]
stopifnot(identical(names(rel()), f_names))
check(rel(), ebm, 1e-04)
check(rel(method = "ML"), ml, 1e-04)
check(lavInspect(fit, "fs.reliability"), ebm, 1e-04)
check(lavInspect(fit, "fs.determinacy"), sqrt(ebm), 1e-04)

## 48. fsm = TRUE: composites -------------------------------------------------

fit <- sem_fast("c1 <~ x1 + x2 + x3 \n f =~ x4 + x5 + x6 \n f ~ c1
                 x7 ~ f + c1", HS, meanstructure = TRUE)
y <- as.matrix(HS[lavNames(fit, "ov")])
for (method in c("EBM", "ML")) {
  s <- lavPredict(fit, method = method, fsm = TRUE)
  fsm <- attr(s, "fsm")[[1]]
  stopifnot(identical(colnames(fsm), colnames(y)))
  dev <- t(y) - colMeans(y)
  check(t(lavInspect(fit, "mean.lv")[1:2] + fsm[1:2, ] %*% dev), s, 1e-04)
}
# the weights of the composite
check(fsm["c1", ], c(lavInspect(fit, "est")$wmat[paste0("x", 1:3), "c1"],
                     numeric(4))[match(colnames(y), paste0("x", 1:7))], 1e-08)

## 49. mdist: messages --------------------------------------------------------

stopifnot(grepl("mdist = TRUE is only available", message_of(
  lavPredict(fit, type = "fy", mdist = TRUE)
)))
fit <- sem_fast("x1 ~~ x2 + x3", HS)
for (type in c("lv", "yhat")) {
  stopifnot(grepl("no latent variables", message_of(
    lavPredict(fit, type = type, mdist = TRUE)
  )))
}
y <- as.matrix(HS[c("x1", "x2", "x3")])
check(attr(lavPredict(fit, type = "resid", mdist = TRUE), "mdist")[[1]],
      mahalanobis(y, colMeans(y), lavInspect(fit, "cov.ov")), 1e-04)

## 50. mdist, type = "yhat": no latent variables ------------------------------

# the predicted values are the observed values of the variables in the
# regressions (conditional.x = TRUE: their expected values given the observed
# values of their predictors)
fit <- sem_fast("x4 ~ x3 \n x3 ~ x1 \n x5 ~~ x6", HS)
v <- c("x4", "x3", "x1")
ref <- mahalanobis(HS[v], colMeans(HS[v]), lavInspect(fit, "cov.ov")[v, v])
check(d2(fit, type = "yhat"), ref, 1e-06)
check(d2(fit, type = "yhat", method = "ML"), ref, 1e-06)
fit <- sem_fast("x4 ~ x3 \n x3 ~ x1", HS, conditional.x = TRUE)
v2 <- c("x3", "x1")
check(d2(fit, type = "yhat"),
      mahalanobis(HS[v2], colMeans(HS[v2]), cov(HS[v2]) * 300 / 301), 1e-06)
dat <- HS
dat$x4[1:9] <- NA
fit <- sem_fast("x4 ~ x3 \n x3 ~ x1", dat, missing = "ml", group = "school",
                fixed.x = FALSE)
im <- fitted(fit)
ref <- unlist(lapply(names(im), function(g) {
  y <- as.matrix(dat[dat$school == g, v])
  dev <- t(y) - im[[g]]$mean[v]
  apply(dev, 2, function(e) {
    o <- !is.na(e)
    sum(e[o] * solve(im[[g]]$cov[v, v][o, o], e[o]))
  })
}))
check(d2(fit, type = "yhat"), ref, 1e-06)

## 51. mdist: ordered data and conditional.x = TRUE ---------------------------

dat <- HS
dat$x4 <- findInterval(HS$x4, quantile(HS$x4, c(0.3, 0.7))) + 1L
x <- scale(HS[c("x1", "x2")], scale = FALSE)
d_x <- rowSums((x %*% solve(crossprod(x) / 301)) * x)
fits <- lapply(c(TRUE, FALSE), function(cond_x) {
  sem_fast("x4 ~ x1 + x2", dat, ordered = "x4", conditional.x = cond_x)
})
# no latent variables: no scores
for (fit in fits) check(d2(fit), numeric(301), 1e-10)
# the predicted values are the covariates, and a function of the covariates
# (here, the covariance matrix of the covariates is divided by n - 1)
check(d2(fits[[1]], type = "yhat"), d_x * 300 / 301, 1e-06)
# conditional.x = FALSE: also the residual, a truncated normal variable
est <- lavInspect(fits[[2]], "est")
slopes <- est$beta["x4", c("x1", "x2")]
cuts <- c(-Inf, est$tau[, 1], Inf)
mean_y <- drop(as.matrix(HS[c("x1", "x2")]) %*% slopes) + est$alpha["x4", 1]
sd_y <- sqrt(est$psi["x4", "x4"])
a <- (cuts[dat$x4] - mean_y) / sd_y
b <- (cuts[dat$x4 + 1] - mean_y) / sd_y
part <- function(z) ifelse(is.finite(z), z * dnorm(z), 0)
e2 <- 1 + (part(a) - part(b)) / (pnorm(b) - pnorm(a))
set.seed(1)
check(d2(fits[[2]], type = "yhat"), d_x + e2, 0.25)
# one factor (numeric data: exact), including the variance that is explained by
# the covariate
fit <- sem_fast("f =~ x1 + x2 + x3 \n f ~ grade", HS[!is.na(HS$grade), ],
                conditional.x = TRUE)
est <- lavInspect(fit, "est")
y <- as.matrix(HS[!is.na(HS$grade), c("x1", "x2", "x3")])
x <- HS$grade[!is.na(HS$grade)]
l <- est$lambda[, "f"]
slope <- est$gamma["f", "grade"]
v_y <- est$psi["f", "f"] * tcrossprod(l) + diag(diag(est$theta))
w <- drop(solve(v_y, l)) * est$psi["f", "f"]
dev <- slope * (x - mean(x)) +
  drop(w %*% (t(y) - est$nu[, 1] - outer(l, slope * x)))
v_x <- mean((x - mean(x))^2)
ref <- dev^2 / (slope^2 * v_x + sum(w * (v_y %*% w)))
for (o in c(1, 2)) {
  d <- if (o == 1) d2(fit) else mdist_cat(lavobject = fit, type = "lv",
                                          method = "EBM")[[1]]$d2
  check(d, ref, 1e-06)
}

## 52. mdist, type = "resid": the scale of the variables ----------------------

# the distance of the observed variables, minus the distance of the ML scores
ref_resid <- function(y, mu, sigma, l) {
  apply(t(y) - mu, 2, function(e) {
    o <- !is.na(e)
    s_inv <- solve(sigma[o, o])
    l <- l[o, colSums(l[o, , drop = FALSE] != 0) > 0, drop = FALSE]
    z <- t(l) %*% s_inv %*% e[o]
    sum(e[o] * s_inv %*% e[o]) - sum(z * solve(t(l) %*% s_inv %*% l, z))
  })
}
items <- paste0("x", 1:6)
dat <- HS
dat$x1[1:9] <- NA
dat[5:20, c("x5", "x6")] <- NA
for (units in c(1, 30)) {
  new <- dat
  new$x1 <- units * dat$x1
  fit <- cfa("f1 =~ x2 + x1 + x3 \n f2 =~ x4 + x5 + x6", new, missing = "ml",
             se = "none", test = "none", baseline = FALSE)
  est <- lavInspect(fit, "est")
  im <- fitted(fit)
  d <- ref_resid(as.matrix(new[items]), im$mean[items], im$cov[items, items],
                 est$lambda[items, ])
  for (method in c("EBM", "ML")) {
    check(d2(fit, type = "resid", method = method), d, 1e-06)
  }
  # with a covariate
  new <- HS
  new$x1 <- units * HS$x1
  v <- c("x1", "x2", "x3", "x4")
  for (cond_x in c(FALSE, TRUE)) {
    fit <- sem_fast("f =~ x2 + x1 + x3 \n f ~ x4", new, conditional.x = cond_x)
    l <- lavInspect(fit, "est")$lambda[v[1:3], "f"]
    fit <- sem_fast("f =~ x2 + x1 + x3 \n f ~ x4", new)
    s <- lavInspect(fit, "cov.ov")[v, v]
    # given the covariate
    b <- s[1:3, 4] / s[4, 4]
    y <- scale(new[v], scale = FALSE)
    d <- ref_resid(y[, 1:3] - outer(y[, 4], b), 0, s[1:3, 1:3] -
                     tcrossprod(b) * s[4, 4], cbind(l))
    stopifnot(abs(mean(d) - 2) < 0.01)
    check(d2(fit, type = "resid"), d, 1e-04)
  }
}

## 53. fsm = TRUE: scores - mean = fsm (y - mean) -----------------------------

for (model in c("f =~ x1 + x2 + x3 \n x4 ~ f + x5",
                "f =~ x1 + x2 + x3 \n f ~ x4",
                "f =~ x1 + x2 + x3 \n g =~ x7 + x8 + x9 \n g ~ x4 \n x4 ~ f")) {
  for (cond_x in c(FALSE, TRUE)) {
    fit <- sem_fast(model, HS, meanstructure = TRUE,
                    conditional.x = cond_x && !grepl("g", model))
    for (method in c("EBM", "ML")) {
      s <- lavPredict(fit, method = method, fsm = TRUE)
      fsm <- attr(s, "fsm")[[1]]
      stopifnot(setequal(colnames(fsm), lavNames(fit, "ov")))
      s_y <- fsm %*% (t(HS[colnames(fsm)]) - colMeans(HS[colnames(fsm)]))
      check(scale(s, scale = FALSE), scale(t(s_y), scale = FALSE), 1e-08)
      check(colMeans(s) - rowMeans(s_y), colMeans(s), 1e-08)
    }
  }
}
# only indicators: the regression coefficients of the factors
fit <- sem_fast("f =~ x3 + x1 + x2", HS)
l <- lavInspect(fit, "est")$lambda
check(attr(lavPredict(fit, fsm = TRUE), "fsm")[[1]][, rownames(l)],
      lavInspect(fit, "cov.lv")[1] *
        solve(lavInspect(fit, "cov.ov")[rownames(l), rownames(l)], l), 1e-08)

## 54. standard errors: indicators with a small variance ----------------------

dat <- HS
items <- c("x1", "x2", "x3")
dat[items] <- 1e-04 * HS[items]
for (model in c("f =~ x1 + x2 + x3", "f =~ x1 + x2 + x3 \n x1 ~~ 0*x1")) {
  se <- lapply(list(HS, dat), function(x) {
    fit <- suppressMessages(sem_fast(model, x))
    attr(lavPredict(fit, se = "standard"), "se")[[1]]
  })
  stopifnot(identical(is.na(se[[1]][1]), grepl("~~", model)))
  check(1e+04 * se[[2]], se[[1]], 1e-05)
}

## 55. covariates with a variance in the model syntax -------------------------

# a covariate has its observed value, as if the variance is not in the syntax
model <- "f =~ x1 + x2 + x3 \n f ~ x4 \n x7 ~ f + x4 \n x8 ~ x7"
fit <- sem_fast(paste(model, "\n x4 ~~ x4"), HS, meanstructure = TRUE)
fit2 <- sem_fast(model, HS, meanstructure = TRUE)
est <- lavInspect(fit, "est")
s <- lavPredict(fit)[, 1]
yhat7 <- est$alpha["x7", 1] + est$beta["x7", "f"] * s +
  est$beta["x7", "x4"] * HS$x4
yhat <- cbind(x1 = est$nu["x1", 1] + s, x4 = HS$x4, x7 = yhat7,
              x8 = est$alpha["x8", 1] + est$beta["x8", "x7"] * HS$x7)
v <- colnames(yhat)
check(lavPredict(fit, type = "yhat")[, v], yhat, 1e-08)
check(lavPredict(fit, type = "resid")[, v], as.matrix(HS[v]) - yhat, 1e-08)
check(lavPredict(fit, type = "yhat", eta = cbind(s))[, v], yhat, 1e-08)
check(lavPredict(fit, type = "fy")[, "x7"],
      dnorm(HS$x7, yhat7, sqrt(est$psi["x7", "x7"])), 1e-08)
for (type in c("yhat", "resid")) {
  check(d2(fit, type = type), d2(fit2, type = type), 1e-04)
}
# a dependent variable, although the effect is zero
fit <- sem_fast("f =~ x1 + x2 + x3 \n f ~ x4 \n x4 ~ 0*x5", HS)
check(lavPredict(fit, type = "yhat")[, "x4"], rep(mean(HS$x4), 301), 1e-04)
# two levels
model <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 \n x1 ~~ x1
          level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1 \n w1 ~~ w1"
fit <- sem_fast(model, Demo.twolevel, cluster = "cluster")
check(lavPredict(fit, type = "yhat")[, c("x1", "w1")],
      as.matrix(Demo.twolevel[c("x1", "w1")]), 1e-08)

## 56. needless warnings ------------------------------------------------------

old <- options(warn = 2)
fit <- sem("c1 <~ x1 + x2 + x3 \n x4 ~ c1", HS)
stopifnot(identical(colnames(lavPredict(fit)), "c1"))
fit <- sem("f =~ x1 + x2 + x3 \n x4 ~ f", HS)
for (method in c("EBM", "ML")) {
  s <- lavPredict(fit, method = method, transform = TRUE, fsm = TRUE)
  # the scores have the model-implied variance
  fsm <- attr(s, "fsm")[[1]]
  check(fsm %*% lavInspect(fit, "cov.ov")[colnames(fsm), colnames(fsm)] %*%
          t(fsm), lavInspect(fit, "cov.lv"), 1e-08)
}
options(old)

## 57. two levels: composites at level 2 --------------------------------------

# a composite with one outcome: the same as a regression on its indicators
level1 <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 \n level: 2 \n"
fits <- lapply(c("c1 <~ w1 + w2 \n fb =~ y1 + y2 + y3 \n fb ~ c1",
                 "fb =~ y1 + y2 + y3 \n fb ~ w1 + w2"), function(level2) {
  sem(paste(level1, level2), Demo.twolevel, cluster = "cluster",
      fixed.x = FALSE, se = "none", test = "none", baseline = FALSE)
})
stopifnot(abs(logLik(fits[[1]]) - logLik(fits[[2]])) < 1e-04)
s <- lapply(fits, lavPredict, level = 2L)
check(s[[1]][, "fb"], s[[2]][, "fb"], 1e-03)
check(lavPredict(fits[[1]]), lavPredict(fits[[2]]), 1e-03)
weight <- coef(fits[[1]])["c1<~w2.l2"]
dat <- Demo.twolevel[!duplicated(Demo.twolevel$cluster), ]
check(s[[1]][, "c1"], dat$w1 + weight * dat$w2, 1e-08)
check(coef(fits[[2]])[c("fb~w1.l2", "fb~w2.l2")],
      coef(fits[[1]])["fb~c1.l2"] * c(1, weight), 1e-04)

## 58. composites with badly scaled indicators --------------------------------

model <- "c1 <~ x1 + x2 + x3 \n x4 ~ c1 \n x5 ~ c1 \n x6 ~ c1"
fit_units <- function(units, dat = HS, ...) {
  for (j in 1:3) dat[[paste0("x", j)]] <- units[j] * dat[[paste0("x", j)]]
  suppressMessages(suppressWarnings(
    sem(model, dat, meanstructure = TRUE, baseline = FALSE, ...)
  ))
}
fit <- fit_units(c(1, 1, 1))
for (units in list(rep(1e+06, 3), rep(1e-05, 3), c(1e+05, 1e-03, 2e+06))) {
  fit2 <- fit_units(units)
  stopifnot(lavInspect(fit2, "converged"),
            abs(fitMeasures(fit2, "chisq") - fitMeasures(fit, "chisq")) < 1e-04)
  scales <- c(units[1] / units[2:3], rep(1 / units[1], 3))
  par <- c("c1<~x2", "c1<~x3", "x4~c1", "x5~c1", "x6~c1")
  check(coef(fit2)[par] / scales, coef(fit)[par], 1e-04)
  check(sqrt(diag(vcov(fit2)))[par] / scales, sqrt(diag(vcov(fit)))[par], 1e-04)
}
# missing values: the fixed covariances of the indicators
dat <- HS
dat$x4[1:20] <- NA
units <- c(1e+05, 1e-03, 2e+06)
s <- fitted(fit_units(units, dat, missing = "ml"))$cov
items <- c("x1", "x2", "x3")
check(s[items, items] / tcrossprod(units), cov.wt(HS[items], method = "ML")$cov,
      1e-04)

## 59. two levels, conditional.x = TRUE: covariates at both levels ------------

# the same results as for conditional.x = FALSE, for every order of the
# covariates
set.seed(12)
size <- rep(c(5, 8, 11), 30)
j <- rep(seq_along(size), size)
n <- length(j)
w <- rnorm(90, 5)
v <- rnorm(90, -3)
x_b <- 3 + 0.5 * (w - 5) + rnorm(90)
z <- rnorm(n, 4)
x_w <- 0.6 * (z - 4) + rnorm(n)
f_b <- 0.5 * x_b + 0.4 * w + rnorm(90, 0, 0.6)
f_w <- 0.5 * x_w + 0.3 * z + rnorm(n)
dat <- data.frame(j, w = w[j], v = v[j], z, x = x_b[j] + x_w,
                  x2 = rnorm(90, 2)[j] + 0.3 * x_w + rnorm(n),
                  yb = (f_b + rnorm(90))[j], g = c("a", "b")[1 + j %% 2])
for (i in 1:3) {
  dat[[paste0("y", i)]] <- (f_b + rnorm(90, 0, 0.3))[j] + f_w + rnorm(n, 0, 0.8)
}
dat_x <- dat
model <- function(level1, level2) {
  paste("level: 1 \n fw =~ y1 + y2 + y3 \n fw ~", level1,
        "\n level: 2 \n fb =~ y1 + y2 + y3 \n fb ~", level2, "\n")
}
two_groups <- paste("group: a \n", model("z + x", "w + x"),
                    "group: b \n", model("x + z", "x + v"))
models <- list(
  model("x + z", "x"), model("x", "w + x"),
  paste(model("z + x2 + x", "w + x + v + x2"), "yb ~ fb + w + x"), two_groups
)
for (m in models) {
  fits <- lapply(c(FALSE, TRUE), function(cond_x) {
    suppressWarnings(sem(m, dat, cluster = "j", conditional.x = cond_x,
                         group = if (identical(m, two_groups)) "g",
                         se = "none", test = "none", baseline = FALSE))
  })
  stopifnot(abs(logLik(fits[[1]]) - logLik(fits[[2]])) < 1e-04)
  par <- names(coef(fits[[1]]))
  check(coef(fits[[2]])[par], coef(fits[[1]]), 2e-03)
  for (level in 1:2) {
    for (type in c("lv", "yhat")) {
      s <- lapply(fits, lavPredict, level = level, type = type, method = "ML",
                  drop_list_single_group = FALSE)
      for (g in seq_along(s[[1]])) {
        check(s[[2]][[g]][, colnames(s[[1]][[g]])], s[[1]][[g]], 5e-03)
      }
    }
  }
}

## 60. two levels, conditional.x = TRUE: robust standard errors and tests -----

# (with the data and the models of section 59)
fit_2l <- function(model, cond_x, ...) {
  suppressWarnings(sem(model, dat, cluster = "j", conditional.x = cond_x,
                       baseline = FALSE, fit.by.level = FALSE, ...))
}
se_of <- function(fit) sqrt(diag(vcov(fit)))
m <- model("z", "w")
fit <- fit_2l(m, TRUE, se = "first.order", test = "none")
# the loglikelihood of every cluster, as a function of the free parameters
logl_cluster <- function(par) {
  l_w <- c(1, par[c("fw=~y2", "fw=~y3")])
  l_b <- c(1, par[c("fb=~y2.l2", "fb=~y3.l2")])
  s_w <- par["fw~~fw"] * tcrossprod(l_w) +
    diag(par[c("y1~~y1", "y2~~y2", "y3~~y3")])
  s_b <- par["fb~~fb.l2"] * tcrossprod(l_b) +
    diag(par[c("y1~~y1.l2", "y2~~y2.l2", "y3~~y3.l2")])
  e <- as.matrix(dat[c("y1", "y2", "y3")]) -
    rep(par[c("y1~1.l2", "y2~1.l2", "y3~1.l2")], each = n) -
    outer(par["fw~z"] * dat$z, l_w) - outer(par["fb~w.l2"] * dat$w, l_b)
  # the cluster means and the deviations from these means are independent
  e_mean <- rowsum(e, dat$j) / size
  e_dev <- e - e_mean[dat$j, ]
  out <- -0.5 * rowsum(rowSums((e_dev %*% solve(s_w)) * e_dev), dat$j)[, 1] -
    0.5 * (size - 1) * log(det(s_w))
  for (k in unique(size)) {
    idx <- which(size == k)
    v <- s_b + s_w / k
    out[idx] <- out[idx] - 0.5 * log(det(v)) -
      0.5 * rowSums((e_mean[idx, ] %*% solve(v)) * e_mean[idx, ])
  }
  out
}
par <- coef(fit)
h <- 1e-04
score <- vapply(seq_along(par), function(i) {
  step <- replace(0 * par, i, h)
  (logl_cluster(par + step) - logl_cluster(par - step)) / (2 * h)
}, numeric(90L))
check(se_of(fit) / sqrt(diag(solve(crossprod(score)))), rep(1, length(par)),
      1e-04)

# the same results as for conditional.x = FALSE
compare_robust <- function(model, ...) {
  fits <- lapply(c(FALSE, TRUE), fit_2l, model = model,
                 se = "robust.huber.white", ...)
  par <- names(coef(fits[[1]]))
  check(coef(fits[[2]])[par], coef(fits[[1]]), 1e-03)
  check(se_of(fits[[2]])[par] / se_of(fits[[1]]), rep(1, length(par)), 1e-03)
  fits
}
fits <- compare_robust(paste(model("z + x", "w + x"), "yb ~ fb + w"),
                       test = "yuan.bentler.mplus")
check(fitMeasures(fits[[2]], "chisq.scaling.factor"),
      fitMeasures(fits[[1]], "chisq.scaling.factor"), 1e-03)
fits <- compare_robust(paste("group: a \n", model("z + x", "x"),
                             "group: b \n", model("x", "w + x")),
                       group = "g", information = "expected",
                       test = "yuan.bentler")
check(fitMeasures(fits[[2]], "chisq.scaling.factor"),
      fitMeasures(fits[[1]], "chisq.scaling.factor"), 1e-03)

## 61. two levels, conditional.x = TRUE: endogenous at one level only ---------

m <- model("x \n x ~ z", "w + x")
fits <- list(fit_2l(m, FALSE, fixed.x = FALSE),
             fit_2l(paste(m, "x ~ w"), TRUE), fit_2l(m, TRUE),
             fit_2l(m, FALSE))
par <- c("fw~x", "x~z", "fb~w.l2", "fb~x.l2")
for (i in 2:4) {
  check(coef(fits[[i]])[par], coef(fits[[1]])[par], 1e-03)
  check(se_of(fits[[i]])[par], se_of(fits[[1]])[par], 1e-03)
  check(fitMeasures(fits[[i]], "chisq"), fitMeasures(fits[[1]], "chisq"),
        1e-02)
}
# dependent at the between level only: x is not fixed at the within level
# either, because its within-level variance is not a sample statistic of the
# model
m <- model("x + z", "w + x \n x ~ w")
fits <- list(fit_2l(m, FALSE, fixed.x = FALSE), fit_2l(m, FALSE),
             fit_2l(m, TRUE))
par <- c("fw~x", "fw~z", "fb~w.l2", "fb~x.l2", "x~w.l2", "x~~x.l2")
for (i in 2:3) {
  check(coef(fits[[i]])[par], coef(fits[[1]])[par], 1e-03)
  check(se_of(fits[[i]])[par], se_of(fits[[1]])[par], 1e-03)
  check(fitMeasures(fits[[i]], "chisq"), fitMeasures(fits[[1]], "chisq"),
        1e-02)
}
check(coef(fits[[2]])["x~~x"], coef(fits[[1]])["x~~x"], 1e-03)
# (conditional.x = TRUE: the regression on z, and the residual variance)
v_x <- lavInspect(fits[[1]], "est")[[1]]$psi[c("x", "z"), c("x", "z")]
check(coef(fits[[3]])["x~~x"], v_x[1, 1] - v_x[1, 2]^2 / v_x[2, 2], 1e-03)

## 62. two levels, conditional.x = TRUE: the order of the covariates ----------

fits <- lapply(list(c("x + z", "x + w"), c("z + x", "w + x")), function(x) {
  fit_2l(model(x[1], x[2]), TRUE, se = "none")
})
test <- "browne.residual.nt.model"
check(lavTest(fits[[2]], test = test)$stat,
      lavTest(fits[[1]], test = test)$stat, 1e-04)
# the sample statistics (of the fixed covariates of the between level), and the
# residuals
for (fit in fits) {
  h1 <- lavInspect(fit, "sampstat")[[2]]
  im <- fitted(fit)[[2]]
  v <- c("w", "x")
  check(h1$cov["w", "w"], mean((w - mean(w))^2), 1e-03)
  check(h1$mean["w"], mean(w), 1e-03)
  check(h1$cov[v, v], im$cov[v, v], 1e-04)
  check(residuals(fit)[[2]]$cov[v, v], matrix(0, 2, 2), 1e-04)
}
check(fitMeasures(fits[[1]], "srmr"), fitMeasures(fits[[2]], "srmr"), 1e-05)

## 63. mdist: the function for ordered data, if there are none ----------------

models <- list(
  "x5 ~ ageyr \n f =~ x1 + x2 + x3 \n f ~ x5",
  "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f2 ~ f1 \n x9 ~ f1",
  "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f3 =~ x7 + x8 + x9
   g =~ f1 + f2 + f3 \n g ~ ageyr \n f1 ~ sex",
  "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f1 + f2 ~ ageyr + sex
   x7 ~ f1 + sex",
  "f =~ x1 + x2 + x3 \n x4 ~ f + ageyr \n x5 ~ x4 + f"
)
for (m in models) {
  fits <- lapply(c(FALSE, TRUE), function(cond_x) {
    sem_fast(m, HS, meanstructure = TRUE, conditional.x = cond_x)
  })
  for (type in c("lv", "yhat", "resid")) {
    for (method in c("EBM", "ML")) {
      ref <- d2(fits[[1]], type = type, method = method)
      # (the predicted values of the function always include the covariates)
      for (fit in fits) {
        check(mdist_cat(lavobject = fit, type = type, method = method)[[1]]$d2,
              ref, 1e-02)
      }
    }
  }
}
# residuals: the part of the data that does not depend on the latent variables
fit <- sem_fast(models[[2]], HS, meanstructure = TRUE)
est <- lavInspect(fit, "est")
v <- c(paste0("x", 1:6), "x9")
l <- rbind(unclass(est$lambda)[v[1:6], c("f1", "f2")],
           c(est$beta["x9", "f1"], 0))
ref <- ref_resid(as.matrix(HS[v]), fitted(fit)$mean[v], fitted(fit)$cov[v, v],
                 l)
for (method in c("EBM", "ML")) {
  check(mdist_cat(lavobject = fit, type = "resid", method = method)[[1]]$d2,
        ref, 1e-06)
}
# the expected residuals: numeric data, so these are the residuals
for (m in models[c(1, 2, 4, 5)]) {
  fit <- sem_fast(m, HS, meanstructure = TRUE)
  for (method in c("EBM", "ML")) {
    out <- mdist_cat(lavobject = fit, type = "resid", method = method)[[1]]
    check(out$resid, lavPredict(fit, type = "resid", method = method), 1e-10)
  }
}

## 64. ML scores: missing covariates ------------------------------------------

# the latent variables are constants; a missing covariate is random, with its
# own distribution (given the other covariates): f ~ x4 is not used
dat <- HS
dat$x4[1:60] <- NA
dat$x7[41:80] <- NA
dat$x1[21:50] <- NA
dat$x5[c(1:10, 90:99)] <- NA
model <- "f =~ x1 + x2 + x3 \n f ~ x4 + x5 \n x7 ~ x4 + f \n x4 ~~ x5"
items <- c("x1", "x2", "x3", "x7")
x <- c("x4", "x5")
for (m in list(model, sub("\n x4 ~~ x5", "", model))) {
  fit <- sem_fast(m, dat, missing = "ml", fixed.x = FALSE)
  est <- lavInspect(fit, "est")
  im <- fitted(fit)
  l <- c(est$lambda[items[1:3], "f"], est$beta["x7", "f"])
  b <- rbind(matrix(0, 3, 2), c(est$beta["x7", "x4"], 0))
  theta <- diag(c(diag(est$theta)[items[1:3]], est$psi["x7", "x7"]))
  nu <- c(est$nu[items[1:3], 1], est$alpha["x7", 1])
  ref <- t(apply(dat[c(items, x)], 1, function(d) {
    y <- d[items]
    e_x <- d[x]
    v_x <- im$cov[x, x]
    o <- which(!is.na(e_x))
    e_x <- im$mean[x]
    if (length(o) > 0) {
      slopes <- v_x[, o] %*% solve(v_x[o, o])
      e_x <- e_x + drop(slopes %*% (d[x] - im$mean[x])[o])
      v_x <- v_x - slopes %*% v_x[o, ]
    }
    ok <- !is.na(y)
    v_inv <- solve((theta + b %*% v_x %*% t(b))[ok, ok])
    info <- sum(l[ok] * v_inv %*% l[ok])
    c(sum(l[ok] * v_inv %*% (y - nu - b %*% e_x)[ok]) / info, sqrt(1 / info))
  }))
  s <- lavPredict(fit, method = "ML", se = "standard")
  check(s, ref[, 1], 1e-08)
  check(attr(s, "se")[[1]], ref[, 2], 1e-08)
}

## 65. conditional.x = TRUE: a predictor that is not a covariate --------------

models <- c("f =~ x1 + x2 + x3 \n f ~ x4 + x5 \n x4 ~~ x4 \n x7 ~ x4 + f",
            "f =~ x1 + x2 + x3 \n x7 ~ x3 + x5")
for (m in models) {
  fits <- lapply(c(FALSE, TRUE), function(cond_x) {
    sem_fast(m, HS, meanstructure = TRUE, conditional.x = cond_x)
  })
  stopifnot(fits[[2]]@Model@conditional.x)
  par <- names(coef(fits[[1]]))
  check(coef(fits[[2]])[par], coef(fits[[1]]), 1e-04)
  for (method in c("EBM", "ML")) {
    for (type in c("lv", "yhat")) {
      s <- lapply(fits, lavPredict, type = type, method = method)
      check(s[[2]], s[[1]][, colnames(s[[2]])], 1e-04)
    }
  }
}
# x4 is independent of the covariate x5
fit <- sem_fast(models[1], HS, meanstructure = TRUE, conditional.x = TRUE)
check(coef(fit)["x4~~x4"], mean((HS$x4 - mean(HS$x4))^2), 1e-04)
check(lavPredict(fit, type = "yhat")[, "x4"], HS$x4, 1e-08)

## 66. two levels, fixed.x = TRUE: a covariate at one level only --------------

# x is a dependent variable at one level, and a covariate at the other level:
# free (co)variances and means at both levels (with the data of section 59)
dat <- dat_x
model_x <- function(level1, level2) {
  paste("level: 1 \n fw =~ y1 + y2 + y3 \n fw ~", level1,
        "\n level: 2 \n fb =~ y1 + y2 + y3 \n fb ~", level2, "\n")
}
fits <- lapply(c(TRUE, FALSE), function(fixed_x) {
  suppressWarnings(sem(model_x("x \n x ~ z", "w + x"), dat, cluster = "j",
                       fixed.x = fixed_x))
})
fit <- fits[[1]]
# the loglikelihood (given z and w), as a function of the free parameters
w_j <- dat$w[!duplicated(dat$j)]
logl <- function(par) {
  l_w <- c(1, par[c("fw=~y2", "fw=~y3")])
  l_b <- c(1, par[c("fb=~y2.l2", "fb=~y3.l2")])
  # y1, y2, y3 and x, as a function of the residuals of the factor and x
  a_w <- cbind(c(l_w, 0), c(l_w * par["fw~x"], 1))
  a_b <- cbind(c(l_b, 0), c(l_b * par["fb~x.l2"], 1))
  var_w <- mean((w_j - mean(w_j))^2)
  slope <- par["w~~x.l2"] / var_w # of x at level 2
  s_w <- a_w %*% (par[c("fw~~fw", "x~~x")] * t(a_w)) +
    diag(c(par[c("y1~~y1", "y2~~y2", "y3~~y3")], 0))
  s_b <- a_b %*% (c(par["fb~~fb.l2"],
                    par["x~~x.l2"] - slope^2 * var_w) * t(a_b)) +
    diag(c(par[c("y1~~y1.l2", "y2~~y2.l2", "y3~~y3.l2")], 0))
  e <- as.matrix(dat[c("y1", "y2", "y3", "x")]) -
    rep(c(par[c("y1~1.l2", "y2~1.l2", "y3~1.l2")], 0), each = n) -
    outer(par["x~z"] * dat$z, a_w[, 2]) -
    outer(par["fb~w.l2"] * dat$w, c(l_b, 0)) -
    outer(par["x~1.l2"] + slope * (dat$w - mean(w_j)), a_b[, 2])
  e_mean <- rowsum(e, dat$j) / size
  e_dev <- e - e_mean[dat$j, ]
  out <- -0.5 * sum((e_dev %*% solve(s_w)) * e_dev) -
    0.5 * (n - 90) * log(det(s_w)) - 0.5 * 4 * n * log(2 * pi)
  for (k in unique(size)) {
    idx <- which(size == k)
    v <- s_b + s_w / k
    out <- out - 0.5 * length(idx) * (log(det(v)) + 4 * log(k)) -
      0.5 * sum((e_mean[idx, ] %*% solve(v)) * e_mean[idx, ])
  }
  out
}
par <- coef(fit)
check(logl(par), logLik(fit), 1e-06)
h <- 1e-04
for (i in seq_along(par)) {
  step <- replace(0 * par, i, h)
  l <- c(logl(par - step), logl(par), logl(par + step))
  # the distance to the maximum, in standard errors
  curvature <- -(l[1] - 2 * l[2] + l[3]) / h^2
  stopifnot(curvature > 0,
            abs(l[3] - l[1]) / (2 * h) / sqrt(curvature) < 1e-02)
}
# the same results as for fixed.x = FALSE (but for the standard errors of the
# moments of x: w is fixed)
same_as_random_x <- function(fits) {
  par <- names(coef(fits[[1]]))
  check(coef(fits[[1]]), coef(fits[[2]])[par], 1e-03)
  par <- par[!grepl("^[wxz]~~[wxz]|^[wxz]~1", par)]
  if (fits[[1]]@Options$se != "none") {
    check(se_of(fits[[1]])[par] / se_of(fits[[2]])[par], rep(1, length(par)),
          2e-02)
  }
  check(fitMeasures(fits[[1]], "chisq"), fitMeasures(fits[[2]], "chisq"), 1e-02)
}
# the chi-square of one level: the other level is saturated
chisq_level <- function(fit, level) {
  utils::capture.output(
    out <- fitMeasures(fit, c("chisq", "df"), level = level)
  )
  out
}
same_as_random_x(fits)
for (measure in c("df", "baseline.df", "cfi")) {
  check(fitMeasures(fits[[1]], measure), fitMeasures(fits[[2]], measure), 1e-03)
}
for (level in 1:2) {
  check(chisq_level(fits[[1]], level), chisq_level(fits[[2]], level), 0.2)
}
stopifnot(!any(c("w~~w.l2", "z~~z") %in% names(coef(fit)))) # still fixed
# a covariate at level 1 only, robust standard errors and test
dat <- dat[dat$j <= 50, ]
compare_fixed_x <- function(model, ...) {
  fits <- lapply(c(TRUE, FALSE), function(fixed_x) {
    fit_2l(model, FALSE, fixed.x = fixed_x, ...)
  })
  same_as_random_x(fits)
  fits
}
fits <- compare_fixed_x(model_x("x + z", "w + x \n x ~ w"), estimator = "MLR")
index <- c("df", "chisq.scaling.factor")
check(fitMeasures(fits[[1]], index), fitMeasures(fits[[2]], index), 1e-03)
# multiple groups: x is a covariate at both levels in the second group
fit <- compare_fixed_x(paste("group: b \n", model_x("x \n x ~ z", "w + x"),
                             "group: a \n", model_x("x + z", "w + x")),
                       group = "g", se = "none")[[1]]
stopifnot(fitMeasures(fit, "df") == 17)
pt <- parTable(fit)
stopifnot(identical(pt$free[pt$lhs == "x" & pt$rhs == "x" & pt$op == "~~"] > 0,
                    c(TRUE, TRUE, FALSE, FALSE)))
# (robust statistics: the covariates of each group)
x_names <- Map(function(names, idx) sort(names[idx]), fit@Data@ov.names,
               fit@SampleStats@x.idx)
stopifnot(identical(unname(x_names), list(c("w", "z"), c("w", "x", "z"))))
# (x is not a covariate: a case is not removed if x is missing)
model <- model_x("x", "x \n x ~ w")
dat_na <- dat
dat_na$x[1:5] <- NA
fit <- suppressWarnings(sem(paste("group: a \n", model, "group: b \n", model),
                            dat_na, cluster = "j", group = "g", missing = "ml",
                            do.fit = FALSE))
stopifnot(lavInspect(fit, "ntotal") == nrow(dat))
# the chi-square of one level, if a variable comes after the covariates
fit <- suppressWarnings(sem(paste(model_x("z", "w"), "yb ~~ yb"), dat,
                            cluster = "j"))
ref <- fit_2l("level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ z \n level: 2
              y1 + y2 + y3 + yb ~ w \n y1 ~~ y2 + y3 + yb \n y2 ~~ y3 + yb
              y3 ~~ yb", FALSE, se = "none")
check(chisq_level(fit, 1L), fitMeasures(ref, c("chisq", "df")), 0.05)

## 67. transformed scores: covariates -----------------------------------------

# the transformation is conditional on the covariates: the scores are
# E(eta | x) + T (part of the scores that does not depend on x), for every way
# to write the model, and for the values of x that are observed
power <- function(x, p) { # of a symmetric matrix
  e <- eigen(x, symmetric = TRUE)
  e$vectors %*% (e$values^p * t(e$vectors))
}
items <- c("x1", "x2", "x3", "x7", "x8", "x9")
x <- c("x4", "ageyr")
lv <- c("f1", "f2")
ref_transform <- function(fit, data, method) {
  par <- parTable(fit)
  est <- function(lhs, op, rhs) {
    outer(lhs, rhs, Vectorize(function(a, b) {
      i <- which(par$op == op & ((par$lhs == a & par$rhs == b) |
                                   (op == "~~" & par$lhs == b & par$rhs == a)))
      if (length(i) == 0L) 0 else par$est[i]
    }))
  }
  loadings <- t(est(lv, "=~", items))
  slopes <- est(lv, "~", x)
  v_x <- est(x, "~~", x)
  m_x <- est(x, "~1", "")
  v_eta <- est(lv, "~~", lv) + slopes %*% v_x %*% t(slopes)
  m_y <- est(items, "~1", "") + loadings %*% slopes %*% m_x
  theta <- est(items, "~~", items)
  t(apply(data[c(items, x)], 1L, function(d) {
    y <- !is.na(d[items])
    o <- !is.na(d[x])
    # given the observed covariates
    b_x <- slopes %*% v_x[, o] %*% solve(v_x[o, o, drop = FALSE])
    dev_x <- (d[x] - m_x)[o]
    v <- v_eta - b_x %*% v_x[o, , drop = FALSE] %*% t(slopes)
    l <- loadings[y, ]
    sigma_inv <- solve(l %*% v %*% t(l) + theta[y, y])
    e <- (d[items] - m_y)[y] - l %*% b_x %*% dev_x
    fsc <- t(l) %*% sigma_inv
    fsc <- (if (method == "ML") solve(fsc %*% l) else v) %*% fsc
    v_s <- fsc %*% solve(sigma_inv) %*% t(fsc)
    root <- power(v, 0.5)
    trans <- if (method == "ML") {
      root %*% power(root %*% solve(v_s) %*% root, 0.5) %*% power(v, -0.5)
    } else {
      root %*% power(root %*% v_s %*% root, -0.5) %*% root
    }
    fsc <- trans %*% fsc
    c(slopes %*% m_x + b_x %*% dev_x + fsc %*% e,
      sqrt(diag(2 * v - fsc %*% l %*% v - t(fsc %*% l %*% v))))
  }))
}
m <- "f1 =~ x1 + x2 + x3 \n f2 =~ x7 + x8 + x9 \n f1 + f2 ~ x4 + ageyr
      x3 ~~ x9"
dat <- HS
dat$x1[1:30] <- dat$ageyr[c(1:5, 51:60)] <- dat$x4[21:50] <- NA
fits <- list(
  sem_fast(m, HS, meanstructure = TRUE),
  sem_fast(paste(m, "\n x4 ~~ x4"), HS, meanstructure = TRUE),
  sem_fast(m, HS, meanstructure = TRUE, conditional.x = TRUE),
  sem_fast(m, dat, missing = "ml", fixed.x = FALSE),
  sem_fast(paste(m, "\n x4 ~~ x4 + ageyr"), dat, missing = "ml",
           fixed.x = FALSE)
)
for (i in seq_along(fits)) {
  data <- if (i < 4) HS else dat
  for (method in c("EBM", "ML")) {
    ref <- ref_transform(fits[[i]], data[1:70, ], method)
    s <- lavPredict(fits[[i]], method = method, transform = TRUE,
                    se = "standard", fsm = TRUE)
    check(s[1:70, ], ref[, 1:2], 1e-06)
    se <- attr(s, "se")[[1]]
    check(se[rep_len(seq_len(nrow(se)), 70), ], ref[, 3:4], 1e-06)
    if (i > 3) next
    fsm <- attr(s, "fsm")[[1]]
    y <- as.matrix(HS[colnames(fsm)])
    check(t(t(s) - s[1, ]), t(fsm %*% (t(y) - y[1, ])), 1e-08)
  }
}
# the model-implied covariance matrix, also of the scores and the covariates
im <- lavInspect(fits[[2]], "cov.all")
fsm <- attr(lavPredict(fits[[2]], transform = TRUE, fsm = TRUE), "fsm")[[1]]
v <- im[colnames(fsm), colnames(fsm)]
check(fsm %*% v %*% t(fsm), im[lv, lv], 1e-08)
check(fsm %*% v[, x], im[lv, x], 1e-08)

# ordered data: the same scores if the variance of x4 is in the syntax
dat <- HS
dat[items] <- lapply(dat[items], function(x) {
  ordered(findInterval(x, quantile(x, c(0.3, 0.7))))
})
fits <- lapply(c(m, paste(m, "\n x4 ~~ x4 + ageyr")), function(m) {
  sem_fast(sub("x3 ~~ x9", "", m), dat, conditional.x = FALSE, fixed.x = FALSE)
})
for (method in c("EBM", "ML")) {
  s <- lapply(fits, lavPredict, method = method, transform = TRUE,
              se = "standard")
  check(s[[2]], s[[1]], 1e-05)
  check(attr(s[[2]], "se")[[1]], attr(s[[1]], "se")[[1]], 1e-05)
}

# two levels: the scores are a linear function of the data of the cluster. For
# a cluster of n cases (miss: TRUE for the missing values; a column for every
# variable), returns the coefficients (a), the joint covariance matrix of the
# observed values (v), and their covariances (c) with the latent variables of
# the first case (level = 1) or the cluster (level = 2), and the covariance
# matrix of these latent variables (v_lv)
cluster_map <- function(fit, level, n, miss, x_b = character(0L), ...) {
  est <- lavInspect(fit, "est")
  vars <- colnames(miss)
  id <- paste(rep(vars, each = n), seq_len(n))
  v <- matrix(0, length(id), length(id), dimnames = list(id, id))
  for (i in 1:2) {
    e <- est[[i]]
    v_eta <- solve(diag(nrow(e$psi)) - e$beta)
    v_eta <- v_eta %*% e$psi %*% t(v_eta)
    v_y <- e$lambda %*% v_eta %*% t(e$lambda) + e$theta
    ov <- rownames(e$lambda)
    all <- matrix(0, length(vars), length(vars), dimnames = list(vars, vars))
    all[ov, ov] <- v_y
    v <- v + all %x% (if (i == 1) diag(n) else matrix(1, n, n))
    if (i == level) {
      lv <- lavNames(fit, "lv", level = i)
      cov_lv <- matrix(0, length(vars), length(lv), dimnames = list(vars, lv))
      cov_lv[ov, ] <- (e$lambda %*% v_eta)[, match(lv, colnames(e$lambda))]
      cov_lv <- cov_lv %x% (if (i == 1) diag(n)[, 1] else rep(1, n))
      dimnames(v_eta) <- list(colnames(e$lambda), colnames(e$lambda))
      v_lv <- v_eta[lv, lv, drop = FALSE]
    }
  }
  # one cluster for every observed value (a single value of the between-only
  # variables), and one cluster with zeroes
  first <- !(rep(vars, each = n) %in% x_b) | rep(seq_len(n), length(vars)) == 1
  obs <- which(!as.vector(miss) & first)
  data <- do.call(rbind, lapply(c(0, obs), function(i) {
    y <- replace(as.numeric(miss) * NA, !miss, 0)
    y[id %in% id[i]] <- 1
    y <- matrix(y, n, length(vars), dimnames = list(NULL, vars))
    if (i > 0 && vars[(i - 1) %/% n + 1] %in% x_b) y[, (i - 1) %/% n + 1] <- 1
    data.frame(j = i, y)
  }))
  s <- lavPredict(fit, newdata = data, level = level, ...)
  rows <- if (level == 1) seq(1, nrow(s), n) else seq_len(nrow(s))
  a <- t(s[rows[-1], , drop = FALSE]) - s[rows[1], ]
  colnames(a) <- id[obs]
  list(a = a, v = v[obs, obs], c = cov_lv[obs, , drop = FALSE], v_lv = v_lv,
       var = rep(vars, each = n)[obs], id = id[obs],
       rows = rows, attr = attributes(s))
}
# (given parameters)
fit <- sem_fast("level: 1 \n fw =~ 1*y1 + 0.9*y2 + 1.1*y3 \n fw ~ 0.5*x + 0.3*z
                 fw ~~ 0.9*fw \n y1 ~~ 0.6*y1 \n y2 ~~ 0.7*y2 \n y3 ~~ 0.8*y3
                 x ~~ 1.4*x + 0.6*z \n z ~~ 1*z \n z ~ 4*1
                 level: 2 \n fb =~ 1*y1 + 1.1*y2 + 0.8*y3 \n fb ~ 0.4*w + 0.5*x
                 fb ~~ 0.4*fb \n y1 ~~ 0.1*y1 \n y2 ~~ 0.2*y2 \n y3 ~~ 0.1*y3
                 x ~~ 1*x + 0.5*w \n w ~~ 1*w \n x ~ 3*1 \n w ~ 5*1",
                dat_x, cluster = "j", missing = "ml", do.fit = FALSE)
vars <- c("y1", "y2", "y3", "z", "x", "w")
miss <- matrix(FALSE, 3, 6, dimnames = list(NULL, vars))
miss[1, "x"] <- miss[2, "y1"] <- TRUE
for (level in 1:2) {
  for (method in c("EBM", "ML")) {
    map <- cluster_map(fit, level, 3, miss, x_b = "w", method = method,
                       transform = TRUE, se = "standard", rel = TRUE)
    v_s <- map$a %*% map$v %*% t(map$a)
    cov_s <- map$a %*% map$c
    check(v_s, map$v_lv, 1e-08)
    is_x <- map$var %in% c("z", "x", "w")
    check((map$a %*% map$v)[, is_x], t(map$c)[, is_x], 1e-08)
    check(map$attr$se[[1]][1, ], sqrt(2 * map$v_lv - 2 * cov_s), 1e-08)
    check(map$attr$rel[[1]][1, ], (cov_s / map$v_lv)^2, 1e-08)
  }
}

## 68. two levels, conditional.x = TRUE: lavInspect() -------------------------

# (with the data of section 59) x is part of both levels: the covariates of the
# model matrices are z (level 1), and w (level 2, first group) or v (second)
m <- c(model_x("z + x", "w + x"), model_x("x + z", "x + v"))
dat <- dat_x
fits <- list(
  fit_2l(m[1], TRUE, se = "none", test = "none"),
  fit_2l(paste("group: b \n", m[1], "group: a \n", m[2]), TRUE, se = "none",
         test = "none", group = "g")
)
vars <- list(c("y1", "y2", "y3", "x", "z", "w"),
             c("y1", "y2", "y3", "x", "z", "v"))
for (fit in fits) {
  groups <- unlist(lavInspect(fit, "group.label"))
  inspect <- function(what) {
    lavInspect(fit, what, drop_list_single_group = FALSE)
  }
  est <- inspect("est")
  data <- inspect("data")
  delta <- inspect("delta")
  for (g in seq_along(data)) {
    rows <- if (length(groups) == 0L) rep(TRUE, n) else dat_x$g == groups[g]
    stopifnot(setequal(colnames(data[[g]]), vars[[g]]))
    check(data[[g]][, vars[[g]]], as.matrix(dat_x[rows, vars[[g]]]), 1e-12)
    for (level in 1:2) {
      b <- (g - 1) * 2 + level
      e <- est[[b]]
      x <- vars[[g]][4 + level]
      dep <- c("y1", "y2", "y3", "x")
      lv <- c("fw", "fb")[level]
      # the moments given z (or w, v)
      a <- solve(diag(2) - e$beta[c(lv, "x"), c(lv, "x")])
      v_eta <- a %*% e$psi[c(lv, "x"), c(lv, "x")] %*% t(a)
      l <- rbind(cbind(e$lambda[dep[1:3], lv], 0), c(0, 1))
      v_y <- l %*% v_eta %*% t(l) + e$theta[dep, dep]
      # (the residual variance of x is part of psi)
      e$theta["x", "x"] <- e$psi["x", "x"]
      check(inspect("theta")[[b]][dep, dep], e$theta[dep, dep], 1e-12)
      e$theta["x", "x"] <- 0
      check(inspect("cov.ov")[[b]][dep, dep], v_y, 1e-10)
      # ("cov.all" contains the variance due to z (or w, v))
      slopes <- a %*% e$gamma[c(lv, "x"), x]
      check(inspect("cov.all")[[b]][dep, dep],
            v_y + l %*% slopes %*% e$cov.x[x, x] %*% t(l %*% slopes), 1e-10)
      mean_lv <- a %*% e$alpha[c(lv, "x"), 1] + slopes %*% e$mean.x[x, 1]
      check(inspect("mean.lv")[[b]][lv], mean_lv[1], 1e-10)
      # the derivatives of the slopes, with respect to the effect of z (or w, v)
      # on the factor
      name <- paste0(lv, "~", x)
      suffix <- paste0(if (g == 2) ".g2", if (level == 2) ".l2")
      d <- delta[[g]][paste0(dep, "~", x), paste0(name, suffix)]
      check(d, c(e$lambda[dep[1:3], lv], 0), 1e-10)
    }
  }
}

## 69. two levels, ML scores: missing covariates ------------------------------

# as for single-level models (see section 64): the latent variables of the case
# (or the cluster) itself are constants, and if one of its covariates is
# missing, the relation of this covariate with these latent variables is not
# used. Everything else is random: generalized least squares, for the whole
# cluster (given parameters; x is part of both levels)
dat <- dat_x
dat$y4 <- dat$y1 + dat$x
dat$x[1:30] <- dat$w[dat$j == 9] <- NA
fit <- sem_fast("level: 1 \n fw =~ 1*y1 + 0.9*y2 + 1.1*y3 \n fw ~ 0.8*x + 0.3*z
                 fw ~~ 0.9*fw \n y4 ~ 0.7*fw + 0.6*x \n y1 ~~ 0.6*y1
                 y2 ~~ 0.7*y2 \n y3 ~~ 0.8*y3 \n y4 ~~ 0.5*y4
                 x ~~ 1.4*x + 0.6*z \n z ~~ 1*z \n z ~ 4*1
                 level: 2 \n fb =~ 1*y1 + 1.1*y2 + 0.8*y3 \n fb ~ 0.5*w + 0.4*x
                 fb ~~ 0.4*fb \n y4 ~ 0.9*fb + 0.4*w \n y1 ~~ 0.1*y1
                 y2 ~~ 0.2*y2 \n y3 ~~ 0.1*y3 \n y4 ~~ 0.2*y4
                 x ~~ 1*x + 0.5*w \n w ~~ 1.2*w \n x ~ 3*1 \n w ~ 5*1",
                dat, cluster = "j", missing = "ml", do.fit = FALSE)
vars <- c("y1", "y2", "y3", "y4", "x", "z", "w")
loadings <- list(c(1, 0.9, 1.1, 0.7), c(1, 1.1, 0.8, 0.9))
# the direct effect on y4 of the missing covariate, times its covariance with
# the latent variable given the other covariate
extra <- c(0.6 * 0.8 * (1.4 - 0.6^2), 0.4 * 0.5 * (1.2 - 0.5^2))
none <- matrix(FALSE, 3, 7, dimnames = list(NULL, vars))
own <- replace(none, cbind(c(1, 1, 2), c(5, 2, 5)), TRUE) # x, y2, x of case 2
other <- replace(none, cbind(c(2, 3), c(5, 5)), TRUE)
no_w <- replace(own, cbind(1:3, 7), TRUE)
for (level in 1:2) {
  for (miss in list(none, own, other, no_w)) {
    map <- cluster_map(fit, level, 3, miss, x_b = "w", method = "ML",
                       se = "standard", rel = TRUE, mdist = TRUE)
    # without the relation of the missing covariate with the latent variable
    v <- map$v
    cov_lv <- map$c
    if (level == 1 && miss[1, "x"] || level == 2 && miss[1, "w"]) {
      l <- loadings[[level]][match(map$var, vars)]
      l[is.na(l)] <- 0
      if (level == 1) l[!grepl(" 1$", map$id)] <- 0
      y4 <- l * (map$var == "y4") / loadings[[level]][4]
      v <- v - extra[level] * (l %*% t(y4) + y4 %*% t(l))
      cov_lv <- cov_lv - extra[level] * y4
    }
    # the regression of y on the latent variable and the observed covariates
    y <- grepl("y", map$var)
    v_x <- rbind(c(map$v_lv, cov_lv[!y]), cbind(cov_lv[!y], v[!y, !y]))
    b <- cbind(cov_lv[y], v[y, !y]) %*% solve(v_x)
    w_y <- solve(v[y, y] - b %*% v_x %*% t(b))
    a <- numeric(length(y))
    a[y] <- t(b[, 1]) %*% w_y / drop(t(b[, 1]) %*% w_y %*% b[, 1])
    a[!y] <- -a[y] %*% b[, -1]
    check(map$a, t(a), 1e-10)
    # the (true) moments of these scores
    v_s <- drop(a %*% map$v %*% a)
    cov_s <- sum(a * map$c)
    check(map$attr$se[[1]][1, ], sqrt(v_s - 2 * cov_s + map$v_lv), 1e-08)
    check(map$attr$rel[[1]][1, ], cov_s^2 / v_s / map$v_lv, 1e-08)
    d2 <- map$attr$mdist[[1]][map$rows[1:2]] # (the scores differ by a[1])
    check(abs(diff(sqrt(d2))) * sqrt(v_s), abs(a[1]), 1e-08)
  }
}

## 70. assemble = TRUE: groups that were not selected, deleted cases ----------

# one row per row of the data: the scores (or predictions) are those of the
# separate analyses of the groups, in the rows of the cases of the group; the
# rows of the other groups and of the deleted cases are NA
local({
  d <- HolzingerSwineford1939
  d$g <- rep(c("a", "b", "c"), length.out = nrow(d))
  d$z <- d$ageyr
  d$z[20:31] <- NA
  d$x1[1:9] <- NA
  # (the last rows belong to a group that is not selected)
  d <- rbind(d[d$g != "b", ], d[d$g == "b", ])
  fit_group <- function(k, ...) {
    suppressWarnings(sem("f =~ x1 + x2 + x3 \n f ~ z", d[d$g %in% k, ], ...))
  }
  y <- c("x1", "x2")
  for (labels in list(c("a", "c"), c("c", "a"), c("b", "c"),
                      c("c", "a", "b"))) {
    for (missing in c("listwise", "ml")) {
      used <- d$g %in% labels & !is.na(d$z) &
        (missing == "ml" | !is.na(d$x1))
      scores <- rep(NA_real_, nrow(d))
      pred <- matrix(NA_real_, nrow(d), 2)
      for (k in labels) {
        one <- fit_group(k, missing = missing, meanstructure = TRUE)
        scores[used & d$g == k] <- lavPredict(one)
        if (missing == "listwise") {
          pred[used & d$g == k, ] <-
            lavPredictY(one, ynames = y, xnames = c("x3", "z"))
        }
      }
      fit <- suppressWarnings(sem("f =~ x1 + x2 + x3 \n f ~ z", d,
                                  group = "g", group.label = labels,
                                  missing = missing))
      out <- lavPredict(fit, assemble = TRUE)
      check(out$f, scores, 1e-04)
      stopifnot(identical(out$g, ifelse(used, d$g, NA)))
      if (missing == "listwise") {
        out <- lavPredictY(fit, ynames = y, xnames = c("x3", "z"))
        check(as.matrix(out[y]), pred, 1e-04)
        # newdata: the rows of newdata, with all the labels
        rows <- which(used | !d$g %in% labels)
        rows <- rows[order(d$x5[rows])]
        out <- lavPredict(fit, newdata = d[rows, ], assemble = TRUE)
        check(out$f, scores[rows], 1e-04)
        stopifnot(identical(out$g, d$g[rows]))
        out <- lavPredictY(fit, newdata = d[rows, ], ynames = y,
                           xnames = c("x3", "z"))
        check(as.matrix(out[y]), pred[rows, ], 1e-04)
      }
    }
  }
})

## 71. mdist, type = "yhat" and "resid": two levels ---------------------------

# the distances of the within level, from the joint distribution of all the data
# of a cluster: the expected within components of a case are a linear function
# of these data. 'dat' is sorted by cluster; vw, vb: the variables of each level
mdist_2l <- function(fit, dat, type, method) {
  implied <- lavInspect(fit, "implied")
  cov_w <- implied$within$cov
  cov_b <- implied$cluster$cov
  vw <- rownames(cov_w)
  only_b <- setdiff(rownames(cov_b), vw)
  both <- setdiff(rownames(cov_b), only_b)
  p <- length(vw)
  est <- lavInspect(fit, "est")$within
  lambda <- est$lambda[vw, , drop = FALSE]
  a <- if (method == "ML") {
    w <- solve(est$theta[vw, vw])
    solve(t(lambda) %*% w %*% lambda, t(lambda) %*% w)
  } else {
    lavInspect(fit, "cov.lv")$within %*% t(lambda) %*% solve(cov_w)
  }
  a <- if (type == "yhat") {
    lambda %*% a
  } else {
    t(qr.Q(qr(lambda), complete = TRUE)[, -seq_len(ncol(lambda))])
  }
  between <- 0 * cov_w
  between[both, both] <- cov_b[both, both]
  cov_wb <- matrix(0, p, length(only_b), dimnames = list(vw, only_b))
  cov_wb[both, ] <- cov_b[both, only_b]
  mu <- implied$within$mean[vw]
  mu[both] <- mu[both] + implied$cluster$mean[both]
  unlist(lapply(split(dat, dat$cluster), function(d) {
    n <- nrow(d)
    y <- c(t(as.matrix(d[vw])) - mu,
           unlist(d[1, only_b]) - implied$cluster$mean[only_b])
    one <- matrix(1, n, n)
    k_wb <- kronecker(one[, 1, drop = FALSE], cov_wb)
    v <- rbind(cbind(kronecker(diag(n), cov_w) + kronecker(one, between), k_wb),
               cbind(t(k_wb), cov_b[only_b, only_b]))
    k <- cbind(kronecker(diag(n), cov_w), 0 * k_wb)
    ok <- !is.na(y)
    b <- k[, ok] %*% solve(v[ok, ok])
    sapply(seq_len(n), function(i) {
      rows <- (i - 1) * p + seq_len(p)
      e <- eigen(a %*% b[rows, ] %*% t(k[rows, ok]) %*% t(a), symmetric = TRUE)
      keep <- e$values > 1e-09 * e$values[1]
      z <- crossprod(e$vectors[, keep, drop = FALSE], a %*% b[rows, ] %*% y[ok])
      sum(z^2 / e$values[keep])
    })
  }))
}
local({
  dat <- Demo.twolevel[Demo.twolevel$cluster <= 30, ]
  dat <- dat[-c(2, 5, 6, 40, 41, 90), ] # clusters of different sizes
  miss <- dat
  set.seed(3)
  for (v in paste0("y", 1:6)) miss[sample(nrow(miss), 25), v] <- NA
  sem_2l <- function(...) {
    suppressWarnings(sem(..., cluster = "cluster", se = "none", test = "none",
                         baseline = FALSE))
  }
  dist <- function(fit, ...) {
    unlist(attr(lavPredict(fit, mdist = TRUE, ...), "mdist"))
  }
  models <- c(
    "level: 1 \n fw =~ y1 + y2 + y3 \n gw =~ y4 + y5 + y6 \n gw ~ fw \n
     level: 2 \n fb =~ y1 + y2 + y3 + y4 + y5 + y6",
    # a variable of the between level only
    "level: 1 \n fw =~ y1 + y2 + y3 \n
     level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1"
  )
  for (model in models) {
    for (missing in c("listwise", "ml")) {
      d <- if (missing == "ml") miss else dat
      fit <- sem_2l(model, d, missing = missing, fixed.x = FALSE)
      for (type in c("yhat", "resid")) {
        for (method in c("EBM", "ML")) {
          check(dist(fit, type = type, method = method),
                mdist_2l(fit, d, type, method), 1e-07)
        }
      }
    }
  }
  # covariates of both levels: the same model with conditional.x = TRUE
  model <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 \n y2 ~ x2 \n
            level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1"
  fits <- lapply(c(FALSE, TRUE), function(cond) {
    sem_2l(model, dat, conditional.x = cond)
  })
  for (type in c("yhat", "resid")) {
    check(dist(fits[[2]], type = type), dist(fits[[1]], type = type), 1e-03)
  }
})
