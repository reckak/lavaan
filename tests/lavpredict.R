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
