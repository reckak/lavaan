# tests for lavResiduals(): the results are compared with an independent
# computation, and must not depend on the units of the variables
library(lavaan)

near <- function(x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)),
            all(is.finite(y)), all(abs(x - y) < tol))
}

HS <- HolzingerSwineford1939
HS$age <- HS$ageyr + HS$agemo / 12
v <- paste0("x", 1:6)
model <- "v =~ x1 + x2 + x3 \n t =~ x4 + x5 + x6"
covariates <- paste(model, "\n v ~ age + sex \n t ~ v")

# the same data in other units, from 1e-4 to 1e4
units <- list(small = 1e-4, large = 1e4, mixed = c(0.1, 1, 10, 0.1, 1, 10, 100),
              mixed4 = c(1e4, 1e-4, 1, 100, 0.01, 1e4, 1e-4),
              mixed24 = c(1 / 24, 1, 24))
in_units <- function(data, vars, factors) {
  factors <- rep(factors, length.out = length(vars))
  for (i in seq_along(vars)) data[[vars[i]]] <- data[[vars[i]]] * factors[i]
  data
}
# (the messages about badly scaled variables)
quiet <- function(expr) suppressWarnings(suppressMessages(expr))

## SRMR and correlation residuals in small units (N138) ---------------------

fit <- cfa(model, HS)
r <- lavInspect(fit, "sampstat")$cov
s <- fitted(fit)$cov
low <- lower.tri(r, diag = TRUE)
bentler <- (r - s) / tcrossprod(sqrt(diag(r)))
bollen <- cov2cor(r) - cov2cor(s)
for (factors in c(1, units)) {
  fit <- quiet(cfa(model, in_units(HS, v, factors)))
  near(residuals(fit, type = "cor.bentler")$cov, bentler, 1e-4)
  near(residuals(fit, type = "cor.bollen")$cov, bollen, 1e-4)
  near(fitMeasures(fit, c("srmr", "crmr")),
       sqrt(c(sum(bentler[low]^2) / 21, sum(bollen[low]^2) / 15)), 1e-4)
}
# the RMR, its standard error, and the table of the residuals
summary_raw <- function(fit) {
  as.matrix(lavResiduals(fit, type = "raw")$summary)[, "cov"]
}
raw <- summary_raw(cfa(model, HS))
small <- quiet(cfa(model, in_units(HS, v, 1e-4)))
near(summary_raw(small)[c("rmr.se", "urmr.se")] * 1e8,
     raw[c("rmr.se", "urmr.se")], 1e-4)
near(summary_raw(small)["rmr.exactfit.z"], raw["rmr.exactfit.z"], 1e-3)
tab <- lavResiduals(small, type = "raw", output = "table")
tab1 <- lavResiduals(cfa(model, HS), type = "raw", output = "table")
stopifnot(nrow(tab) == nrow(tab1), setequal(tab$name, tab1$name))
near(tab$z[match(tab1$name, tab$name)], tab1$z, 0.002)
largest <- function(fit) {
  text <- attr(summary(fit, residuals = list(type = "raw"))$residuals, "text")
  text$largest[[1]]
}
near(largest(small)$z, largest(cfa(model, HS))$z, 0.002)

## the z values (N139, N165) ------------------------------------------------

# an own computation: r = Q (s - sigma), with Q = I - D (D' W D)^-1 D' W
pairs <- function(p) which(lower.tri(diag(p), diag = TRUE), arr.ind = TRUE)
gamma_nt <- function(S) {
  i <- pairs(nrow(S))
  S[i[, 1], i[, 1]] * S[i[, 2], i[, 2]] + S[i[, 1], i[, 2]] * S[i[, 2], i[, 1]]
}
gamma_adf <- function(Y) {
  Y <- scale(as.matrix(Y), scale = FALSE)
  i <- pairs(ncol(Y))
  cov(Y[, i[, 1]] * Y[, i[, 2]]) * (nrow(Y) - 1) / nrow(Y)
}
bdiag <- function(a, b) {
  rbind(cbind(a, matrix(0, nrow(a), ncol(b))),
        cbind(matrix(0, nrow(b), ncol(a)), b))
}
as_list <- function(x) if (is.list(x) && is.null(x$cov)) x else list(x)
own_z <- function(fit, data, adf = FALSE) {
  observed <- as_list(lavInspect(fit, "sampstat"))
  implied <- as_list(fitted(fit))
  D <- lavInspect(fit, "delta")
  D <- if (is.list(D)) do.call(rbind, lapply(D, unclass)) else unclass(D)
  # one column for each label
  D <- sapply(unique(colnames(D)), function(x) {
    rowSums(D[, colnames(D) == x, drop = FALSE])
  })
  n <- sapply(data, nrow)
  W <- Reduce(bdiag, Map(function(x, n) {
    n * solve(gamma_nt(x$cov), tol = 0)
  }, implied, n))
  G <- Reduce(bdiag, Map(function(x, y, n) {
    (if (adf) gamma_adf(y) else gamma_nt(x$cov)) / n
  }, observed, data, n))
  # (the units of the parameters are very different)
  u <- 1 / sqrt(colSums(D * (W %*% D)))
  D <- t(t(D) * u)
  Q <- diag(nrow(D)) - D %*% solve(t(D) %*% W %*% D, t(D) %*% W)
  res <- unlist(Map(function(x, y) {
    (x$cov - y$cov)[lower.tri(x$cov, diag = TRUE)]
  }, observed, implied))
  # a variance that is reproduced exactly: zero (instead of 0 / 0)
  variance <- diag(Q %*% G %*% t(Q))
  ifelse(variance < 1e-10 * diag(G), 0, res / sqrt(abs(variance)))
}
z_values <- function(fit) {
  out <- lavResiduals(fit, type = "raw")
  if (!is.null(out$cov.z)) out <- list(out)
  unlist(lapply(out, function(x) x$cov.z[lower.tri(x$cov.z, diag = TRUE)]))
}
for (factors in c(1, units)) {
  d <- in_units(HS, v, factors)
  fit <- quiet(cfa(model, d))
  near(z_values(fit), own_z(fit, list(d)), 0.002)
  fit <- quiet(cfa(model, d, estimator = "MLM"))
  near(z_values(fit), own_z(fit, list(d[v]), adf = TRUE), 0.002)
}
# two groups with equal loadings (covariances only)
for (factors in units[c("large", "mixed")]) {
  d <- in_units(HS, v, factors)
  fit <- quiet(cfa(model, d, group = "school", group.equal = "loadings",
                   meanstructure = FALSE))
  groups <- lapply(lavInspect(fit, "group.label"), function(g) {
    d[d$school == g, v]
  })
  near(z_values(fit), own_z(fit, groups), 0.002)
}
# a parameter that is not identified does not change the residuals
free <- "v =~ NA*x1 + x2 + x3 \n t =~ x4 + x5 + x6"
for (factors in units[c("large", "mixed")]) {
  d <- in_units(HS, v, factors)
  near(z_values(quiet(cfa(free, d))), z_values(quiet(cfa(model, d))), 0.005)
}

# all the types of residuals, for other estimators and data
all_z <- function(fit) {
  out <- lapply(c("raw", "cor.bollen", "cor.bentler"), function(type) {
    out <- lavResiduals(fit, type = type)
    # one block, or a list of blocks
    if (!is.null(out$type)) out <- list(out)
    lapply(out, function(x) x[grepl("[.]z$", names(x))])
  })
  other <- lapply(c("normalized", "standardized"), function(type) {
    out <- residuals(fit, type = type)
    if (!is.null(out$type)) out <- list(out)
    lapply(out, function(x) x[names(x) != "type"])
  })
  unlist(c(out, other))
}
same_z <- function(model, data, vars, which = names(units)[1:4], ...,
                   tol = 0.01) {
  z <- all_z(sem(model, data, ...))
  for (factors in units[which]) {
    z2 <- all_z(quiet(sem(model, in_units(data, vars, factors), ...)))
    # (not available: the moments of the covariates)
    stopifnot(identical(is.na(z), is.na(z2)))
    near(z2[!is.na(z)], z[!is.na(z)], tol)
  }
}
miss <- HS
miss$x1[1:40] <- NA
miss$x5[30:60] <- NA
same_z(model, HS, v, meanstructure = TRUE)
same_z(model, HS, v, estimator = "MLR")
same_z(model, miss, v, missing = "ml")
same_z(model, HS, v, estimator = "GLS")
same_z(model, HS, v, estimator = "WLS")
same_z(covariates, HS, c(v, "age"), meanstructure = TRUE)
same_z(covariates, HS, c(v, "age"), conditional.x = TRUE)
same_z(model, HS, v, group = "school", group.equal = "loadings")
# two levels, and thresholds (the estimates are only the same in similar units;
# with many observations, z depends on small differences of the estimates)
vars <- c("y1", "y2", "y3", "x1", "x2", "w1")
two <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 + x2
        level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1"
same_z(two, Demo.twolevel, vars, "mixed", cluster = "cluster", tol = 0.05)
cats <- HS
for (x in c("x2", "x4")) {
  cats[[x]] <- findInterval(HS[[x]], quantile(HS[[x]], c(0.3, 0.7)))
}
same_z(model, cats, c("x1", "x3", "x5", "x6"), "mixed",
       ordered = c("x2", "x4"), estimator = "WLSMV")

## missing = "two.stage" and "robust.two.stage" (N155) ----------------------

model4 <- "f =~ x1 + x2 + x3 + x4"
d <- HS[paste0("x", 1:4)]
d$x1[1:60] <- NA
d$x4[40:120] <- NA
low <- lower.tri(diag(4), diag = TRUE)
# the log-likelihood of every row, as a function of the means and vech(cov)
row_loglik <- function(par) {
  S <- matrix(0, 4, 4)
  S[low] <- par[-(1:4)]
  S <- S + t(S) - diag(diag(S))
  apply(as.matrix(d), 1, function(y) {
    o <- !is.na(y)
    e <- y[o] - par[1:4][o]
    -0.5 * (c(determinant(S[o, o, drop = FALSE])$modulus) +
              sum(e * solve(S[o, o, drop = FALSE], e)))
  })
}
for (missing in c("two.stage", "robust.two.stage")) {
  fit <- cfa(model4, d, missing = missing)
  h1 <- lavInspect(fit, "sampstat")
  par <- c(h1$mean, h1$cov[low])
  # the covariance matrix of the estimates of stage 1
  A <- solve(-numDeriv::hessian(function(x) sum(row_loglik(x)), par))
  if (missing == "robust.two.stage") {
    A <- A %*% crossprod(numDeriv::jacobian(row_loglik, par)) %*% A
  }
  # stage 2: the discrepancy function of ML, as with complete data
  W <- solve(gamma_nt(h1$cov))
  D <- unclass(lavInspect(fit, "delta"))[-(1:4), ]
  D <- D[, colSums(abs(D)) > 0]
  Q <- diag(10) - D %*% solve(t(D) %*% W %*% D, t(D) %*% W)
  se <- sqrt(diag(Q %*% A[-(1:4), -(1:4)] %*% t(Q)))
  out <- lavResiduals(fit, type = "raw", se = TRUE)
  near(out$cov.se[low], se, 1e-4)
  near(out$cov.z[low], (h1$cov - fitted(fit)$cov)[low] / se, 0.005)
}
# the other types of residuals, covariates, groups, and auxiliary variables
d <- HS
d$x1[1:60] <- NA
d$x4[40:120] <- NA
for (condx in c(FALSE, TRUE)) {
  z <- all_z(sem(paste(model4, "\n f ~ age"), d, missing = "two.stage",
                 conditional.x = condx))
  stopifnot(any(abs(z) > 0.1, na.rm = TRUE), !any(is.infinite(z)))
}
z <- all_z(cfa(model4, d, missing = "two.stage", group = "school"))
stopifnot(all(is.finite(z)))
z <- all_z(cfa(model4, d, missing = "two.stage", aux = c("x5", "x6")))
stopifnot(all(is.finite(z)))
