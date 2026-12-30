# tests for the U and Gamma matrices, the FMG tests and the difference tests
# of lavTestLRT(): the results are compared with an independent computation, or
# with the same model written in another way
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

HS <- HolzingerSwineford1939

## lavInspect() without a test or standard errors (N124) --------------------

model <- "f =~ x1 + a*x2 + b*x3 + x4 \n d := a * b"
none <- cfa(model, HS, test = "none")
none2 <- cfa(model, HS, test = "none", se = "none")
start <- cfa(model, HS, do.fit = FALSE)
# U = V - V D (D'V D)^-1 D'V, with the Gamma matrix of the raw data
Y <- as.matrix(HS[, paste0("x", 1:4)])
Yc <- sweep(Y, 2, colMeans(Y))
idx <- which(lower.tri(diag(4), diag = TRUE), arr.ind = TRUE)
Z <- Yc[, idx[, 1]] * Yc[, idx[, 2]]
Gamma <- crossprod(sweep(Z, 2, colMeans(Z))) / nrow(Z)
for (fit in list(none, none2, start)) {
  Sinv <- solve(fitted(fit)$cov)
  V <- 0.25 * Sinv[idx[, 1], idx[, 1]] * Sinv[idx[, 2], idx[, 2]] +
    0.25 * Sinv[idx[, 1], idx[, 2]] * Sinv[idx[, 2], idx[, 1]]
  w <- ifelse(idx[, 1] == idx[, 2], 1, 2)
  V <- V * tcrossprod(w)
  # the elements of V for the unique elements of the covariance matrix
  D <- unclass(lavInspect(fit, "delta"))
  U <- V - V %*% D %*% solve(t(D) %*% V %*% D) %*% t(D) %*% V
  near(lavInspect(fit, "UfromUGamma"), U, 1e-6)
  near(lavInspect(fit, "UGamma"), U %*% Gamma, 1e-5)
}
# no degrees of freedom
fit <- cfa("f =~ x1 + x2 + x3", HS, test = "none")
near(lavInspect(fit, "ugamma"), rep(0, 36), 1e-8)
# the standard errors are missing, and a vcov matrix does not exist
stopifnot(is.na(lavInspect(none2, "std.se")$lambda[2, 1]))
for (fit in list(none2, start)) {
  for (what in c("vcov", "vcov.std.all", "vcov.std.lv", "vcov.def",
                 "vcov.def.std.all", "vcov.def.joint")) {
    fails(lavInspect(fit, what), "vcov not available")
  }
}
stopifnot(identical(dim(lavTech(none2, "vcov")), c(0L, 0L)))

## FMG tests: the p value of a weighted sum of chi-squares (N128) -----------

wchisq <- lavaan:::lav_test_fmg_wchisq
# two weights: the angle and the length of a bivariate normal vector
two <- function(q, l) {
  angle <- (seq_len(5000) - 0.5) * pi / 5000
  mean(exp(-0.5 * q / (l[1] * cos(angle)^2 + l[2] * sin(angle)^2)))
}
# pairs of equal weights: a mixture of exponential distributions
pairs <- function(q, l) {
  sum(sapply(seq_along(l), function(j) {
    prod(l[j] / (l[j] - l[-j])) * exp(-0.5 * q / l[j])
  }))
}
# many weights: a mixture of chi-square distributions (Ruben, 1962)
ruben <- function(q, l, nterms = 800) {
  b <- min(l)
  r <- 1 - b / l
  g <- sapply(seq_len(nterms), function(k) 0.5 * sum(r^k))
  a <- c(prod(sqrt(b / l)), numeric(nterms))
  for (k in seq_len(nterms)) {
    a[k + 1L] <- sum(g[seq_len(k)] * a[k:1]) / k
  }
  stopifnot(abs(sum(a) - 1) < 1e-10)
  sum(a * pchisq(q / b, length(l) + 2 * (0:nterms), lower.tail = FALSE))
}
# the values, and (far in the tail) the ratios
same_p <- function(x, y) {
  near(x, y, 1e-9)
  if (y > 1e-250) near(x / y, 1, 1e-6)
}
set.seed(1)
ratio <- c(0, 1e-6, 0.01, 0.2, 0.9, 1.1, 2, 5, 20, 100)
for (r in c(1, 1 - 1e-12, 1 - 1e-6, 0.99, 0.5, 0.1, 0.01)) {
  for (l in list(c(1, r), 1e5 * c(r, 1), 1e-5 * c(1, r))) {
    for (q in sum(l) * ratio) same_p(wchisq(q, l), two(q, l))
  }
}
for (l in list(c(1, 0.5), c(0.2, 0.5, 1.5), c(0.3, 0.6, 1, 1.5, 2.5))) {
  for (q in 2 * sum(l) * ratio) same_p(wchisq(q, rep(l, 2)), pairs(q, l))
}
for (m in c(3, 7, 20, 50)) {
  for (l in list(runif(m, 0.2, 2), 1 + 1e-4 * rnorm(m))) {
    for (q in sum(l) * c(0.01, 0.5, 1, 1.5, 3)) {
      near(wchisq(q, l), ruben(q, l), 1e-9)
    }
  }
}
# one weight, equal weights, tiny weights, weights of zero
near(wchisq(3, 2), pchisq(1.5, 1, lower.tail = FALSE), 1e-12)
for (m in 1:50) {
  same_p(wchisq(60, rep(1.2, m)), pchisq(50, m, lower.tail = FALSE))
  same_p(wchisq(60, c(rep(1.2, m), 1e-9, 0)), pchisq(50, m, lower.tail = FALSE))
}
# negative weights: an F distribution, and the opposite sign
for (r in c(1e-3, 0.2, 1, 7)) {
  l <- c(rep(r, 4), rep(-1, 7))
  near(wchisq(0, l), pf(7 / 4 / r, 4, 7, lower.tail = FALSE), 1e-9)
  near(wchisq(0.8, l) + wchisq(-0.8, -l), 1, 1e-9)
}
stopifnot(wchisq(-1, c(1, 2)) == 1, wchisq(0, c(0, 0)) == 0,
          wchisq(1, c(-1, -2)) == 0, is.na(wchisq(NA, 1:2)))

# two degrees of freedom: these fits used to stop
for (seed in 1:12) {
  set.seed(seed)
  f <- rnorm(200)
  d <- as.data.frame(sapply(c(y1 = 1, y2 = 0.8, y3 = 0.9, y4 = 0.7),
                            function(l) l * f + rnorm(200)))
  fit <- cfa("f =~ y1 + y2 + y3 + y4", d, test = c("peba4", "all", "pall"))
  l <- Re(eigen(lavInspect(fit, "ugamma"))$values)[1:2]
  stat <- fit@test$standard$stat
  near(fit@test$all$pvalue, two(stat, l), 1e-8)
  near(fit@test$pall$pvalue, two(stat, (l + mean(l)) / 2), 1e-8)
  near(fit@test$peba4$pvalue, two(stat, (l + mean(l)) / 2), 1e-8)
}
