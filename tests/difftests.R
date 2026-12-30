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
