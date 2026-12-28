# N120: optim_method = "newton", three ordered items with residual covariances:
# if the answers are extremely improbable, the simulated probability is zero,
# and the case is left to BFGS, which returns a wrong score without a warning.
# (The official version does not have this method.)

items <- paste0("y", 1:6)
cuts <- c(-Inf, -1.5, -0.5, 0.5, 1.5, Inf)
theta <- 1 - 0.996^2
set.seed(1)
d <- as.data.frame(matrix(rep(1:5, 120), 100, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
half <- format(theta / 2, digits = 15)
model <- c(paste0("f =~ ", paste0("0.996*", items, collapse = " + ")),
           "f ~~ 1*f", paste0("y1 ~~ ", half, "*y2 + ", half, "*y3"),
           paste0("y2 ~~ ", half, "*y3"),
           paste0(items, " | -1.5*t1 + -0.5*t2 + 0.5*t3 + 1.5*t4"))
fit <- quiet(cfa(model, d, ordered = TRUE, do.fit = FALSE))

# the residual covariances are the same as a second factor u for y1, y2 and y3
log_interval <- function(a, b) {
  flip <- a > 0
  up <- pnorm(ifelse(flip, -a, b), log.p = TRUE)
  up + log1p(-exp(pnorm(ifelse(flip, -b, a), log.p = TRUE) - up))
}
posterior <- function(f, y) {
  item <- function(j, u, s) {
    log_interval((cuts[y[j]] - 0.996 * f - u) / s,
                 (cuts[y[j] + 1] - 0.996 * f - u) / s)
  }
  u <- seq(-60, 60, by = 0.002)
  s <- sqrt(theta / 2)
  g <- dnorm(u, log = TRUE) + item(1, s * u, s) + item(2, s * u, s) +
    item(3, s * u, s)
  f^2 / 2 - max(g) - log(sum(exp(g - max(g)))) -
    sum(vapply(4:6, item, 0, u = 0, s = sqrt(theta)))
}
y <- c(5, 5, 1, 5, 5, 5)
expected <- optimize(posterior, c(-4, 4), y = y, tol = 1e-8)$minimum
new <- setNames(as.data.frame(t(y)), items)

if ("newton" %in% eval(formals(lavPredict)$optim_method)) {
  differs(quiet(lavPredict(fit, newdata = new, optim_method = "newton")),
          expected, tol = 2e-3)
} else {
  cat("not available in this version\n")
  FALSE
}
