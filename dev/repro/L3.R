# L3: optim_method = "newton" used an approximate gradient for three or more
# ordered items with correlated residuals: the scores were not exactly at the
# maximum. (The official version does not have this method.)

items <- paste0("y", 1:4)
set.seed(1)
d <- as.data.frame(matrix(rep(1:2, 200), 100, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
model <- "
  f =~ 0.7*y1 + 0.7*y2 + 0.7*y3 + 0.7*y4
  y1 ~~ 0.255*y2 + 0.255*y3
  y2 ~~ 0.255*y3
  y1 | 0*t1; y2 | 0.5*t1; y3 | -0.5*t1; y4 | 0*t1
"
fit <- quiet(cfa(model, d, ordered = TRUE, std.lv = TRUE, do.fit = FALSE))

# the residual covariances are the same as a second factor u for y1, y2 and y3
tau <- c(0, 0.5, -0.5, 0)
posterior <- function(f, y) {
  s <- ifelse(y == 2, 1, -1)
  p <- integrate(function(u) {
    out <- dnorm(u)
    for (j in 1:3) {
      z <- (0.7 * f + sqrt(0.255) * u - tau[j]) / sqrt(0.255)
      out <- out * pnorm(s[j] * z)
    }
    out
  }, -8, 8, rel.tol = 1e-10)$value
  f^2 / 2 - log(p) - pnorm(s[4] * 0.7 * f / sqrt(0.51), log.p = TRUE)
}
y <- as.matrix(expand.grid(1:2, 1:2, 1:2, 1:2))
expected <- apply(y, 1, function(y) {
  optimize(posterior, c(-5, 5), y = y, tol = 1e-8)$minimum
})
new <- as.data.frame(y)
names(new) <- items

if ("newton" %in% eval(formals(lavPredict)$optim_method)) {
  s <- lavPredict(fit, newdata = new, optim_method = "newton")
  differs(s, expected, tol = 8e-4)
} else {
  cat("not available in this version\n")
  FALSE
}
