# L1: optim_method = "newton" stopped at its starting values, and returned a
# wrong score, if the answers were very improbable at these values.
# (The official version does not have this method.)

items <- paste0("y", 1:4)
set.seed(1)
d <- as.data.frame(matrix(rep(1:2, 200), 100, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
model <- "
  f =~ 0.99*y1 + 0.99*y2 + 0.99*y3 + 0.99*y4
  # (almost) zero: the answers are independent, given f
  y1 ~~ 1e-8*y2
  y3 ~~ 1e-8*y4
  y1 | 2*t1; y2 | 2*t1; y3 | 2*t1; y4 | 2*t1
"
fit <- quiet(cfa(model, d, ordered = TRUE, std.lv = TRUE, do.fit = FALSE))

# minus the log posterior density of the factor
posterior <- function(f, y) {
  z <- (0.99 * f - 2) / sqrt(1 - 0.99^2)
  f^2 / 2 - sum(pnorm(ifelse(y == 2, z, -z), log.p = TRUE))
}
y <- rbind(c(2, 2, 2, 2), c(2, 2, 2, 1), c(1, 1, 1, 1))
expected <- apply(y, 1, function(y) {
  optimize(posterior, c(-5, 5), y = y, tol = 1e-8)$minimum
})
new <- as.data.frame(y)
names(new) <- items

if ("newton" %in% eval(formals(lavPredict)$optim_method)) {
  differs(lavPredict(fit, newdata = new, optim_method = "newton"), expected,
          tol = 0.01)
} else {
  cat("not available in this version\n")
  FALSE
}
