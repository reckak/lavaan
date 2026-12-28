# N7: method = "EAP" (ordered items) is not accurate with the default number of
# nodes, for example if the loadings are very high.

set.seed(1)
d <- data.frame(y1 = sample(rep(1:3, 50)), y2 = sample(rep(1:3, 50)),
                y3 = sample(rep(1:3, 50)))
model <- "
  f =~ 0.999*y1 + 0.999*y2 + 0.999*y3
  y1 | -1*t1 + 1*t2; y2 | -1*t1 + 1*t2; y3 | -1*t1 + 1*t2
"
fit <- quiet(cfa(model, d, ordered = TRUE, std.lv = TRUE, do.fit = FALSE))
new <- data.frame(y1 = 1:3, y2 = 1:3, y3 = 1:3)

# the posterior mean, on a fine grid
f <- seq(-7, 7, 0.0005)
s <- sqrt(1 - 0.999^2)
expected <- sapply(1:3, function(k) {
  p <- pnorm((c(-1, 1, Inf)[k] - 0.999 * f) / s) -
    pnorm((c(-Inf, -1, 1)[k] - 0.999 * f) / s)
  w <- dnorm(f) * p^3
  sum(w * f) / sum(w)
})
differs(lavPredict(fit, newdata = new, method = "EAP"), expected, tol = 0.01)
