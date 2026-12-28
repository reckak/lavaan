# N9: type = "fy" (ordered items): probabilities below 2.2e-16 are replaced by
# 2.2e-16.

set.seed(1)
d <- data.frame(y1 = sample(rep(1:2, 50)), y2 = sample(rep(1:2, 50)),
                y3 = sample(rep(1:2, 50)))
model <- "
  f =~ 0.9*y1 + 0.9*y2 + 0.9*y3
  y1 | 0*t1; y2 | 0*t1; y3 | 0*t1
"
fit <- quiet(cfa(model, d, ordered = TRUE, std.lv = TRUE, do.fit = FALSE))
new <- data.frame(y1 = 2, y2 = 2, y3 = 2)
fy <- lavPredict(fit, newdata = new, type = "fy", eta = matrix(-6))
expected <- pnorm(-6 * 0.9 / sqrt(1 - 0.9^2), log.p = TRUE)
differs(log(fy[1, 1]), expected)
