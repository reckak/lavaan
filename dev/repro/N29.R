# N29: wrong scores of composites if the variances of the composites are very
# different (here, because of the units of x4, x5 and x6). The scores must be
# the weighted sums of the indicators.

d <- HolzingerSwineford1939
d[c("x4", "x5", "x6")] <- 1e5 * d[c("x4", "x5", "x6")]
model <- "
  c1 <~ 1*x1 + 0.5*x2 + 0.3*x3
  c2 <~ 1*x4 + 0.4*x5 + 0.8*x6
  x7 + x8 ~ c1 + c2
"
fit <- quiet(sem(model, d, meanstructure = TRUE, do.fit = FALSE))
scores <- lavPredict(fit)
r <- c(cor(scores[, "c1"], d$x1 + 0.5 * d$x2 + 0.3 * d$x3),
       cor(scores[, "c2"], d$x4 + 0.4 * d$x5 + 0.8 * d$x6))
differs(r, c(1, 1), label = "correlations")
