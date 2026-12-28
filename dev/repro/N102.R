# N102: a model with a composite that has a single ordered indicator can not be
# estimated: the variance of the composite is zero.

d <- HolzingerSwineford1939
d$u <- as.integer(d$x1 > 5) + 1L
model <- "
  c1 <~ u
  f =~ x4 + x5 + x6
  f ~ c1
"
fails(sem(model, d, ordered = "u", estimator = "WLSMV"))
