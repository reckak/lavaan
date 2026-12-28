# N21: lavPredict(type = "fy") for ordered items, and an infinite value of the
# latent variable (eta = Inf): NaN or an error, instead of a probability of 1
# for the highest category, and 0 for the other ones.

d <- HolzingerSwineford1939[c("x1", "x2", "x3")]
d[] <- lapply(d, cut, breaks = 3, labels = FALSE)
fit <- cfa("f =~ x1 + x2 + x3", d, ordered = TRUE)
new <- data.frame(x1 = 1:3, x2 = 1:3, x3 = 1:3)
fails(fy <- lavPredict(fit, newdata = new, type = "fy", eta = Inf)) ||
  differs(fy, rep(c(0, 0, 1), 3))
