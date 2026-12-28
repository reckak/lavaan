# L21: lavPredict() stops with an obscure error if all the rows of newdata are
# empty. The scores of these persons are NA.

fit <- cfa("f =~ x1 + x2 + x3", HolzingerSwineford1939, missing = "ml")
new <- data.frame(x1 = c(NA_real_, NA), x2 = NA_real_, x3 = NA_real_)
fails(lavPredict(fit, newdata = new), "TRUE/FALSE needed")
