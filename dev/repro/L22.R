# L22: lavPredict(type = "yhat", eta = ): a matrix with a wrong number of
# columns gives an obscure error, or is used without any message.

model <- "f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6"
fit <- cfa(model, HolzingerSwineford1939)
clear <- sapply(c(1, 3), function(columns) {
  eta <- matrix(0, 301, columns)
  fails(lavPredict(fit, type = "yhat", eta = eta), "eta has [0-9]+ column")
})
!all(clear)
