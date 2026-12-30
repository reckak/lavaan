# N138: the SRMR is zero if the variables have small units (a fixed limit of 1e-5
# for the variances).

d <- HolzingerSwineford1939[paste0("x", 1:4)]
model <- "f =~ x1 + x2 + x3 + x4"
srmr <- sapply(c(1, 1e-3), function(unit) {
  fitMeasures(quiet(cfa(model, d * unit)), "srmr")
})
print(srmr)
differs(srmr[2], srmr[1], tol = 1e-3)
