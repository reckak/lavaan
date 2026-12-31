# N177: lavResiduals() with conditional.x = TRUE: the z value of a residual variance
# that is zero is about 1e13 (a rounding error, divided by a rounding error).

fit <- sem("f =~ x1 + x2 + x3 \n x4 ~ f + ageyr \n x5 ~ x4",
           HolzingerSwineford1939, conditional.x = TRUE)
z <- quiet(lavResiduals(fit, type = "raw"))$res.cov.z
cat("largest z value:", max(abs(z), na.rm = TRUE), "\n")
max(abs(z), na.rm = TRUE) > 1e3
