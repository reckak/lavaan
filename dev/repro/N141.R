# N141: std.ov = TRUE and a fixed covariate: the log-likelihood contains the
# density of the covariate for other units.

fit <- quiet(sem("f =~ x1 + x2 + x3 \n f ~ ageyr", HolzingerSwineford1939,
                 std.ov = TRUE))
z <- HolzingerSwineford1939[c("x1", "x2", "x3", "ageyr")]
z <- as.data.frame(scale(z) * sqrt(301 / 300))
own <- quiet(sem("f =~ x1 + x2 + x3 \n f ~ ageyr", z))
differs(as.numeric(logLik(fit)), as.numeric(logLik(own)), tol = 0.1)
