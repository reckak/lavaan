# N175: two levels, estimator = "WLS": no standard errors if the variables have
# different units (times 10, 1 and 0.1), because of a fixed limit for information
# that is "zero".

d <- Demo.twolevel
d$y1 <- d$y1 * 10
d$y3 <- d$y3 / 10
fit <- quiet(sem("level: 1 \n fw =~ y1 + y2 + y3 \n level: 2 \n fb =~ y1 + y2 + y3",
                 d, cluster = "cluster", estimator = "WLS"))
se <- parTable(fit)$se[parTable(fit)$free > 0]
cat("standard errors:", head(se), "\n")
anyNA(se)
