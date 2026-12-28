# N148: lavResiduals() with sampling weights, clusters and missing = "ml": the z
# value of a mean without a residual is a huge number.

d <- HolzingerSwineford1939
set.seed(1)
d$w <- rexp(301) + 0.3
d$id <- rep(1:43, 7)
d$x1[1:20] <- NA
fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d, missing = "ml", cluster = "id",
                 sampling.weights = "w"))
z <- lavResiduals(fit)$mean.z
print(z)
any(abs(z) > 1e3, na.rm = TRUE)
