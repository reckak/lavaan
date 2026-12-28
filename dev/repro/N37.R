# N37: lavPredict(type = "yhat", mdist = TRUE) stops, or gives very large
# distances, for a chain of observed variables without latent variables. The
# predicted values are the observed values, so these are the usual
# Mahalanobis distances.

d <- HolzingerSwineford1939
fit <- sem("x4 ~ x3 \n x3 ~ x1", d)
ref <- mahalanobis(d[c("x1", "x3", "x4")], colMeans(d[c("x1", "x3", "x4")]),
                   lavInspect(fit, "cov.ov")[c("x1", "x3", "x4"),
                                             c("x1", "x3", "x4")])
fails(out <- lavPredict(fit, type = "yhat", mdist = TRUE)) ||
  differs(attr(out, "mdist")[[1]], ref)
