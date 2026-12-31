# N180: groups of a different size, likelihood = "wishart" or least squares
# estimators: the weights of the groups in the information matrix are n_g / N,
# not (n_g - 1) / (N - G). Without constraints across the groups, the standard
# errors must be those of the separate models.

d <- HolzingerSwineford1939[1:206, ] # 156 and 50
model <- "f =~ x4 + x5 + x6 + x1"
se <- function(rows, ...) {
  fit <- cfa(model, d[rows, ], likelihood = "wishart", meanstructure = TRUE, ...)
  sqrt(diag(vcov(fit)))
}
differs(se(1:206, group = "school"), c(se(1:156), se(157:206)), 1e-3)
