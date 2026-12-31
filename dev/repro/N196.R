# N196: two levels, variables with small units: the saturated model is wrong, because every
# variance within the clusters is at least 1e-5 (em_h1_args = list(min_variance = )). The
# covariance matrix must be that of the original data, times the square of the units.

d <- Demo.twolevel
v <- c("y1", "y2", "y3")
unit <- 0.001
model <- "level: 1 \n f =~ y1 + y2 + y3 \n level: 2 \n f =~ y1 + y2 + y3"
within <- function(d) {
  fit <- quiet(sem(model, d, cluster = "cluster", do.fit = FALSE))
  lavTech(fit, "h1")[[1]][[1]]
}
a <- within(d[c(v, "cluster")])
d[v] <- d[v] * unit
b <- within(d[c(v, "cluster")]) / unit^2
differs(diag(b), diag(a), tol = 1e-3)
