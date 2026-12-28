# N69: estimator = "MML": the standard errors are divided by N minus the
# number of groups instead of N.

set.seed(1)
f <- rnorm(60)
d <- as.data.frame(lapply(1:4, function(i) (f + rnorm(60) > 0) + 0))
names(d) <- paste0("u", 1:4)
v <- lapply(list(d, rbind(d, d)), function(data) {
  fit <- quiet(cfa("f =~ u1 + u2 + u3 + u4", data, ordered = TRUE,
                   estimator = "MML", std.lv = TRUE))
  diag(vcov(fit))
})
# a likelihood: if every row is used twice, the variances are halved
differs(v[[1]] / v[[2]], rep(2, length(v[[1]])), tol = 0.005)
