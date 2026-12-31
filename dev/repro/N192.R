# N192: local sam() with estimator = "PML" and equal thresholds in the groups: the means
# of the factors in the first group are not exactly zero in step 1, and this is
# ignored. The free mean of an outcome in the second group must not depend on this:
# the intercept of the outcome is its mean minus the slope times the mean of the
# predictor, for the differences between the groups.

set.seed(1)
n <- 600
g <- rep(1:2, n / 2)
f <- rnorm(n) + 0.5 * (g == 2)
h <- 0.7 * f + rnorm(n)
item <- function(x) findInterval(x + rnorm(n), c(-0.5, 0.8))
Data <- data.frame(g, u1 = item(f), u2 = item(f), u3 = item(f), u4 = item(h),
                   u5 = item(h), u6 = item(h))
out <- quiet(sam("f =~ u1 + u2 + u3 \n h =~ u4 + u5 + u6 \n h ~ f", Data,
                 ordered = paste0("u", 1:6), estimator = "PML", group = "g",
                 group.equal = c("loadings", "thresholds", "intercepts"),
                 output = "list", se = "none"))
pt <- out$PT
means <- pt$est[pt$lhs == "f" & pt$op == "~1"]
eta <- lapply(out$EETA, function(x) x[1])
differs(diff(means), eta[[2]] - eta[[1]], tol = 1e-04)
