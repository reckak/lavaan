# N191: local sam() with an ordered outcome, several groups with equal thresholds, and
# a covariate with a nonzero mean: the thresholds and the slopes are wrong. The
# expected values are those of sem(); the model is correct.

set.seed(5)
n <- 1000
g <- rep(1:2, n / 2)
z <- rnorm(n) + 4
f <- 0.4 * (z - 4) + 0.3 * (g == 2) + rnorm(n)
Data <- data.frame(g, z, x1 = f + rnorm(n, 0, 0.7), x2 = f + rnorm(n, 0, 0.7),
                   x3 = f + rnorm(n, 0, 0.7),
                   o = findInterval(0.5 * f + 0.3 * z + rnorm(n), c(0.6, 1.8)))
pars <- function(fun, ...) {
  fit <- quiet(fun("f =~ x1 + x2 + x3 \n f ~ z \n o ~ f + z", Data,
                   ordered = "o", group = "g", conditional.x = FALSE,
                   group.equal = c("loadings", "intercepts", "thresholds"), ...))
  pt <- parTable(fit)
  pt$est[pt$lhs == "o" & pt$op %in% c("~", "|") & pt$group == 1]
}
differs(pars(sam, se = "none"), pars(sem, se = "none"), tol = 0.3)
