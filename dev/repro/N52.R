# N52: two-level models with conditional.x = TRUE and a covariate at both
# levels: Browne's residual test depends on the order of the covariates of
# level 2 in the syntax (x1 + w1 or w1 + x1), because their sample moments are
# mixed up.

d <- Demo.twolevel
set.seed(1)
d$x1 <- d$x1 + rnorm(200)[d$cluster]
fit <- function(level2, ...) {
  sem(paste("level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 \n level: 2
             fb =~ y1 + y2 + y3 \n fb ~", level2), d, cluster = "cluster",
      se = "none", ...)
}
# x1 and w1 have the same mean and variance at level 2: this avoids another bug
# with the order of the covariates (N25)
moments <- fitted(fit("x1 + w1"))[[2]]
w1 <- d$w1[!duplicated(d$cluster)]
d$w1 <- (d$w1 - mean(w1)) / sqrt(mean((w1 - mean(w1))^2)) *
  sqrt(moments$cov["x1", "x1"]) + moments$mean["x1"]
stat <- sapply(c("x1 + w1", "w1 + x1"), function(level2) {
  object <- fit(level2, conditional.x = TRUE)
  cat(level2, "logl:", logLik(object), "\n")
  test <- "browne.residual.nt.model"
  lavTest(object, test = test, output = "list")[[test]]$stat
})
differs(stat[2], stat[1], tol = 0.01)
