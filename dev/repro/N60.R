# N60: two-level models: wrong ML (Bartlett) scores for a missing covariate that
# also has a direct effect on an observed variable. Here, the variances at
# level 2 are almost zero, so that the scores are those of a single-level
# model: x is only a part of the residual of y4.

set.seed(1)
d <- as.data.frame(matrix(rnorm(500), 100))
names(d) <- c("y1", "y2", "y3", "y4", "x")
d$cl <- rep(1:20, each = 5)
d$x[1:30] <- NA
model <- "
  level: 1
    fw =~ 1*y1 + 0.9*y2 + 1.1*y3
    fw ~ 0.8*x
    y4 ~ 0.7*fw + 0.6*x
    fw ~~ 1*fw
    y1 ~~ 1*y1 \n y2 ~~ 1*y2 \n y3 ~~ 1*y3 \n y4 ~~ 0.5*y4
    x ~~ 1.5*x \n x ~ 0*1
  level: 2
    y1 ~~ 1e-6*y1 \n y2 ~~ 1e-6*y2 \n y3 ~~ 1e-6*y3 \n y4 ~~ 1e-6*y4
    y1 + y2 + y3 + y4 ~ 0*1
"
fit <- quiet(sem(model, d, cluster = "cl", missing = "ml", fixed.x = FALSE,
                 do.fit = FALSE))
loadings <- c(1, 0.9, 1.1, 0.7)
weights <- loadings / c(1, 1, 1, 0.5 + 0.6^2 * 1.5)
ref <- as.matrix(d[1:30, 1:4]) %*% weights / sum(weights * loadings)
differs(lavPredict(fit, method = "ML")[1:30, "fw"], ref, tol = 1e-3)
