# L14: rel = TRUE for a two-level model uses the matrices of level 1 for the
# scores of level 2: the reliabilities are wrong.

# 20 clusters of 500 persons; all the parameters are fixed
set.seed(1)
cluster <- rep(1:20, each = 500)
y <- matrix(rnorm(60), 20)[cluster, ] + rnorm(30000)
d <- data.frame(y1 = y[, 1], y2 = y[, 2], y3 = y[, 3], cluster)
model <- "
  level: 1
    fw =~ 1*y1 + 1*y2 + 1*y3
    fw ~~ 0.5*fw
    y1 ~~ 2*y1; y2 ~~ 2*y2; y3 ~~ 2*y3
  level: 2
    fb =~ 1*y1 + 1*y2 + 1*y3
    fb ~~ 1*fb
    y1 ~~ 0.1*y1; y2 ~~ 0.1*y2; y3 ~~ 0.1*y3
"
fit <- cfa(model, d, cluster = "cluster", do.fit = FALSE)
rel <- attr(lavPredict(fit, level = 2, rel = TRUE), "rel")

# the squared correlation of the factor and the mean of the three items in a
# large cluster (the contribution of level 1 is divided by 500)
error <- 0.1 / 3 + (0.5 + 2 / 3) / 500
differs(unlist(rel)[1], 1 / (1 + error), tol = 0.01)
