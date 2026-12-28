# N3: method = "ML" for a two-level model: the scores are shrunken to the mean,
# but ML (Bartlett) scores should not be.

# 40 clusters of 2 persons; all the parameters are fixed
set.seed(1)
cluster <- rep(1:40, each = 2)
y <- matrix(rnorm(120), 40)[cluster, ] + rnorm(240)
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
    y1 ~ 0*1; y2 ~ 0*1; y3 ~ 0*1
"
fit <- cfa(model, d, cluster = "cluster", do.fit = FALSE)
# the items are interchangeable: the best unbiased estimate of the factor is
# the mean of all the values in the cluster
expected <- tapply(rowMeans(y), cluster, mean)
differs(lavPredict(fit, level = 2, method = "ML"), expected)
