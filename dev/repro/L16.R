# L16: the standard errors of the scores of a two-level model do not depend on
# the size of the cluster.

# 20 clusters of 2 and 20 clusters of 10 persons; all the parameters are fixed
set.seed(1)
cluster <- rep(1:40, rep(c(2, 10), each = 20))
y <- matrix(rnorm(120), 40)[cluster, ] + rnorm(3 * length(cluster))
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
se <- attr(lavPredict(fit, level = 2, se = "standard"), "se")[[1]]

# the standard deviation of the factor, given the mean of the three items in a
# cluster of size 2 or 10
error <- 0.1 / 3 + (0.5 + 2 / 3) / c(2, 10)
expected <- sqrt(1 - 1 / (1 + error))
differs(rep_len(se, 40), rep(expected, each = 20))
