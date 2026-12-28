# N4: two-level models: the reliabilities (rel) and the distances (mdist) of the
# scores of level 2 do not depend on the size of the cluster.

# 20 clusters of 2 and 20 clusters of 30 persons; all the parameters are fixed
set.seed(1)
cluster <- rep(1:40, rep(c(2, 30), each = 20))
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
s <- lavPredict(fit, level = 2, rel = TRUE, mdist = TRUE)

# the squared correlation of the factor (with variance 1) and the mean of the
# three items; this is also the variance of the score
error <- 0.1 / 3 + (0.5 + 2 / 3) / rep(c(2, 30), each = 20)
rel <- 1 / (1 + error)
any(differs(rep_len(attr(s, "rel")[[1]], 40), rel, label = "rel"),
    differs(attr(s, "mdist"), as.numeric(s)^2 / rel, label = "mdist"))
