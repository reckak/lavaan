# N17: lavPredict(level = 2) for a model without latent variables at level 2
# returns one row for every case, instead of one row for every cluster.

model <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    y1 ~~ y2 + y3
    y2 ~~ y3
"
fit <- cfa(model, Demo.twolevel, cluster = "cluster")
n_clusters <- length(unique(Demo.twolevel$cluster))
differs(nrow(lavPredict(fit, level = 2)), n_clusters)
