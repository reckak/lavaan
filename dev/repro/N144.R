# N144: missing = "ml" stops if the sampling weights are zero for all the cases
# with the same missing pattern.

d <- HolzingerSwineford1939
d$x1[1:10] <- NA
d$w <- rep(0:1, c(10, 291))
fails(cfa("f =~ x1 + x2 + x3", d, missing = "ml", sampling.weights = "w"),
      "weights")
