# N179: continuous data with cluster= and a least-squares estimator: an obscure error
# about options that the user did not set.

d <- transform(HolzingerSwineford1939, id = rep(1:43, 7))
stops <- sapply(c("GLS", "WLS", "ULS", "DLS"), function(e) {
  cat(e, "")
  fails(cfa("f =~ x1 + x2 + x3 + x4", d, estimator = e, cluster = "id"))
})
any(stops)
