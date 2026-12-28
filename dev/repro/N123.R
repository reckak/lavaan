# N123: missing = "robust.two.stage" (or "two.stage") with estimator GLS, WLS or
# ULS ignores the clusters, without a message.

d <- HolzingerSwineford1939
d$x1[1:20] <- NA
d <- d[rep(seq_len(nrow(d)), each = 2), ]
d$id <- rep(seq_len(nrow(d) / 2), each = 2)
se <- lapply(list(NULL, "id"), function(cluster) {
  sqrt(diag(vcov(quiet(cfa("f =~ x1 + x2 + x3 + x4", d, estimator = "GLS",
                           missing = "robust.two.stage",
                           cluster = cluster)))))
})
# every row is there twice: the clusters must matter
!differs(se[[1]], se[[2]], tol = 1e-4)
