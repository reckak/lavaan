# N198: missing = "ml", clusters and se = "standard": the expected information is
# the default. These standard errors ignore the clusters, so they should be the
# same as without cluster=.

d <- HolzingerSwineford1939
d$id <- rep(1:43, 7)
d$x1[d$x3 < 2] <- NA
d$x2[d$x3 > 3] <- NA
se <- function(...) {
  fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", d, missing = "ml",
                   se = "standard", ...))
  sqrt(diag(vcov(fit)))[1:3]
}
out <- rbind(`no clusters` = se(), clusters = se(cluster = "id"))
print(out)
max(abs(out[1, ] / out[2, ] - 1)) > 0.01
