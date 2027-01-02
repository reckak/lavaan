# N199: global sam() with clusters, missing = "ml" and information = "observed":
# the standard errors are too large. Independent computation: the sum of the
# squared influences of the clusters, as the derivatives of the estimates to the
# weights of the clusters.

set.seed(8)
n <- 600
id <- rep(1:20, each = 30)
e <- function() rnorm(20, 0, 0.5)[id] + rnorm(n, 0, sqrt(0.75))
x <- e()
f <- 0.6 * x + e()
g <- 0.5 * f - 0.3 * x + e()
d <- data.frame(id, x, x1 = f + e(), x2 = 0.8 * f + 0.4 * g + e(),
                x3 = 0.9 * f + e(), x4 = g + e(),
                x5 = 0.8 * g + 0.4 * x + e(), x6 = 0.9 * g + e())
d$x2[d$x1 > 0.7] <- NA
d$x3[d$x1 < -1] <- NA
d$x5[d$x4 > 0.7] <- NA
d$x6[d$x4 < -1] <- NA
model <- "f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n f ~ x \n g ~ f + x"
slopes <- function(what, ...) {
  pt <- parTable(quiet(sam(model, d, missing = "ml", sam.method = "global",
                           ...)))
  pt[[what]][pt$op == "~" & pt$free > 0]
}
estimate <- function(cluster) {
  d$w <<- 1 + 1e-3 * (id == cluster)
  slopes("est", sampling.weights = "w", se = "none",
         sampling.weights.normalization = "none")
}
influence <- (sapply(1:20, estimate) - estimate(0)) / 1e-3
own <- sqrt(rowSums(influence^2) * 20 / 19)
out <- rbind(own, observed = slopes("se", cluster = "id",
                                    information = "observed"),
             expected = slopes("se", cluster = "id", information = "expected"))
print(round(out, 4))
max(out["observed", ] / own) > 1.2
