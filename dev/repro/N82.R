# N82: sam(sam.method = "global") with a mean structure and covariates with a
# nonzero mean: wrong regression coefficients.

set.seed(1)
n <- 1000
x <- rnorm(n, 10)
f <- 0.6 * x + rnorm(n)
g <- 0.5 * f - 0.4 * x + rnorm(n)
item <- function(factor, loading) loading * factor + rnorm(n)
d <- data.frame(x, x1 = item(f, 1), x2 = item(f, 0.8), x3 = item(f, 0.9),
                x4 = item(g, 1), x5 = item(g, 0.8), x6 = item(g, 0.9))
model <- "
  f =~ x1 + x2 + x3
  g =~ x4 + x5 + x6
  f ~ x
  g ~ f + x
"
slopes <- lapply(list(d, transform(d, x = x - 10)), function(data) {
  coef(quiet(sam(model, data, sam.method = "global",
                 meanstructure = TRUE)))[c("g~f", "g~x", "f~x")]
})
# the origin of x has no effect on the slopes
differs(slopes[[1]], slopes[[2]], tol = 0.01)
