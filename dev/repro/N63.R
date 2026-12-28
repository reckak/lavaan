# N63: the chi-square of a single level of a two-level model depends on the
# way the model is written, with fixed.x = FALSE.

set.seed(7)
nj <- 120
id <- rep(seq_len(nj), each = 5)
n <- length(id)
w <- rnorm(nj)
v <- 0.4 * w + rnorm(nj)
xb <- 0.5 * w + rnorm(nj)
z <- rnorm(n)
x <- xb[id] + 0.5 * z + rnorm(n)
fb <- 0.4 * w + 0.3 * xb + 0.2 * v + rnorm(nj)
fw <- 0.4 * x + rnorm(n)
item <- function(direct_w, direct_b) {
  fw + (fb + direct_b * v + rnorm(nj, 0, 0.5))[id] + rnorm(n) + direct_w * z
}
d <- data.frame(y1 = item(0.4, 0), y2 = item(0, 0.4), y3 = item(0, 0),
                x = x, z = z, w = w[id], v = v[id], id = id)
d$yb <- (fb + rnorm(nj))[id]
model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x + z
    x ~ z
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ v + x + w
    yb ~ fb + x
"
# x ~ v + w only replaces covariances that are free by default
fits <- lapply(c(model, paste(model, "x ~ v + w")), function(m) {
  quiet(sem(m, d, cluster = "id", fixed.x = FALSE))
})
total <- sapply(fits, fitMeasures, "chisq")
level2 <- sapply(fits, function(fit) fitMeasures(fit, "chisq", level = 2))
stopifnot(abs(diff(total)) < 0.01) # the same model
differs(level2[1], level2[2], tol = 0.05)
