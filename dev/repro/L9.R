# L9: ordered items and a factor with a large variance: the scores are not the
# scores of the same model with a standardized factor, times its standard
# deviation.

set.seed(1)
d <- data.frame(y1 = sample(rep(1:3, 50)), y2 = sample(rep(1:3, 50)),
                y3 = sample(rep(1:3, 50)))
model <- function(sd) {
  paste("f =~", 0.8 / sd, "* y1 +", 0.7 / sd, "* y2 +", 0.6 / sd, "* y3
         f ~~", sd^2, "* f
         y1 | -1*t1 + 1*t2; y2 | -1*t1 + 1*t2; y3 | -1*t1 + 1*t2")
}
fits <- lapply(c(1, 1000), function(sd) {
  quiet(cfa(model(sd), d, ordered = TRUE, do.fit = FALSE))
})
new <- data.frame(y1 = c(1, 2, 3, 3), y2 = c(1, 1, 2, 3), y3 = c(2, 2, 3, 2))
s <- lapply(fits, lavPredict, newdata = new, method = "ML")
differs(s[[2]] / 1000, s[[1]], tol = 0.02)
