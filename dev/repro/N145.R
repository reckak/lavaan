# N145: missing = "two.stage" and two items that are never observed together: the
# arbitrary covariance of these items is part of the data of the second stage.

set.seed(1)
n <- 400
f <- rnorm(n)
d <- as.data.frame(sapply(c(y1 = 0.8, y2 = 0.8, y3 = 0.8, y4 = 0.8),
                          function(l) l * f + sqrt(1 - l^2) * rnorm(n)))
d$y1[1:200] <- NA
d$y2[201:400] <- NA
chisq <- sapply(c("two.stage", "ml"), function(missing) {
  fitMeasures(quiet(cfa("f =~ y1 + y2 + y3 + y4", d, missing = missing)),
              "chisq")
})
cat("two.stage, ml:", chisq, "\n")
# the model is right, and the two estimators have the same expected value
chisq[1] > 3 * chisq[2] + 5
