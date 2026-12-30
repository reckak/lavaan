# N145: missing = "two.stage" and two items that are never observed together: the
# arbitrary covariance of these items is part of the data of the second stage.
# The estimates and the chi-square of the two-stage method can not be corrected
# (missing = "ml" is right); the bug shows if there is no clear warning. Before,
# lavaan only said that some covariances are not identified, and that "the EM
# algorithm will ignore this".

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
# the model is right, and the two estimators have the same expected value
cat("two.stage, ml:", chisq, "\n")
!warns(cfa("f =~ y1 + y2 + y3 + y4", d, missing = "two.stage"),
       "can not be trusted")
