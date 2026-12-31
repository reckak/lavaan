# N190: PML with numeric and ordered items: the test statistic used the intercepts of
# the numeric items with the wrong sign. The origin of a covariate must not matter.

set.seed(4)
n <- 400
z <- rnorm(n)
f <- 0.5 * z + rnorm(n)
Data <- data.frame(z, u1 = findInterval(f + rnorm(n), c(0, 1)),
                   u2 = findInterval(f + rnorm(n), c(-0.5, 0.8)),
                   y3 = f + rnorm(n), y4 = f + rnorm(n))
stat <- function(shift) {
  fit <- quiet(sem("f =~ u1 + u2 + y3 + y4 \n f ~ z",
                   transform(Data, z = z + shift), estimator = "PML",
                   ordered = c("u1", "u2"), baseline = FALSE))
  fit@test[[2]]$stat
}
differs(stat(2), stat(0), tol = 0.01)
