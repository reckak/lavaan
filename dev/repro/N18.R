# N18: estimator = "MML" does not estimate the effect of a latent variable on
# an observed variable (z ~ f): the starting values are returned. The model
# is equivalent to the one where z is an indicator of f.

set.seed(1)
n <- 300
f <- rnorm(n)
d <- as.data.frame(lapply(1:3, function(j) as.integer(f + rnorm(n) > 0)))
names(d) <- c("u1", "u2", "u3")
d$z <- 0.6 * f + rnorm(n)
items <- c("u1", "u2", "u3")
coefs <- lapply(c("f =~ u1 + u2 + u3; z ~ f", "f =~ u1 + u2 + u3 + z"),
                function(model) {
  coef(quiet(sem(model, d, ordered = items, estimator = "MML", se = "none")))
})
differs(coefs[[1]]["z~f"], coefs[[2]]["f=~z"], tol = 0.01)
