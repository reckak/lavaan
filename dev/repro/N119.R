# N119: PML: the adjusted degrees of freedom of a model with one degree of
# freedom must be 1 (a single eigenvalue).

set.seed(3)
n <- 300
f <- rnorm(n)
h <- 0.5 * f + rnorm(n, 0, 0.9)
item <- function(eta, l) findInterval(l * eta + rnorm(n), c(-0.5, 0.6))
d <- data.frame(u1 = item(f, 1), u2 = item(f, 0.8),
                u3 = item(h, 0.9), u4 = item(h, 1))
fit <- quiet(cfa("f =~ u1 + u2 \n h =~ u3 + u4", d, ordered = TRUE,
                 estimator = "PML"))
differs(fit@test[[2]]$df, 1, tol = 0.01)
