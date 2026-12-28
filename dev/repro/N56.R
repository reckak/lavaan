# N56: lavTestScore() and modindices() stop with an obscure message after
# estimator = "MML".

set.seed(1)
n <- 200
f <- rnorm(n)
items <- c("u1", "u2", "u3")
d <- as.data.frame(lapply(1:3, function(j) as.integer(f + rnorm(n) > 0)))
names(d) <- items
d$x <- rnorm(n)
fit <- quiet(sem("f =~ u1 + u2 + u3; f ~ x", d, ordered = items,
                 estimator = "MML"))
a <- fails(lavTestScore(fit, add = "u2 ~ x"))
b <- fails(modindices(fit))
any(a, b)
