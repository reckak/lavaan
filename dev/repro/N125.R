# N125: PML: lavTestLRT() depends on how the larger model is written: if its
# free parameters are not those of the smaller model, the test is wrong (it can
# even be negative).

set.seed(3)
n <- 400
f <- rnorm(n)
u <- paste0("u", 1:4)
d <- as.data.frame(sapply(u, function(x) {
  findInterval(0.9 * f + rnorm(n), c(-0.5, 0.6))
}))
pml <- function(model) quiet(cfa(model, d, ordered = u, estimator = "PML"))
smaller <- pml("f =~ NA*u1 + a*u1 + a*u2 + u3 + u4 \n f ~~ 1*f")
# the same model, with a fixed variance or a fixed loading
larger <- lapply(c("f =~ NA*u1 + u2 + u3 + u4 \n f ~~ 1*f",
                   "f =~ u1 + u2 + u3 + u4"), pml)
test <- sapply(larger, function(fit) {
  quiet(lavTestLRT(smaller, fit))[2, "Chisq diff"]
})
cat("the same larger model, written in two ways:", test, "\n")
differs(test[1], test[2], tol = 0.01)
