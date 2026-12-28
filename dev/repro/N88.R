# N88: two-level models: with a nearly singular covariance matrix, the
# saturated model (h1) is not estimated precisely, and the chi-square is wrong.

set.seed(1)
nj <- 60
id <- rep(seq_len(nj), each = 5)
n <- length(id)
f <- rnorm(n) + rnorm(nj, 0, 0.8)[id]
item <- function() f + rnorm(nj, 0, 0.15)[id] + rnorm(n)
d <- data.frame(y1 = item(), y2 = item(), y3 = item(), id = id)
model <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    fb =~ y1 + y2 + y3
"
logl <- sapply(c(1e-4, 1e-6), function(tol) {
  fit <- quiet(sem(model, d, cluster = "id", baseline = FALSE,
                   em.h1.args = list(tol = tol, max_iter = 10000)))
  fitMeasures(fit, "unrestricted.logl")
})
default <- fitMeasures(quiet(sem(model, d, cluster = "id")),
                       "unrestricted.logl")
cat("tolerance 1e-4, 1e-6:", logl, "\n")
# twice the log-likelihood is on the scale of the chi-square
differs(2 * default, 2 * logl[2], tol = 0.01)
