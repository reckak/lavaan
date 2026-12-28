# N77: MLR with sampling weights and likelihood = "wishart": the scaling
# factor of the test statistic is wrong.

d <- HolzingerSwineford1939
set.seed(1)
d$w <- rexp(nrow(d)) + 0.1
model <- "f =~ x1 + x2 + x3 + x4 \n f ~ ageyr"
scaling <- function(likelihood, ...) {
  fit <- quiet(sem(model, d, estimator = "MLR", likelihood = likelihood,
                   conditional.x = FALSE, ...))
  lavInspect(fit, "test")[[2]]$scaling.factor
}
# the likelihoods only differ by a factor (N - 1)/N
differs(scaling("wishart", sampling.weights = "w"),
        scaling("normal", sampling.weights = "w"), tol = 0.02)
