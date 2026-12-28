# N70: sampling.weights and cluster are silently ignored by ML and MLR if
# conditional.x = TRUE (complete data).

d <- HolzingerSwineford1939
set.seed(1)
d$w <- rexp(nrow(d)) + 0.1
d$id <- rep(1:43, each = 7)
model <- "f =~ x1 + x2 + x3 + x4 \n f ~ ageyr"
fit <- function(condx, ...) {
  quiet(sem(model, d, estimator = "MLR", conditional.x = condx, ...))
}
pars <- c("f=~x2", "f=~x3", "f=~x4", "f~ageyr")
se <- function(fit) sqrt(diag(vcov(fit)))[pars]
weights <- differs(coef(fit(TRUE, sampling.weights = "w"))[pars],
                   coef(fit(FALSE, sampling.weights = "w"))[pars], 1e-3)
clusters <- differs(se(fit(TRUE, cluster = "id")),
                    se(fit(FALSE, cluster = "id")), 1e-3)
any(weights, clusters)
