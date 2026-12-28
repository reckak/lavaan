# N53: estimator = "MML" with reliable numeric indicators: wrong estimates,
# because the 21 nodes of the numerical integration are not sufficient. For
# numeric variables only, the estimates must be those of estimator = "ML".

set.seed(1)
f <- rnorm(200)
d <- as.data.frame(lapply(1:3, function(j) f + rnorm(200, 0, 0.4)))
names(d) <- c("y1", "y2", "y3")
model <- "f =~ y1 + y2 + y3"
fit <- quiet(cfa(model, d, estimator = "MML", se = "none"))
cat("converged:", lavInspect(fit, "converged"), "\n")
ref <- cfa(model, d, meanstructure = TRUE)
differs(coef(fit)["f~~f"], coef(ref)["f~~f"], tol = 1e-3)
