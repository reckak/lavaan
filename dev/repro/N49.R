# N49: lavPredict(mdist = TRUE) with ordered data: other distances than for
# continuous data, for a higher-order factor with a covariate. Here, the only
# ordered variable (u) is not related to the factors, so that the distances
# must be the Mahalanobis distances of the scores without this variable.

d <- HolzingerSwineford1939
d$u <- as.integer(d$x9 > 5)
items <- paste0("x", 1:6)
model <- paste(c("
  f1 =~ 1*x1 + 0.7*x2 + 0.7*x3
  f2 =~ 1*x4 + 1.1*x5 + 0.9*x6
  g =~ 1*f1 + 0.8*f2
  g ~ 0.3*ageyr
  f1 ~~ 0.3*f1
  f2 ~~ 0.5*f2
  g ~~ 0.4*g", paste(items, "~~ 0.6*", items), paste(items, "~ 1*1")),
  collapse = "\n")
fit <- sem(model, d, meanstructure = TRUE, do.fit = FALSE)
scores <- lavPredict(fit)
# the scores are a linear function of the observed variables
v <- c(items, "ageyr")
slopes <- qr.solve(cbind(1, as.matrix(d[v])), scores)[-1, ]
cov_scores <- t(slopes) %*% lavInspect(fit, "cov.ov")[v, v] %*% slopes
ref <- mahalanobis(scores, lavInspect(fit, "mean.lv"), cov_scores)

fit <- quiet(sem(paste(model, "\n u ~ 0*ageyr"), d, ordered = "u",
                 parameterization = "theta", do.fit = FALSE))
got <- attr(lavPredict(fit, mdist = TRUE), "mdist")[[1]]
differs(got, ref, tol = 0.1)
