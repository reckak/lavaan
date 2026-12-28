# N22: ML scores for ordered items can be infinite (all the answers in the
# highest category), but the predicted values (type = "yhat") of this case were
# finite, and depended on a technical constant. They must be the loadings
# times the score.

d <- HolzingerSwineford1939[c("x1", "x2", "x3")]
d[] <- lapply(d, cut, breaks = 3, labels = FALSE)
fit <- cfa("f =~ x1 + x2 + x3", d, ordered = TRUE)
new <- data.frame(x1 = c(3, 1), x2 = c(3, 2), x3 = c(3, 3))
score <- quiet(lavPredict(fit, newdata = new, method = "ML"))
yhat <- quiet(lavPredict(fit, newdata = new, method = "ML", type = "yhat"))
loadings <- lavInspect(fit, "est")$lambda
differs(yhat, score %*% t(loadings), tol = 0.01)
