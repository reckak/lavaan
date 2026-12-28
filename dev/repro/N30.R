# N30: the scores of a composite with ordered indicators do not depend on
# these indicators, but only on the other variables of the model.

d <- HolzingerSwineford1939
items <- c("x1", "x2", "x3")
d[items] <- lapply(d[items], cut, breaks = 3, labels = FALSE)
fit <- quiet(sem("c1 <~ x1 + x2 + x3 \n x4 + x5 ~ c1", d, ordered = items))
# two cases with the same values of x4 and x5
new <- data.frame(x1 = c(1, 3), x2 = c(1, 3), x3 = c(1, 3), x4 = 3, x5 = 4)
scores <- lavPredict(fit, newdata = new)
cat("scores:", signif(scores, 4), "\n")
abs(scores[1] - scores[2]) < 1e-6
