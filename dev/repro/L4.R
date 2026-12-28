# L4: method = "ML" (ordered items) returns an arbitrary finite score for a
# person with the highest (or lowest) answer on all the items. The likelihood
# has no maximum: the score is infinite.

items <- paste0("y", 1:3)
set.seed(1)
d <- as.data.frame(matrix(rep(1:3, 100), 100, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
model <- "
  f =~ 0.8*y1 + 0.7*y2 + 0.6*y3
  y1 | -1*t1 + 1*t2; y2 | -1*t1 + 1*t2; y3 | -1*t1 + 1*t2
"
fit <- quiet(cfa(model, d, ordered = TRUE, std.lv = TRUE, do.fit = FALSE))
new <- data.frame(y1 = c(1, 3), y2 = c(1, 3), y3 = c(1, 3))
differs(lavPredict(fit, newdata = new, method = "ML"), c(-Inf, Inf))
