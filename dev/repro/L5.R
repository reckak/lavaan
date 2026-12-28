# L5: method = "ML" (ordered items, with cross-loadings) returns finite scores
# where the likelihood increases without limit along a combination of factors.

items <- paste0("y", 1:4)
set.seed(1)
d <- as.data.frame(matrix(rep(1:3, 200), 150, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
model <- "
  f1 =~ 0.8*y1 + 0.5*y3 + 0.5*y4
  f2 =~ 0.8*y2 + 0.5*y3 + 0.5*y4
  f1 ~~ 0*f2
  y1 | -1*t1 + 1*t2; y2 | -1*t1 + 1*t2
  y3 | -1*t1 + 1*t2; y4 | -1*t1 + 1*t2
"
fit <- quiet(cfa(model, d, ordered = TRUE, std.lv = TRUE, do.fit = FALSE))

# y3 and y4 only depend on f1 + f2. If f1 increases and f2 decreases by the
# same amount, the highest y1 and the lowest y2 become more probable, and
# nothing else changes
new <- data.frame(y1 = 3, y2 = 1, y3 = 2, y4 = 2)
differs(lavPredict(fit, newdata = new, method = "ML"), c(Inf, -Inf))
