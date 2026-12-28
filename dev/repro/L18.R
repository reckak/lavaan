# L18: method = "ML" with ordered items: the score of a factor without any
# observed item is 0, although there is no information about it (NA).

items <- paste0("y", 1:4)
set.seed(1)
d <- as.data.frame(matrix(rep(1:3, 200), 150, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
model <- "
  f1 =~ 0.8*y1 + 0.7*y2
  f2 =~ 0.8*y3 + 0.7*y4
  f1 ~~ 0.5*f2
  y1 | -1*t1 + 1*t2; y2 | -1*t1 + 1*t2
  y3 | -1*t1 + 1*t2; y4 | -1*t1 + 1*t2
"
fit <- quiet(cfa(model, d, ordered = TRUE, std.lv = TRUE, do.fit = FALSE,
                 missing = "pairwise"))
new <- data.frame(y1 = NA_integer_, y2 = NA_integer_, y3 = 2, y4 = 3)
s <- lavPredict(fit, newdata = new, method = "ML")
differs(s[, "f1"], NA)
