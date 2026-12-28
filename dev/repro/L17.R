# L17: method = "ML" with ordered items: the score of a second-order factor is
# 0 for everyone.

items <- paste0("y", 1:4)
set.seed(1)
d <- as.data.frame(matrix(rep(1:3, 200), 150, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
model <- "
  f1 =~ 0.8*y1 + 0.7*y2
  f2 =~ 0.8*y3 + 0.7*y4
  h =~ 0.7*f1 + 0.7*f2
  h ~~ 1*h
  f1 ~~ 0.51*f1
  f2 ~~ 0.51*f2
  y1 | -1*t1 + 1*t2; y2 | -1*t1 + 1*t2
  y3 | -1*t1 + 1*t2; y4 | -1*t1 + 1*t2
"
fit <- quiet(cfa(model, d, ordered = TRUE, do.fit = FALSE))

# higher answers to all the items must give a higher score
new <- data.frame(y1 = 1:2, y2 = 2:3, y3 = 1:2, y4 = 2:3)
h <- lavPredict(fit, newdata = new, method = "ML")[, "h"]
print(h)
!(h[2] > h[1] + 0.1)
