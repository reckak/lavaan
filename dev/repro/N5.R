# N5: bifactor model, numeric data, method = "ML": if all the items of a
# specific factor are missing, its score is the mean (0) instead of NA.

d <- HolzingerSwineford1939
d[1, c("x1", "x2", "x3")] <- NA
items <- paste0("x", 1:9)
model <- paste("
  g =~", paste0("0.6*", items, collapse = " + "), "
  s1 =~ 0.5*x1 + 0.6*x2 + 0.7*x3
  s2 =~ 0.5*x4 + 0.6*x5 + 0.7*x6
  s3 =~ 0.5*x7 + 0.6*x8 + 0.7*x9
")
fit <- cfa(model, d, std.lv = TRUE, orthogonal = TRUE, missing = "ml",
           do.fit = FALSE)
s <- lavPredict(fit, method = "ML")[1, ]
print(s)
!identical(unname(is.na(s)), c(FALSE, TRUE, FALSE, FALSE))
