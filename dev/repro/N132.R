# N132: local sam() with ordered and continuous variables: the standard error of
# the intercept of an observed variable in the structural part is almost zero.

d <- HolzingerSwineford1939
items <- c("x1", "x2", "x3")
d[items] <- lapply(d[items], cut, 3, labels = FALSE)
model <- "f =~ x1 + x2 + x3 \n x9 ~ f + ageyr"
fits <- list(sam = quiet(sam(model, d, ordered = items, conditional.x = TRUE)),
             sem = quiet(sem(model, d, ordered = items, conditional.x = TRUE)))
se <- sapply(fits, function(fit) {
  pt <- parTable(fit)
  pt$se[pt$lhs == "x9" & pt$op == "~1"]
})
print(se)
is.na(se[["sam"]]) || se[["sam"]] / se[["sem"]] < 0.5
