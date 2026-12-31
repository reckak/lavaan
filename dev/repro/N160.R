# N160: local sam(): group.equal = "means" is not a restriction: the test does
# not become worse, and the degrees of freedom do not change.

model <- "f =~ x1 + x2 + x3 \n f ~ ageyr"
df <- sapply(c("local", "global"), function(method) {
  fits <- lapply(list("intercepts", c("intercepts", "means")), function(equal) {
    quiet(sam(model, HolzingerSwineford1939, group = "school",
              group.equal = c("loadings", equal), sam.method = method))
  })
  # (equal means of f: one more degree of freedom)
  quiet(fitMeasures(fits[[2]], "df") - fitMeasures(fits[[1]], "df"))
})
print(df)
df[[1]] == 0
