# N43: needless warnings of lavPredict(): in a model with composites only, and
# with transform = TRUE for the ML scores in a model with an observed
# dependent variable.

d <- HolzingerSwineford1939
fit1 <- sem("c1 <~ x1 + x2 + x3 \n x4 ~ c1", d)
fit2 <- sem("f =~ x1 + x2 + x3 \n x4 ~ f", d)
a <- warns(lavPredict(fit1))
b <- warns(lavPredict(fit2, method = "ML", transform = TRUE))
any(a, b)
