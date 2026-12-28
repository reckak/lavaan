# N116: start = <fit>: for two-level models, a parameter with the same name at
# both levels does not get its own value, but the default start value.

model <- "
  level: 1
    f =~ y1 + y2 + y3
  level: 2
    f =~ y1 + y2 + y3
"
fit <- sem(model, Demo.twolevel, cluster = "cluster")
again <- quiet(sem(model, Demo.twolevel, cluster = "cluster", start = fit,
                   optim.method = "none", se = "none", test = "none",
                   baseline = FALSE, h1 = FALSE))
differs(coef(again), coef(fit), tol = 1e-4)
