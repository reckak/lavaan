# N178: lavResiduals() stops for a model with se = "bootstrap".

set.seed(1)
fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", HolzingerSwineford1939, se = "bootstrap",
                 bootstrap = 10))
fails(lavResiduals(fit), "ACOV")
