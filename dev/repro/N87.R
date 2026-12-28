# N87: update() stops if the model was written as an expression in the call.

fit <- cfa(paste0("f =~ x1 + ", "x2 + x3 + x4"), HolzingerSwineford1939)
fails(update(fit, estimator = "MLR"), "length > 1|exists|first argument")
