# N136: lavTestWald() with se = "none" stops with an obscure message instead of
# saying that there is no covariance matrix of the parameters.

fit <- cfa("f =~ x1 + a*x2 + b*x3 + x4", HolzingerSwineford1939, se = "none")
fails(lavTestWald(fit, "a == b"), "non-conformable")
