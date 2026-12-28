# N6: lavPredict() with newdata without any row: the message is about missing
# values, and not about the empty data set.

fit <- cfa("f =~ x1 + x2 + x3", HolzingerSwineford1939)
!fails(lavPredict(fit, newdata = HolzingerSwineford1939[0, ]), "no rows")
