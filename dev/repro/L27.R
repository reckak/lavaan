# L27: numeric data without a mean structure, and an observed dependent
# variable (x9 ~ f): all the scores are shifted by a constant.

fit <- sem("f =~ x1 + x2 + x3 \n x9 ~ f", HolzingerSwineford1939)
differs(mean(lavPredict(fit)), 0)
