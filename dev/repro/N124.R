# N124: lavInspect(fit, "ugamma") stops with an obscure error if test = "none".

fit <- cfa("f =~ x1 + x2 + x3 + x4", HolzingerSwineford1939, test = "none")
fails(lavInspect(fit, "ugamma"), "missing value")
