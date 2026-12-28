# N142: lavScores() stops if group.label selects only a later group.

fit <- cfa("f =~ x1 + x2 + x3", HolzingerSwineford1939, group = "school",
           group.label = "Grant-White")
fails(lavScores(fit), "subscript")
