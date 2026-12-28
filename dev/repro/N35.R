# N35: the factor score matrix (fsm = TRUE) has no columns for the indicators of
# a composite.

fit <- sem("c1 <~ x1 + x2 + x3 \n x4 + x5 ~ c1", HolzingerSwineford1939)
fsm <- quiet(attr(lavPredict(fit, fsm = TRUE), "fsm")[[1]])
cat("columns:", colnames(fsm), "\n")
!all(c("x1", "x2", "x3") %in% colnames(fsm))
