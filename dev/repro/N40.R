# N40: the factor score matrix (fsm = TRUE) has no columns for the observed
# dependent variables (x4 ~ f) and for the covariates (f ~ x5), although the
# scores depend on them: scores - mean = fsm (y - mean).

d <- HolzingerSwineford1939
bug <- sapply(c("x4 ~ f", "f ~ x5"), function(extra) {
  fit <- sem(paste("f =~ x1 + x2 + x3 \n", extra), d)
  scores <- lavPredict(fit, fsm = TRUE)
  fsm <- attr(scores, "fsm")[[1]]
  y <- scale(d[colnames(fsm)], scale = FALSE)
  differs(scores[, 1] - mean(scores[, 1]), y %*% t(fsm))
})
any(bug)
