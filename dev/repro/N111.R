# N111: ordered data, transform = TRUE, a higher-order factor: its EBM score is
# a linear function of the scores of the other factors, so this must also hold
# for the transformed scores. If not, the rounding errors of the optimizer are
# amplified.
d <- HolzingerSwineford1939[paste0("x", 1:9)]
d[] <- lapply(d, function(x) as.integer(cut(x, 3)))
fit <- quiet(cfa("visual =~ x1 + x2 + x3
                  textual =~ x4 + x5 + x6
                  speed =~ x7 + x8 + x9
                  g =~ visual + textual + speed", d, ordered = TRUE))
r2 <- function(s) {
  s <- as.data.frame(unclass(s))
  summary(lm(g ~ visual + textual + speed, s))$r.squared
}
differs(c(quiet(r2(lavPredict(fit))),
          quiet(r2(lavPredict(fit, transform = TRUE)))), c(1, 1), tol = 0.001)
