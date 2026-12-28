# L28: simulateData(): ordered variables with an intercept that is not zero are
# cut at the thresholds of the model, without taking the intercept into account.

model <- "
  f =~ 0.7*y1 + 0.7*y2 + 0.7*y3
  f ~~ 1*f
  y1 ~~ 0.51*y1
  y1 ~ 1*1
  y1 | 0.5*t1
  y2 | 0*t1
  y3 | 0*t1
"
d <- simulateData(model, sample_nobs = 20000, seed = 1)
# y1* has mean 1 and variance 1
differs(mean(d$y1 == 1), pnorm(0.5 - 1), tol = 0.02)
