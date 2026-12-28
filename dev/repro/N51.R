# N51: conditional.x = TRUE stops with "not defined in the LISREL
# representation" if the variance of one of the covariates is part of the model
# syntax.

fit <- function(cond_x) {
  sem("f =~ x1 + x2 + x3 \n f ~ x4 + x5 \n x4 ~~ x4", HolzingerSwineford1939,
      conditional.x = cond_x)
}
par <- c("f~x4", "f~x5", "x4~~x4")
fails(est <- coef(fit(TRUE))[par], "LISREL") ||
  differs(est, coef(fit(FALSE))[par], tol = 1e-3)
