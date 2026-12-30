# N135: estimator = "PML" with ceq.simple = TRUE and equal parameters can not be
# estimated.

d <- HolzingerSwineford1939
items <- paste0("x", 1:4)
d[items] <- lapply(d[items], cut, 3, labels = FALSE)
model <- "f =~ x1 + a*x2 + a*x3 + x4"
explicit <- quiet(cfa(model, d, ordered = items, estimator = "PML"))
stopifnot(lavInspect(explicit, "converged"))
simple <- try(quiet(cfa(model, d, ordered = items, estimator = "PML",
                        ceq.simple = TRUE)), silent = TRUE)
inherits(simple, "try-error") || !lavInspect(simple, "converged") ||
  differs(coef(simple)[c("a", "x4~~f")[1]], coef(explicit)["a"], tol = 1e-3)
