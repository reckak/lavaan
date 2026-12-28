# N103: pd.lv = TRUE with equality constraints: a bound is NA, and the
# optimizer stops if the first attempt was not successful.

d <- HolzingerSwineford1939
v <- c("x1", "x2", "x3")
d[v] <- lapply(d[v], cut, 3, labels = FALSE)
fit <- quiet(sem("f =~ x1 + c(a, a)*x2 + c(b, b)*x3
                  f ~ ageyr
                  x3 ~ c(d, d)*ageyr", d, ordered = v, group = "school",
                 pd.lv = TRUE))
!lavInspect(fit, "converged")
