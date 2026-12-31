# N183: two levels, ML, conditional.x = TRUE and baseline.type = "nested": the
# baseline model can not be estimated, so that its chi-square, the CFI and the
# TLI are NA. With fixed.x = TRUE and with one level, they are available.
set.seed(5)
id <- rep(1:100, each = 6)
w <- rnorm(100)[id]
z <- rnorm(600)
y <- 0.3 * z + 0.3 * w + rnorm(100, 0, 0.7)[id] + rnorm(600)
d <- data.frame(id, w, z, y)
model <- "level: 1\n y ~ z
          level: 2\n y ~ w"
baseline <- function(...) {
  fit <- quiet(sem(model, d, cluster = "id", baseline.type = "nested", ...))
  quiet(fitMeasures(fit, c("baseline.chisq", "cfi", "tli")))
}
fixed <- baseline()
cond <- baseline(conditional.x = TRUE)
cat("fixed.x = TRUE:", fixed, "| conditional.x = TRUE:", cond, "\n")
!anyNA(fixed) && anyNA(cond)
