# tests for robust standard errors and tests, sampling weights, clusters and
# PML: the results are compared with an independent computation, or with a fit
# to data in which the rows are replicated
library(lavaan)

near <- function(x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)),
            all(is.finite(y)), all(abs(x - y) < tol))
}

# stops with a message that contains 'text'
fails <- function(expr, text) {
  msg <- tryCatch({
    expr
    ""
  }, error = function(e) gsub("\\s+", " ", conditionMessage(e)))
  stopifnot(grepl(text, msg, fixed = TRUE))
}

## data --------------------------------------------------------------------

set.seed(1)
n <- 240
z <- rexp(n)
f <- 0.5 * z + rnorm(n)
Data <- data.frame(
  z = z,
  y1 = 1 + f + rnorm(n),
  y2 = 0.8 * f + 0.4 * z + rnorm(n),
  y3 = -1 + 1.2 * f + rexp(n),
  y4 = 0.7 * f + rnorm(n),
  y5 = 0.9 * f + rt(n, 6),
  w = rexp(n) + 0.1,
  k = sample(1:3, n, TRUE),
  cl = rep(1:40, 6),
  id = seq_len(n),
  g = rep(1:2, c(140, 100))
)
Rep <- Data[rep(seq_len(n), Data$k), ]
model1 <- "f =~ y1 + y2 + y3 + y4 + y5"
model0 <- "f =~ y1 + a*y2 + a*y3 + y4 + y5"

## frequency weights: tests based on Gamma ----------------------------------

freq <- list(data = Data, sampling.weights = "k",
             sampling.weights.normalization = "none",
             sampling.weights.type = "frequency")
stats <- function(fit, test) unlist(fit@test[[test]][c("stat", "df", "pvalue")])
for (extra in list(list(), list(group = "g", group.equal = "loadings"))) {
  all_tests <- c("satorra.bentler", "mean.var.adjusted", "scaled.shifted",
                 "peba4", "peba4_rls", "pall_ug", "sb_ug", "peba4_ug_rls")
  for (test in all_tests[if (length(extra)) c(1, 4, 6, 8) else 1:8]) {
    args <- c(list(model1, test = test), extra)
    fit <- do.call(cfa, c(args, freq))
    ref <- do.call(cfa, c(args, list(data = Rep)))
    near(stats(fit, test), stats(ref, test), 1e-3)
  }
}
# the test statistic does not depend on the standard errors, or on the other
# test statistics that are requested; also with (design) sampling weights
fits <- list(
  cfa(model1, Data, sampling.weights = "w", test = "scaled.shifted"),
  cfa(model1, Data, sampling.weights = "w", test = "scaled.shifted",
      se = "robust.sem"),
  cfa(model1, Data, sampling.weights = "w",
      test = c("yuan.bentler", "scaled.shifted", "peba4"))
)
fit <- cfa(model1, Data, sampling.weights = "w")
for (x in c(lapply(fits, function(x) x@test$scaled.shifted),
            list(lavTest(fit, "scaled.shifted")$scaled.shifted))) {
  near(x$stat, fits[[2]]@test$scaled.shifted$stat, 1e-5)
}
near(fits[[3]]@test$peba4$stat, lavTest(fits[[2]], "peba4")$peba4$stat, 1e-5)
near(fits[[3]]@test$yuan.bentler$stat,
     lavTest(fit, "yuan.bentler")$yuan.bentler$stat, 1e-5)
# difference tests
diffs <- function(...) {
  fits <- lapply(c(model1, model0), function(model) {
    cfa(model, estimator = "ML", test = "scaled.shifted", ...)
  })
  c(lavTestLRT(fits[[1]], fits[[2]])[2, "Chisq diff"],
    lavTestLRT(fits[[1]], fits[[2]], test = "pall_ug_rls")[2, "Pr(>Chisq)"])
}
near(do.call(diffs, freq), diffs(data = Rep), 1e-3)
# the unbiased Gamma matrix is not defined for design weights, and it is not
# available for clusters
fails(cfa(model1, Data, sampling.weights = "w", test = "peba4_ug"),
      "unbiased Gamma matrix is not available")
fails(lavTest(cfa(model1, Data, cluster = "cl", estimator = "MLM"),
              "peba4_ug"),
      "unbiased Gamma only available")
