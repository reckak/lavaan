# L7: ordered and numeric items, in another order in the second group: the type
# of an item is looked up by its position, not by its name.

set.seed(1)
d <- data.frame(y1 = rnorm(200), y2 = sample(rep(1:2, 100)),
                y3 = sample(rep(1:2, 100)), g = rep(1:2, each = 100))
fixed <- "
  f ~~ 1*f
  y1 ~~ 0.4*y1
  y1 ~ 0*1
  y2 | 0.2*t1
  y3 | -0.3*t1
"
group1 <- paste("f =~ 0.8*y1 + 0.7*y2 + 0.6*y3", fixed)
group2 <- paste("f =~ 0.6*y3 + 0.7*y2 + 0.8*y1", fixed)
fit <- quiet(cfa(paste("group: 1 \n", group1, "\n group: 2 \n", group2), d,
                 group = "g", ordered = c("y2", "y3"), do.fit = FALSE))
# all the parameters are fixed: the same as the model for the second group only
fit2 <- quiet(cfa(group2, d[d$g == 2, ], ordered = c("y2", "y3"),
                  do.fit = FALSE))
result <- tryCatch(lavPredict(fit)[[2]], error = conditionMessage)
if (is.character(result)) {
  cat("error:", result, "\n")
  TRUE
} else {
  differs(result, lavPredict(fit2), tol = 0.01)
}
