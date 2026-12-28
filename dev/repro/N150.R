# N150: computing a loading as the difference of two predictions loses the
# loading if the intercept is large and the factor is in large units.
set.seed(11)
nu <- 1e9
d <- data.frame(y1 = nu + rnorm(100), y2 = sample(rep(1:5, 20)),
                y3 = sample(rep(1:5, 20)), y4 = sample(rep(1:5, 20)))
model <- c(
  "f =~ 7e-9*y1 + 7e-9*y2 + 7e-9*y3 + 7e-9*y4",
  "f ~~ 1e16*f", "y1 ~ 1e9*1", "y1 ~~ 0.51*y1",
  paste0(names(d)[-1], " | -1.5*t1 + -0.5*t2 + 0.5*t3 + 1.5*t4")
)
if (exists("lav_predict_batch_newton", asNamespace("lavaan"),
           inherits = FALSE)) {
  fit <- cfa(model, d, ordered = names(d)[-1], do.fit = FALSE,
             missing = "pairwise")
  y <- data.frame(y1 = nu + 1.5, y2 = NA_integer_, y3 = NA_integer_,
                  y4 = NA_integer_)
  got <- lavPredict(fit, newdata = y, se = "standard", optim_method = "newton")
  # Only y1 is observed. Its correlation with the factor is 0.7 and its
  # variance is one, so the conditional distribution is known.
  differs(c(got, attr(got, "se")[[1]]) / 1e8, c(0.7 * 1.5, sqrt(0.51)))
} else {
  cat("newton is not available in this version\n")
  FALSE
}
