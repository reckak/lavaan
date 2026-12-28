# N130: optim_method = "newton": the loadings are computed as a difference of
# two linear predictors. If a numeric item has a large intercept, and its loading
# is small, they are inaccurate or zero, and the item is ignored.
# (The official version does not have this method.)

items <- paste0("y", 1:4)
set.seed(1)
d <- as.data.frame(matrix(rep(1:4, 100), 100, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
intercept <- 1e+09
scale <- 1e+08 # standard deviation of the factor
d$y1 <- intercept + rnorm(100)
number <- function(x) formatC(x, digits = 17, format = "g")
model <- c(paste0("f =~ ", paste0(number(0.8 / scale), "*", items,
                                  collapse = " + ")),
           paste0("f ~~ ", number(scale^2), "*f"), "y1 ~~ 0.36*y1",
           paste0("y1 ~ ", number(intercept), "*1"),
           paste0(items[2:4], " | -1*t1 + 0*t2 + 1*t3"))
fit <- quiet(cfa(model, d, ordered = items[2:4], do.fit = FALSE,
                 meanstructure = TRUE, parameterization = "theta",
                 missing = "pairwise"))
# only the numeric item is observed: the posterior mean of a normal variable
new <- data.frame(y1 = intercept + 1.3125, y2 = NA_integer_, y3 = NA_integer_,
                  y4 = NA_integer_)
expected <- 0.8 * 1.3125 / (0.8^2 + 0.36)

if ("newton" %in% eval(formals(lavPredict)$optim_method)) {
  differs(quiet(lavPredict(fit, newdata = new, optim_method = "newton")) /
            scale, expected, tol = 1e-4)
} else {
  cat("not available in this version\n")
  FALSE
}
