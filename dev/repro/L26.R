# L26: ordered items, and an observed dependent variable that depends on
# another one (y4 ~ f, y5 ~ y4): the scores are wrong.

items <- paste0("y", 1:5)
set.seed(1)
d <- as.data.frame(matrix(rep(1:3, 250), 150, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
fixed <- paste("f ~~ 1*f",
               paste0(items, " | -1*t1 + 1*t2", collapse = "\n"), sep = "\n")
chain <- "
  f =~ 0.8*y1 + 0.7*y2 + 0.6*y3
  y4 ~ 0.9*f
  y5 ~ 0.7*y4
  y4 ~~ 1*y4
  y5 ~~ 1*y5
"
# the same model: y5 = 0.7 * (0.9 * f + e4) + e5
same <- "
  f =~ 0.8*y1 + 0.7*y2 + 0.6*y3 + 0.9*y4 + 0.63*y5
  y4 ~~ 1*y4 + 0.7*y5
  y5 ~~ 1.49*y5
"
s <- lapply(paste(c(chain, same), fixed, sep = "\n"), function(model) {
  fit <- quiet(sem(model, d, ordered = TRUE, do.fit = FALSE,
                   parameterization = "theta"))
  lavPredict(fit)
})
differs(s[[1]], s[[2]], tol = 0.01)
