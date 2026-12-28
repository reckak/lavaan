# N121: optim_method = "newton" stops too early if the variance of a factor is
# very small: the scores depend on the units of the factor.
# (The official version does not have this method.)

items <- paste0("y", 1:4)
set.seed(1)
d <- as.data.frame(matrix(rep(1:5, 80), 100, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
new <- setNames(as.data.frame(rbind(c(5, 5, 5, 5), c(4, 5, 3, 5))), items)
scores <- function(variance) {
  loading <- format(0.95 / sqrt(variance), digits = 15)
  model <- c(paste0("f =~ ", paste0(loading, "*", items, collapse = " + ")),
             paste0("f ~~ ", variance, "*f"),
             paste0(items, " | -1.5*t1 + -0.5*t2 + 0.5*t3 + 1.5*t4"))
  fit <- quiet(cfa(model, d, ordered = TRUE, do.fit = FALSE))
  quiet(lavPredict(fit, newdata = new, optim_method = "newton")) /
    sqrt(variance)
}

if ("newton" %in% eval(formals(lavPredict)$optim_method)) {
  # the same model in other units
  differs(scores(1e-10), scores(1), tol = 1e-4)
} else {
  cat("not available in this version\n")
  FALSE
}
