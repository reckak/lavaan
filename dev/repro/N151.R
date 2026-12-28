# N151: permutation of the thresholds in an exchangeable block of three
# ordered items. All three responses are the same, so the joint probability
# and hence the posterior mode and its standard error must stay the same.
set.seed(12)
d <- as.data.frame(replicate(6, sample(rep(1:2, 50))))
names(d) <- paste0("y", 1:6)
y <- data.frame(y1 = 2, y2 = 2, y3 = 2, y4 = 1, y5 = 1, y6 = 1)
scores <- function(cuts) {
  model <- c(
    "f =~ 0.9*y1 + 0.9*y2 + 0.9*y3 + 0.9*y4 + 0.9*y5 + 0.9*y6",
    "f ~~ 1*f", "y1 ~~ 0.171*y2 + 0.171*y3", "y2 ~~ 0.171*y3",
    paste0(names(d), " | ", c(cuts, 0, 0, 0), "*t1")
  )
  fit <- cfa(model, d, ordered = TRUE, do.fit = FALSE)
  got <- lavPredict(fit, newdata = y, se = "standard")
  c(got, attr(got, "se")[[1]])
}

# Integrate over the common residual. Given this residual, the items
# are independent. The unique variance of each of the first three is 0.019.
objective <- function(f) {
  g <- function(u) {
    mu <- 0.9 * f + sqrt(0.171) * u
    dnorm(u) * pnorm((mu + 1) / sqrt(0.019))^2 *
      pnorm((mu - 2) / sqrt(0.019))
  }
  p <- integrate(g, -12, 12, rel.tol = 1e-11, abs.tol = 1e-22)$value
  f^2 / 2 - log(p) - 3 * pnorm(-0.9 * f / sqrt(0.19), log.p = TRUE)
}
x <- optimize(objective, c(-0.5, 1.5), tol = 1e-10)$minimum
h <- 1e-4
se <- h / sqrt(objective(x + h) - 2 * objective(x) + objective(x - h))
differs(c(scores(c(-1, -1, 2)), scores(c(2, -1, -1))), rep(c(x, se), 2),
        tol = 0.01)
