# N8: mdist = TRUE (ordered items) gives wrong distances for very improbable
# answers.

items <- paste0("y", 1:8)
set.seed(1)
d <- as.data.frame(matrix(rep(1:3, 400), 150, dimnames = list(NULL, items)))
d[] <- lapply(d, sample)
model <- paste("f =~", paste0("0.97*", items, collapse = " + "), "\n",
               paste0(items, " | -1*t1 + 1.7*t2", collapse = "\n"))
fit <- quiet(cfa(model, d, ordered = TRUE, std.lv = TRUE, do.fit = FALSE))
# seven times the lowest answer, and once the highest
new <- as.data.frame(t(rep(c(1, 3), c(7, 1))))
names(new) <- items
s <- lavPredict(fit, newdata = new, mdist = TRUE, mdist_draws = 20000)

# the expected squared distance, given the answers: given f, the latent
# responses are independent truncated normal variables (the score is
# proportional to their sum)
f <- seq(-6, 6, 0.001)
sd <- sqrt(1 - 0.97^2)
a <- (-1 - 0.97 * f) / sd
b <- (1.7 - 0.97 * f) / sd
p1 <- pnorm(a, log.p = TRUE) # the lowest answer
p3 <- pnorm(-b, log.p = TRUE) # the highest answer
r1 <- exp(dnorm(a, log = TRUE) - p1)
r3 <- exp(dnorm(b, log = TRUE) - p3)
sum_mean <- 8 * 0.97 * f + sd * (r3 - 7 * r1)
sum_var <- sd^2 * (7 * (1 - a * r1 - r1^2) + (1 + b * r3 - r3^2))
logp <- dnorm(f, log = TRUE) + 7 * p1 + p3
w <- exp(logp - max(logp))
total <- 8 * sd^2 + (8 * 0.97)^2 # the variance of the sum
expected <- sum(w * (sum_mean^2 + sum_var)) / sum(w) / total
differs(attr(s, "mdist"), expected, tol = 0.1)
