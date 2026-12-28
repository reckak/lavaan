# N11: sampling weights, missing = "ml" and a fixed covariate: an error if there
# is only one person with some missing-data pattern (and a weight above 1), and
# a wrong loglikelihood if the weights of the persons with a pattern sum to
# less than 1.

d0 <- HolzingerSwineford1939[c("x1", "x2", "x3", "ageyr")]
d0$w <- rep(c(0.8, 1.2), length.out = 301)
d0$x3[1:40] <- NA
one <- few <- d0
one$x1[2] <- NA
few$x1[41:43] <- NA
few$w[41:43] <- 0.1

bug <- sapply(list(one, few), function(d) {
  fit <- tryCatch(sem("f =~ x1 + x2 + x3 \n f ~ ageyr", d, missing = "ml",
                      sampling.weights = "w"), error = conditionMessage)
  if (is.character(fit)) {
    cat("error:", fit, "\n")
    return(TRUE)
  }
  # the weighted sum of the loglikelihoods of the persons
  mu <- as.numeric(fitted(fit)$mean)
  sigma <- unclass(fitted(fit)$cov)
  logl <- apply(d[1:4], 1, function(y) {
    i <- which(!is.na(y))
    z <- y[i] - mu[i]
    -0.5 * (length(i) * log(2 * pi) + log(det(sigma[i, i])) +
              sum(z * solve(sigma[i, i], z)))
  })
  x <- dnorm(d$ageyr, mu[4], sqrt(sigma[4, 4]), log = TRUE)
  expected <- sum(d$w * (logl - x)) * 301 / sum(d$w)
  differs(fitMeasures(fit, "logl"), expected, tol = 0.001)
})
any(bug)
