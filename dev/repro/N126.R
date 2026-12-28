# N126: local sam(): the intercepts of the items are those for latent means of
# zero, although the covariate, and therefore the factor, has another mean.

y <- c("x1", "x2", "x3")
fit <- quiet(sam("f =~ x1 + x2 + x3 \n f ~ x7", HolzingerSwineford1939,
                 meanstructure = TRUE, se = "none"))
means <- lavInspect(fit, "implied")$mean[y]
# without restrictions of the means, they are the sample means
differs(means, colMeans(HolzingerSwineford1939[y]), tol = 0.01)
