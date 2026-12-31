# N185: local sam() with equal intercepts in several groups: the standard errors of
# the slopes are wrong if the equal intercepts do not fit. The expected value is the
# standard deviation in 300 bootstrap samples (0.18); se = "twostep" gives 0.16.

fit <- quiet(sam("f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n g ~ f",
                 HolzingerSwineford1939, group = "school",
                 group.equal = c("loadings", "intercepts")))
pt <- parTable(fit)
differs(pt$se[pt$op == "~"][1], 0.18, tol = 0.06)
