# N186: local sam() with constraints across the groups: the scaled test in the test
# slot is not the corrected one that fitMeasures() reports.

fit <- quiet(sam("f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n g ~ f",
                 HolzingerSwineford1939, group = "school",
                 group.equal = c("loadings", "intercepts", "regressions")))
differs(lavInspect(fit, "test")[[2]]$stat, quiet(fitMeasures(fit, "chisq.scaled")),
        tol = 1e-3)
