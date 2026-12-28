# N62: two-level models with several groups and fixed.x = FALSE: the degrees
# of freedom are too small if a covariate is part of one level only.

d <- Demo.twolevel
d$g <- ifelse(d$cluster %% 2 == 1, "a", "b")
model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1
"
both <- quiet(sem(paste("group: a", model, "group: b", model, sep = "\n"), d,
                  group = "g", group.label = c("a", "b"), cluster = "cluster",
                  fixed.x = FALSE))
# without constraints, this is the same as two separate models
separate <- lapply(c("a", "b"), function(g) {
  quiet(sem(model, d[d$g == g, ], cluster = "cluster", fixed.x = FALSE))
})
what <- c("df", "chisq")
differs(fitMeasures(both, what),
        rowSums(sapply(separate, fitMeasures, what)), tol = 0.01)
