# N107: two-level models with several groups and h1.missing.method = "fiml": the
# moments of the first group and the total log-likelihood are used for every
# group.

d <- Demo.twolevel[Demo.twolevel$cluster <= 100, ]
d$g <- ifelse(d$cluster %% 2 == 1, "a", "b")
d$y1[seq(1, nrow(d), 60)] <- NA
levels <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    fb =~ y1 + y2 + y3
"
model <- paste("group: a", levels, "group: b", levels, sep = "\n")
h1 <- sapply(c("em", "fiml"), function(method) {
  fit <- quiet(sem(model, d, cluster = "cluster", group = "g",
                   group.label = c("a", "b"), missing = "ml", se = "none",
                   h1.missing.method = method, baseline = FALSE))
  fitMeasures(fit, "unrestricted.logl")
})
differs(h1[[2]], h1[[1]], tol = 0.5)
