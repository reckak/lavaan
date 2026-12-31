# N189: local sam() with equal intercepts in the groups and an estimator that is not
# ML (or missing data): the means of the factors of step 1 in the first group are not
# exactly zero, but this was ignored. The means of the second group must be the
# differences between the groups, so they do not depend on the structural part.

means <- function(line) {
  fit <- quiet(sam(paste("f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n", line),
                   HolzingerSwineford1939, group = "school", estimator = "ULS",
                   group.equal = c("loadings", "intercepts")))
  lavInspect(fit, "mean.lv")[[2]]
}
sem_means <- function() {
  # the factor scores (Bartlett) of the measurement models, in the origin of the
  # first group
  unlist(lapply(c("f =~ x1 + x2 + x3", "f =~ x4 + x5 + x6"), function(m) {
    fit <- quiet(cfa(m, HolzingerSwineford1939, group = "school",
                     estimator = "ULS",
                     group.equal = c("loadings", "intercepts")))
    diff(vapply(lavPredict(fit, method = "Bartlett"), mean, numeric(1)))
  }))
}
differs(means("g ~ f"), sem_means(), tol = 1e-04)
