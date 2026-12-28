# N104: several groups with fixed covariates: if the first group has no
# covariate, the covariates of the other groups are not used, and the
# log-likelihood depends on the order of the groups.

d <- HolzingerSwineford1939
d$g <- ifelse(d$school == "Pasteur", "P", "G")
blocks <- c(G = "group: G \n x1 ~~ x2 \n x1 ~~ x3 \n x2 ~~ x3",
            P = "group: P \n x1 ~ x7 \n x2 ~ x7 \n x3 ~ x7")
logl <- sapply(list(c("G", "P"), c("P", "G")), function(order) {
  fit <- quiet(sem(paste(blocks[order], collapse = "\n"), d, group = "g",
                   group.label = order, meanstructure = TRUE))
  as.numeric(logLik(fit))
})
differs(logl[1], logl[2], tol = 0.01)
