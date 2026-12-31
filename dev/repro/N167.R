# N167: global sam() with two levels and several groups: the standard errors use the
# number of clusters of the first group, not of all groups.

d <- Demo.twolevel
d$g <- ifelse(d$cluster %% 2 == 0, "a", "b")
block <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 \n level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1"
model <- paste("group: a \n", block, "\n group: b \n", block)
se <- function(fit) {
  pe <- parameterEstimates(fit)
  pe$se[pe$op == "~"]
}
got <- se(quiet(sam(model, d, cluster = "cluster", group = "g",
                    sam.method = "global")))
want <- se(quiet(sem(model, d, cluster = "cluster", group = "g")))
differs(got / want, rep(1, 4), tol = 0.2, label = "sam/sem")
