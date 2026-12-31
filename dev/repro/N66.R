# N66: lavInspect() stops with an obscure message for two-level models with
# conditional.x = TRUE ("gamma", "sampstat.nacov", "wls.obs"), or with several
# groups ("wls.obs").

model <- "
  level: 1
    fw =~ y1 + y2 + y3
    fw ~ x1
  level: 2
    fb =~ y1 + y2 + y3
    fb ~ w1
"
fit <- sem(model, Demo.twolevel, cluster = "cluster", conditional.x = TRUE)
one <- any(sapply(c("gamma", "sampstat.nacov", "wls.obs"), function(what) {
  fails(lavInspect(fit, what))
}))
Data <- transform(Demo.twolevel, g = cluster %% 2)
block <- "  level: 1 \n fw =~ y1 + y2 + y3 \n level: 2 \n fb =~ y1 + y2 + y3 \n"
fit <- quiet(sem(paste("group: 0 \n", block, "group: 1 \n", block), Data,
                 cluster = "cluster", group = "g", se = "none", test = "none"))
one || fails(lavInspect(fit, "wls.obs"))
