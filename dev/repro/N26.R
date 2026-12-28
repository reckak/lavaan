# N26: lavPredict(level = 2, assemble = TRUE) with several groups gives the
# scores of the clusters to the wrong rows, or stops.

d <- Demo.twolevel
d$g <- ifelse(d$cluster %% 3 == 0, "a", "b")
model <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    fb =~ y1 + y2 + y3
"
model <- paste("group: 1", model, "group: 2", model)
fit <- quiet(cfa(model, d, cluster = "cluster", group = "g"))
# without 'assemble': the clusters of every group, in the order of the data
ref <- function() {
  scores <- lavPredict(fit, level = 2)
  id <- lapply(names(scores), function(g) unique(d$cluster[d$g == g]))
  unlist(scores)[order(unlist(id))]
}
fails(out <- lavPredict(fit, level = 2, assemble = TRUE)) ||
  differs(out$fb[order(out$cluster)], ref())
