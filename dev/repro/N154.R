# N154: estimator = "IV" ignores the clusters if missing = "robust.two.stage",
# without a message.

d <- HolzingerSwineford1939
d$x1[1:30] <- NA
twice <- rbind(d, d)
twice$id <- rep(1:301, 2)
model <- "f =~ x1 + x2 + x3 + x4"
messages <- character(0)
se <- sapply(c(FALSE, TRUE), function(cluster) {
  args <- list(model, if (cluster) twice else d, estimator = "IV",
               missing = "robust.two.stage")
  if (cluster) args$cluster <- "id"
  fit <- withCallingHandlers(do.call(cfa, args), warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  sqrt(vcov(fit)["f=~x2", "f=~x2"])
})
# every case is there twice, in one cluster: the same standard error
cat("one row per case:", se[1], "two rows, clusters:", se[2], "\n")
se[2] / se[1] < 0.9 && !any(grepl("cluster", messages))
