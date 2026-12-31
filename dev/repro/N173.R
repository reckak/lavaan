# N173: WLSMV with ordered and continuous indicators: a wrong solution, with
# converged = TRUE, if the continuous variables have large units (times 1000).

d <- HolzingerSwineford1939
for (v in c("x1", "x2", "x3")) d[[v]] <- as.integer(cut(d[[v]], 3))
model <- "f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6"
chisq <- sapply(c(1, 1000), function(unit) {
  d[c("x4", "x5", "x6")] <- d[c("x4", "x5", "x6")] * unit
  fit <- quiet(cfa(model, d, ordered = c("x1", "x2", "x3")))
  cat("converged:", lavInspect(fit, "converged"), "\n")
  lavInspect(fit, "test")[[1]]$stat
})
differs(chisq[2], chisq[1], tol = 0.01)
