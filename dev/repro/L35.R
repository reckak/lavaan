# L35: conditional.x = TRUE together with group.w.free = TRUE or
# ceq.simple = TRUE: the model can not be estimated.

model <- "
  f =~ x1 + c(a, a)*x2 + c(b, b)*x3
  f ~ ageyr
"
fits <- lapply(c("none", "group.w.free", "ceq.simple"), function(option) {
  quiet(sem(model, HolzingerSwineford1939, group = "school",
            conditional.x = TRUE, group.w.free = option == "group.w.free",
            ceq.simple = option == "ceq.simple"))
})
converged <- sapply(fits, lavInspect, what = "converged")
print(converged)
if (all(converged)) {
  slope <- sapply(fits, function(fit) coef(fit)["f~ageyr"])
  differs(slope[2:3], slope[c(1, 1)], tol = 0.001)
} else {
  TRUE
}
