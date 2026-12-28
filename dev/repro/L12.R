# L12: parallel = "snow" fails if lavaan was loaded with lib.loc, and another
# version (or none) is on the default library path.

d <- HolzingerSwineford1939[paste0("x", 1:3)]
d[] <- lapply(d, function(x) 1 + (x > median(x)))
fit <- cfa("f =~ x1 + x2 + x3", d, ordered = TRUE)

# the new processes only know the default library
libs <- Sys.getenv("R_LIBS")
Sys.unsetenv("R_LIBS")
result <- tryCatch(
  lavPredict(fit, parallel = "snow", ncpus = 2),
  error = function(e) conditionMessage(e)
)
Sys.setenv(R_LIBS = libs)
if (is.character(result)) {
  cat("error:", result, "\n")
  TRUE
} else {
  differs(result, lavPredict(fit), tol = 1e-8)
}
