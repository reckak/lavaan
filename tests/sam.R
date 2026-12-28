# tests for sam()
library(lavaan)

near <- function(x, y, tol) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(as.numeric(x) - as.numeric(y)) < tol))
}

quiet_sam <- function(...) suppressWarnings(suppressMessages(sam(...)))

## the Yuan-Chan test with equality constraints ------------------------------

# the same model: a constraint, or a fixed parameter
HS_model <- "visual =~ x1 + x2 + x3 \n textual =~ x4 + x5 + x6 \n
             speed =~ x7 + x8 + x9 \n textual ~ visual \n"
fits <- lapply(c("speed ~ textual + a*visual \n a == 0",
                 "speed ~ textual + 0*visual"), function(path) {
  quiet_sam(paste(HS_model, path), HolzingerSwineford1939,
            sam.method = "global", se = "none")
})
near(fits[[1]]@test$yuan.chan$stat, fits[[2]]@test$yuan.chan$stat, 1e-03)
