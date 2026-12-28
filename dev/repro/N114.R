# N114: sam(): the Yuan-Chan test ignores the equality constraints of the
# structural part.

d <- HolzingerSwineford1939
measurement <- "f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n h =~ x7 + x8 + x9"
structural <- c(constraint = "h ~ a*f + g \n g ~ f \n a == 0",
                fixed = "h ~ 0*f + g \n g ~ f")
stat <- sapply(structural, function(x) {
  fit <- quiet(sam(paste(measurement, x, sep = "\n"), d, sam.method = "global",
                   test = "yuan.chan"))
  fit@test$yuan.chan$stat
})
differs(stat[1], stat[2], tol = 0.01)
