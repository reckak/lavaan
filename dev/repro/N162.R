# N162: sam(): the covariances of the estimates of both steps are stored as zero in
# vcov(): a test that needs both is wrong.

fit <- quiet(sam("f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n g ~ f",
                 HolzingerSwineford1939))
one <- quiet(sem("f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n g ~ f",
                 HolzingerSwineford1939))
pair <- c("f=~x2", "g~f")
r <- sapply(list(sam = fit, sem = one), function(x) {
  v <- vcov(x)[pair, pair]
  v[1, 2] / sqrt(v[1, 1] * v[2, 2])
})
print(r)
r[["sam"]] == 0 && abs(r[["sem"]]) > 0.05
