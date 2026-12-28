# N85: semList(): the parameters of the groups are mixed up if the order of
# the groups is not the same in all the data sets.

d <- HolzingerSwineford1939
rows <- order(d$school)
fit <- quiet(semList("x1 ~~ x1 \n x1 ~ 1", group = "school",
                     list(d[rows, ], d[rev(rows), ])))
# both data sets have the same rows
differs(coef(fit)[, 2], coef(fit)[, 1])
