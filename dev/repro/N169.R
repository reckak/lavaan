# N169: local sam(): a defined parameter that uses parameters of the measurement
# part and of the structural part is 0.

fit <- quiet(sam("f =~ x1 + a*x2 + x3 \n g =~ x4 + x5 + x6 \n g ~ s*f \n ind := a*s",
                 HolzingerSwineford1939))
pt <- parTable(fit)
differs(pt$est[pt$lhs == "ind"], pt$est[pt$label == "a"] * pt$est[pt$label == "s"],
        label = "a*s")
