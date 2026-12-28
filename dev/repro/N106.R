# N106: several groups and missing = "ml" stop if two variables are never
# observed together.

d <- HolzingerSwineford1939
odd <- seq_len(nrow(d)) %% 2 == 1
d$x1[odd] <- NA
d$x2[!odd] <- NA
fails(cfa("f =~ x1 + x2 + x3 + x4 + x5", d, missing = "ml", group = "school"),
      "subscript")
