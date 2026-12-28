# N108: the number is missing in the message "nacov= argument should be a list
# of length ..." (and the group in the message about a small sample for Gamma).

fails(cfa("f =~ x1 + x2 + x3", HolzingerSwineford1939, group = "school",
          estimator = "WLS", WLS.V = list(diag(9), diag(9)),
          NACOV = diag(9)), "a list of length *$")
