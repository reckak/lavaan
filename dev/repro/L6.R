# L6: an unknown optim_method gives a technical error ("... is not TRUE"),
# instead of a message that says what is allowed.

d <- HolzingerSwineford1939[paste0("x", 1:3)]
d[] <- lapply(d, function(x) 1 + (x > median(x)))
fit <- cfa("f =~ x1 + x2 + x3", d, ordered = TRUE)
fails(lavPredict(fit, optim_method = "abc"), "is not TRUE")
