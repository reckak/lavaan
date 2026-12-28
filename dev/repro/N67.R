# N67: if a function is called as get("modindices")(...), a warning of this
# function ends in the error "the condition has length > 1".

fit <- cfa("f =~ x1 + x2 + x3", HolzingerSwineford1939, orthogonal = TRUE)
fit@optim$converged <- FALSE # modindices() warns about this
stopifnot(warns(modindices(fit), "converge"))
fails(get("modindices")(fit), "length > 1")
