# N128: the tests of Foldnes, Moss and Gronneberg stop the whole fit if the
# numerical integration is not precise enough (two degrees of freedom).

any(sapply(1:12, function(seed) {
  set.seed(seed)
  f <- rnorm(200)
  d <- as.data.frame(sapply(c(y1 = 1, y2 = 0.8, y3 = 0.9, y4 = 0.7),
                            function(l) l * f + rnorm(200)))
  fails(cfa("f =~ y1 + y2 + y3 + y4", d, test = "peba4"), "roundoff")
}))
