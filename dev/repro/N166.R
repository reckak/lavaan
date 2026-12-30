# N166: lavTestLRT() stops if the models are given as long expressions (or as
# objects, with do.call()): the text of an expression can have several lines, but
# it is used as one name.

d <- HolzingerSwineford1939
compare <- function() {
  lavTestLRT(cfa("f =~ x1 + x2 + x3 + x4", data = d, estimator = "ML",
                 meanstructure = TRUE, std.lv = FALSE),
             cfa("f =~ x1 + a*x2 + a*x3 + x4", data = d, estimator = "ML",
                 meanstructure = TRUE, std.lv = FALSE))
}
fails(compare(), "names")
