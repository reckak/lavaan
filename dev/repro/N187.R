# N187: local sam(): a free mean of a factor in the syntax (with a fixed intercept
# of an item) is the same model, but it has one degree of freedom more.

model <- "f =~ x1 + x2 + x3 \n x9 ~ f + ageyr"
df <- function(m) {
  fitMeasures(quiet(sam(m, HolzingerSwineford1939, meanstructure = TRUE)), "df")
}
differs(df(paste(model, "\n x1 ~ 0*1 \n f ~ 1")), df(model))
