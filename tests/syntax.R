# tests for the arguments of the fitting functions: the order of the names in
# a covariance, the names and the order of the groups, update()
library(lavaan)

near <- function(x, y, tol) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(as.numeric(x) - as.numeric(y)) < tol))
}

# the message of the error or warning
message_of <- function(expr) {
  msg <- tryCatch({
    expr
    ""
  }, error = conditionMessage, warning = conditionMessage)
  gsub("\\s+", " ", msg)
}

HS <- HolzingerSwineford1939
HS$g <- ifelse(HS$school == "Pasteur", "P", "G")
n <- nrow(HS)
y <- paste0("x", 1:4)

## a ~~ b and b ~~ a are the same parameter ---------------------------------

# the residual covariance of two regressions: a saturated model, and the
# likelihood ratio test of a covariance of zero
res <- residuals(lm(cbind(x1, x2) ~ ageyr, HS))
own_cov <- crossprod(res)[1, 2] / n
own_chisq <- -n * log(1 - cor(res)[1, 2]^2)
for (path in c("x1 + x2 ~ ageyr \n", "x2 + x1 ~ ageyr \n")) {
  for (pair in c("", "x1 ~~ x2", "x2 ~~ x1", "x1 ~~ a*x2", "x2 ~~ a*x1")) {
    fit <- sem(paste(path, pair), HS)
    near(fitMeasures(fit, c("npar", "df")), c(5, 0), 1e-08)
    est <- parTable(fit)$est[parTable(fit)$op == "~~" &
                               parTable(fit)$lhs != parTable(fit)$rhs]
    near(est, own_cov, 1e-04)
  }
  for (pair in c("x1 ~~ 0*x2", "x2 ~~ 0*x1")) {
    fit <- sem(paste(path, pair), HS)
    near(fitMeasures(fit, c("chisq", "df")), c(own_chisq, 1), 1e-03)
  }
}
# no pair twice: latent and observed variables, covariates, groups, and levels
unique_pairs <- function(pt) {
  k <- pt$op == "~~"
  key <- paste(pmin(pt$lhs, pt$rhs), pmax(pt$lhs, pt$rhs), pt$block)[k]
  stopifnot(any(k), !anyDuplicated(key))
}
factors <- "f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n h =~ x7 + x8 + x9 \n"
pairs <- c("g ~~ f \n h ~~ f \n h ~~ g", "h + g ~ ageyr \n g ~~ h",
           "h + g ~ ageyr + sex \n sex ~~ ageyr")
two <- "group: 1 \n x1 + x2 ~ x3 \n x1 ~~ x2 \n
        group: 2 \n x2 + x1 ~ x3 \n x1 ~~ x2 \n"
for (model in c(paste(factors, pairs), two)) {
  unique_pairs(lavaanify(model, auto = TRUE, model.type = "sem",
                         fixed.x = FALSE, ngroups = 1 + (model == two)))
}
level <- "level: 1 \n y1 + y2 + y3 ~ x1 \n level: 2 \n"
between <- c("y1 + y2 + y3 ~ w1", "y3 + y2 + y1 ~ w1",
             "y3 + y2 + y1 ~ w1 \n y1 ~~ y2 \n y1 ~~ y3")
fits <- lapply(paste(level, between), sem, data = Demo.twolevel,
               cluster = "cluster", se = "none")
for (fit in fits) {
  unique_pairs(parTable(fit))
  near(fitMeasures(fit, c("npar", "df", "logl")),
       fitMeasures(fits[[1]], c("npar", "df", "logl")), 1e-03)
}
# both orders in the syntax: still a duplicate
msg <- message_of(sem("x1 + x2 ~ ageyr \n x1 ~~ x2 \n x2 ~~ x1", HS))
stopifnot(grepl("duplicate", msg))

## lavaanList(): the groups have the same order in all data sets ------------

model <- "f =~ x1 + x2 + x3"
first <- HS[order(HS$g), ]
other <- first[n:1, ]
direct <- function(data, label, ...) {
  coef(cfa(model, data, group = "g", group.label = label, ...))
}
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
lists <- list(first, other[-(1:20), ], first[-(1:20), ])
for (label in list(NULL, c("P", "G"))) {
  fit <- quiet(do.call(cfaList, c(list(model, lists, group = "g"),
                                  if (!is.null(label)) {
                                    list(group.label = label)
                                  })))
  if (is.null(label)) label <- c("G", "P")
  near(coef(fit), sapply(lists, direct, label = label), 1e-04)
}
fit <- quiet(lavaanList(model, lists, cmd = "sem", group = "g",
                        group.equal = "loadings"))
near(coef(fit), sapply(lists, direct, label = c("G", "P"),
                       group.equal = "loadings"), 1e-04)
# different models for the groups
blocks <- "group: P \n f =~ x1 + x2 + x3 \n group: G \n f =~ x4 + x5 + x6 \n"
fit <- quiet(cfaList(blocks, lists, group = "g"))
near(coef(fit), sapply(lists, function(data) {
  coef(cfa(blocks, data, group = "g", group.label = c("G", "P")))
}), 1e-04)
# a data set with other groups is not used; missing values are no group
absent <- transform(other, g = "P")
extra <- other
extra$g[1:40] <- "X"
unknown <- other
unknown$g[1:3] <- NA
fit <- quiet(cfaList(model, list(first, absent, extra, unknown), group = "g"))
stopifnot(fit@meta$ok == c(TRUE, FALSE, FALSE, TRUE))
near(coef(fit)[, 4], direct(unknown[-(1:3), ], c("G", "P")), 1e-04)
