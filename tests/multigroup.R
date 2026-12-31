# tests for multiple groups: without constraints across the groups, the results
# of a multiple-group model are those of the separate models for each group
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

## group: blocks are matched with the groups by label -----------------------

set.seed(1)
n <- 360
f <- rnorm(n)
Data <- data.frame(x1 = 2 * f + 2 * rnorm(n), x2 = f + rnorm(n),
                   x3 = f + rnorm(n), x4 = f + rnorm(n))
pos <- rep_len(c(1, 2, 3, 3, 2, 3), n)

# a different model (and different variables) for each group
body <- c("f =~ x1 + x2 + x3 \n x1 ~~ 5*x1 \n x2 ~~ a*x2 \n",
          "f =~ x1 + x2 + x3 + x4 \n x1 ~~ 3*x1 \n x2 ~~ b*x2 \n",
          "f =~ x1 + x2 + x4 \n f ~~ 4*f \n")
blocks <- function(label, order, model = body) {
  paste0("group: ", label[order], "\n", model[order], collapse = "")
}
single <- lapply(1:3, function(g) cfa(body[g], Data[pos == g, ],
                                      meanstructure = TRUE))
single_est <- unlist(lapply(single, function(fit) parTable(fit)$est))
single_chisq <- sapply(single, fitMeasures, "chisq")

# the groups are in the order of the data
labels <- list(c("P", "G", "A"), c(3, 1, 2), c(7, 5, 12), c(1, 0, 2))
for (label in labels) {
  Data$g <- label[pos]
  pt <- NULL
  for (order in list(1:3, c(3, 1, 2))) {
    fit <- cfa(blocks(label, order), Data, group = "g")
    stopifnot(lavInspect(fit, "group.label") == label)
    near(parTable(fit)$est, single_est, 1e-03)
    near(fit@test$standard$stat.group, single_chisq, 1e-04)
    near(fitMeasures(fit, "df"), sum(sapply(single, fitMeasures, "df")), 1e-08)
    # the order of the blocks does not matter
    if (is.null(pt)) pt <- parTable(fit)
    stopifnot(all.equal(parTable(fit), pt))
  }
  # the parameter table, and data with another order of the groups
  near(coef(cfa(parTable(fit), Data, group = "g")), coef(fit), 1e-03)
  other <- cfa(blocks(label, order), Data[order(-pos), ], group = "g")
  stopifnot(lavInspect(other, "group.label") == rev(label))
  near(other@test$standard$stat.group, rev(single_chisq), 1e-04)
  near(lavPredict(other, newdata = Data)[[as.character(label[1])]],
       lavPredict(single[[1]]), 1e-03)
}
refit <- cfa(parTable(fit), Data[order(-pos), ], group = "g")
near(refit@test$standard$stat.group, rev(single_chisq), 1e-04)

# group_label (all groups, or a subset), sample statistics, quoted labels
Data$g <- c("P", "G", "Grant-White")[pos]
quoted <- c("P", "G", "\"Grant-White\"")
fit <- cfa(blocks(quoted, c(2, 3, 1)), Data, group = "g",
           group.label = c("G", "P", "Grant-White"))
near(fit@test$standard$stat.group, single_chisq[c(2, 1, 3)], 1e-04)
fit <- cfa(blocks(quoted, 1:2), Data, group = "g", group.label = c("G", "P"))
near(fit@test$standard$stat.group, single_chisq[2:1], 1e-04)
fit <- cfa(blocks(quoted, c(2, 3, 1)), Data, group = "g", parser = "old")
near(fit@test$standard$stat.group, single_chisq, 1e-04)
split_data <- split(Data[1:4], Data$g)[c("G", "P", "Grant-White")]
fit <- cfa(blocks(quoted, 3:1), sample.cov = lapply(split_data, cov),
           sample.mean = lapply(split_data, colMeans),
           sample.nobs = sapply(split_data, nrow))
near(fit@test$standard$stat.group, single_chisq[c(2, 1, 3)], 1e-04)

# no labels of the data: the order of the blocks is used
for (label in list(1:3, c("u", "v", "w"))) {
  msg <- message_of(cfa(blocks(label, 1:3), Data, group = "g"))
  stopifnot(grepl("order of the groups was used.*\"u\".*\"P\"", msg) ==
              is.character(label))
  fit <- suppressWarnings(cfa(blocks(label, 1:3), Data, group = "g"))
  near(fit@test$standard$stat.group, single_chisq, 1e-04)
}
# only some of the labels
msg <- message_of(cfa(blocks(c("P", "v", "G"), 1:3), Data, group = "g"))
stopifnot(grepl("do not match.*\"P\", \"v\", \"G\".*\"P\", \"G\", ", msg))
msg <- message_of(cfa(blocks(c("P", "G"), 1:2), Data, group = "g"))
stopifnot(grepl("do not match", msg))
# no data: the order of the blocks; the numbers are the positions
model <- paste0("f =~ x1 + x2 + x3 \n f ~~ ", c(9, 1), "*f \n")
sim <- simulateData(blocks(c("P", "G"), 1:2, model), sample.nobs = c(400, 400))
stopifnot(unique(sim$group) == 1:2,
          var(sim$x1[sim$group == 1]) > 2 * var(sim$x1[sim$group == 2]))

# equality constraints across groups, and functions that compare the groups:
# the labels do not matter
Data$g <- c("b", "a", "a")[pos]
Data$g2 <- c(2, 1, 1)[pos]
Data$g3 <- c(5, 7, 7)[pos]
model <- "f =~ x1 + x2 + x3 + x4 \n"
args <- list(group.equal = c("loadings", "residuals"),
             group.partial = "x1~~x1")
fit <- do.call(cfa, c(list(model, Data, group = "g"), args))
aligned <- cfa(model, Data, group = "g", alignment = "fixed", std.lv = TRUE)
for (label in list(c("a", "b"), 1:2, c(7, 5))) {
  group <- c(a = "g", "1" = "g2", "7" = "g3")[[as.character(label[1])]]
  syntax <- blocks(label, 1:2, rep(model, 2))
  other <- do.call(cfa, c(list(syntax, Data, group = group), args))
  near(fitMeasures(other, c("chisq", "df")), fitMeasures(fit, c("chisq", "df")),
       1e-04)
  near(unlist(lavCompareGroups(other)), unlist(lavCompareGroups(fit)), 1e-04)
  other <- cfa(syntax, Data, group = group, alignment = "fixed", std.lv = TRUE)
  near(coef(other), coef(aligned), 1e-03)
  # the exported syntax
  syntax <- blocks(label, 1:2, body[1:2])
  other <- cfa(syntax, Data, group = group)
  syntax <- paste(unlist(lavExport(other, "lavaan", export = FALSE)),
                  collapse = "\n")
  near(cfa(syntax, Data, group = group)@test$standard$stat.group,
       other@test$standard$stat.group, 1e-04)
}

# two-level models, ordered data, sam()
Data2 <- Demo.twolevel[Demo.twolevel$cluster <= 100, ]
second <- Data2$cluster %% 2 == 0
Data2$g <- ifelse(second, 1, 2)
model <- c("level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 + x2 \n
            level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1 \n",
           "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 \n
            level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w2 \n")
fit <- sem(blocks(2:1, 2:1, model), Data2, group = "g", cluster = "cluster",
           fit.by.level = FALSE, se = "none")
single <- lapply(1:2, function(g) {
  sem(model[g], Data2[Data2$g == 3 - g, ], cluster = "cluster",
      fit.by.level = FALSE, se = "none")
})
near(coef(fit), unlist(lapply(single, coef)), 1e-03)

Data[1:4] <- lapply(Data[1:4], function(x) findInterval(x, c(-1, 1)))
model <- c("f =~ x1 + x2 + x3 \n x1 | 0*t1 + t2 \n",
           "f =~ x1 + x2 + x3 + x4 \n x4 | t1 + 0.5*t2 \n")
single <- lapply(1:2, function(g) {
  cfa(model[g], Data[Data$g == c("b", "a")[g], ], ordered = TRUE)
})
fit <- cfa(blocks(c("b", "a"), 2:1, model), Data, group = "g", ordered = TRUE)
near(coef(fit), unlist(lapply(single, coef)), 1e-03)

model <- c("f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n f2 ~ f1 \n",
           "f1 =~ x1 + x3 + x2 \n f2 =~ x4 + x5 + x6 \n f2 ~ 0.3*f1 \n")
sam_se <- function(fit) sqrt(diag(vcov(fit)))
schools <- c("Pasteur", "Grant-White")
single <- lapply(1:2, function(g) {
  sam(model[g], HolzingerSwineford1939[HolzingerSwineford1939$school ==
                                         schools[g], ], meanstructure = TRUE)
})
fit <- sam(blocks(dQuote(schools, FALSE), 2:1, model), HolzingerSwineford1939,
           group = "school")
near(coef(fit), unlist(lapply(single, coef)), 1e-03)
near(sam_se(fit), unlist(lapply(single, sam_se)), 1e-03)

# standard errors with a correction for small samples (per equation)
HS <- HolzingerSwineford1939
HS$g <- ifelse(HS$school == "Pasteur", 7, 5)
model <- c("x1 ~ x2 + x3 \n x4 ~ x1 \n", "x1 ~ x2 \n x4 ~ x1 + x5 \n")
fit <- sem(blocks(c(7, 5), 2:1, model), HS, group = "g", estimator = "MLR",
           information.meat.hc = "HC3")
single <- lapply(1:2, function(g) {
  sem(model[g], HS[HS$g == c(7, 5)[g], ], estimator = "MLR",
      information.meat.hc = "HC3", meanstructure = TRUE)
})
near(sam_se(fit), unlist(lapply(single, sam_se)), 1e-06)

# groups of a different size: with the divisor n - 1 for every group, the
# weights of the groups are (n_g - 1) / (N - G)
rows <- list(1:206, 1:156, 157:206)
for (args in list(list(estimator = "GLS"), list(likelihood = "wishart"),
                  list(likelihood = "wishart", estimator = "MLR"))) {
  fits <- lapply(rows, function(i) {
    do.call(cfa, c(list("f =~ x4 + x5 + x6 + x1", HS[i, ], group = "g",
                        meanstructure = TRUE), args))
  })
  near(coef(fits[[1]]), c(coef(fits[[2]]), coef(fits[[3]])), 1e-03)
  near(sqrt(diag(vcov(fits[[1]]))),
       c(sqrt(diag(vcov(fits[[2]]))), sqrt(diag(vcov(fits[[3]])))), 1e-03)
  near(fits[[1]]@test$standard$stat,
       fits[[2]]@test$standard$stat + fits[[3]]@test$standard$stat, 1e-03)
}

## two-level models: the levels of a group do not depend on the other groups --

two_level <- function(within, between) {
  paste("level: 1 \n fw =~ y1 + y2 + y3 \n", within,
        "\n level: 2 \n fb =~ y1 + y2 + y3 \n", between, "\n")
}
# the sum of the results of the separate models (also of the fit measures for a
# single level, if by_level = TRUE)
sum_check <- function(model, data, ..., by_level = FALSE) {
  fit_model <- function(model, data, ...) {
    sem(model, data, cluster = "cluster", fit.by.level = by_level, se = "none",
        ...)
  }
  results <- function(fit) {
    fitMeasures(fit, c("chisq", "df", "baseline.chisq", "baseline.df", "npar",
                       "logl", "unrestricted.logl"))
  }
  label <- names(model)
  single <- lapply(label, function(g) {
    fit_model(model[g], data[data$g == g, ], ...)
  })
  data <- data[data$g %in% label, ]
  fit <- fit_model(blocks(label, seq_along(model), model), data, group = "g",
                   ...)
  near(results(fit), rowSums(sapply(single, results)), 5e-03)
  near(fit@test$standard$stat.group[match(label, unique(data$g))],
       sapply(single, fitMeasures, "chisq"), 5e-03)
  for (l in if (by_level) 1:2) {
    level_sum <- function(measures) {
      rowSums(sapply(single, fitMeasures, measures, level = l))
    }
    measures <- c("chisq", "df", "baseline.df")
    near(fitMeasures(fit, measures, level = l), level_sum(measures), 5e-03)
    near(fitMeasures(fit, "cfi", level = l),
         1 - max(diff(-level_sum(c("chisq", "df"))), 0) /
           -diff(level_sum(c("baseline.chisq", "baseline.df"))), 1e-03)
  }
}
Data2$g <- c("a", "b", "c")[1 + Data2$cluster %% 3]
same <- two_level("fw ~ x1", "fb ~ w1")
# x1 at both levels, or at level 1 only
split_x <- c(a = two_level("fw ~ x1 + x2", "fb ~ w1 + x1"), b = same)
# y4 at level 1 only, or at both levels; w2 is a dependent variable
split_y <- c(a = two_level("fw ~ x1 \n y4 ~ x2", "fb ~ w2"),
             b = two_level("y4 ~ fw + x1", "y4 ~ fb \n w2 ~ w1"),
             c = same)
sum_check(c(a = same, b = same), Data2, fixed.x = FALSE)
sum_check(split_x, Data2, fixed.x = FALSE, by_level = TRUE)
sum_check(split_x, Data2, conditional.x = TRUE)
sum_check(split_y, Data2, fixed.x = FALSE)

## fit measures for a single level: the other level is saturated -------------

set.seed(12)
size <- rep(c(5, 8, 11), 20)
j <- rep(seq_along(size), size)
between <- function(x) x[j]
w <- rnorm(60, 5)
v <- rnorm(60, -3)
x_b <- 3 + 0.5 * (w - 5) + rnorm(60)
f_b <- 0.5 * x_b + 0.4 * w + rnorm(60, 0, 0.6)
z <- rnorm(length(j), 4)
x_w <- 0.6 * (z - 4) + rnorm(length(j))
f_w <- 0.5 * x_w + 0.3 * z + rnorm(length(j))
Data3 <- data.frame(cluster = j, w = between(w), v = between(v), z,
                    x = between(x_b) + x_w, yb = between(f_b + rnorm(60)))
for (i in 1:3) {
  # y1 has no residual variance at the between level; a cross-loading
  Data3[[paste0("y", i)]] <- between(f_b + rnorm(60, 0, 0.3 * (i > 1))) +
    f_w + 0.2 * (i == 2) * z + 0.2 * between(w) * (i == 3) +
    rnorm(length(j), 0, 0.8)
}
# a saturated level: the covariance matrix is LL' (it can not be indefinite)
saturated <- function(y, level) {
  s <- paste0("s", level, seq_along(y))
  loadings <- sapply(seq_along(y), function(i) {
    paste(s[i], "=~", paste0("NA*", y[i:length(y)], collapse = " + "))
  })
  pairs <- combn(s, 2)
  paste(c("", loadings, paste(s, "~~ 1*", s), paste(y, "~~ 0*", y),
          paste(pairs[1, ], "~~ 0*", pairs[2, ]), ""), collapse = "\n")
}
# the likelihood ratio test of a model with one saturated level
level_check <- function(within, between, y1, y2, data = Data3, ...) {
  within <- paste("fw =~ y1 + y2 + y3 \n", within)
  between <- paste("fb =~ y1 + y2 + y3 \n", between)
  fit_model <- function(within, between, ...) {
    sem(paste("level: 1 \n", within, "\n level: 2 \n", between), data,
        cluster = "cluster", se = "none", ...)
  }
  fit <- suppressWarnings(fit_model(within, between, ...))
  other <- list(fit_model(within, saturated(y2, 2), fixed.x = FALSE,
                          baseline = FALSE, fit.by.level = FALSE),
                fit_model(saturated(y1, 1), between, fixed.x = FALSE,
                          baseline = FALSE, fit.by.level = FALSE))
  other <- sapply(other, fitMeasures, c("chisq", "df"))
  result <- sapply(1:2, function(l) {
    fitMeasures(fit, c("chisq", "df"), level = l)
  })
  near(result, other, 2e-03)
  # not larger than the test statistic for both levels
  stopifnot(result[1, ] < fitMeasures(fit, "chisq") + 1e-03)
  result
}
y <- c("y1", "y2", "y3")
# x is a dependent variable at level 1, and a covariate at level 2; the same
# model, if x is regressed on the other covariates at level 2
result <- level_check("fw ~ x + z \n x ~ z", "fb ~ v + x + w \n yb ~ fb + x",
                      c(y, "x", "z"), c(y, "x", "yb", "v", "w"),
                      fixed.x = FALSE)
fit <- suppressWarnings(sem(two_level("fw ~ x + z \n x ~ z",
                                      "fb ~ v + x + w \n yb ~ fb + x \n
                                       x ~ v + w"),
                            Data3, cluster = "cluster", fixed.x = FALSE,
                            se = "none"))
for (l in 1:2) {
  near(fitMeasures(fit, c("chisq", "df"), level = l), result[, l], 1e-03)
}
# covariates at both levels, and at a single level
level_check("fw ~ x + z", "fb ~ w + x", c(y, "x", "z"),
            c(y, "x", "w"), fixed.x = FALSE)
level_check("fw ~ z", "fb ~ w", c(y, "z"), c(y, "w"), fixed.x = TRUE)
# the four variables have the same values at the between level: the covariance
# matrix of the saturated level is singular, but it is never indefinite
set.seed(2)
j <- rep(1:40, 5)
u <- rnorm(40, 0, 0.7)
f <- rnorm(200)
g <- rnorm(200)
Data4 <- data.frame(cluster = j)
for (i in 1:4) {
  Data4[[paste0("y", i)]] <- u[j] + c(1, 0.8, 0.9, 0.7)[i] * f +
    (i < 3) * 0.5 * g + rnorm(200, 0, 0.8)
}
within <- "level: 1 \n fw =~ y1 + y2 + y3 + y4 \n level: 2 \n"
fit <- suppressWarnings(sem(paste(within, "
  y1 ~~ y1 + y2 + 0*y3 + 0*y4 \n y2 ~~ y2 + 0*y3 + 0*y4 \n y3 ~~ y3 + y4
  y4 ~~ y4"), Data4, cluster = "cluster", se = "none"))
other <- suppressWarnings(sem(paste(within, saturated(c(y, "y4"), 2)), Data4,
                              cluster = "cluster", se = "none",
                              baseline = FALSE, fit.by.level = FALSE))
result <- fitMeasures(fit, "chisq", level = 1)
near(result, fitMeasures(other, "chisq"), 0.01)
stopifnot(result > 3)
