# tests for sam() with two-level data: several groups, missing data

library(lavaan)

near <- function(x, y, tol) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(as.numeric(x) - as.numeric(y)) < tol))
}
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
# estimates and standard errors of the regressions
slopes <- function(fit) {
  pt <- parTable(fit)
  pt <- pt[pt$op == "~" & pt$free > 0, ]
  c(pt$est, pt$se)
}
levels <- function(within, between) {
  paste("level: 1 \n fw =~ y1 + y2 + y3 \n fw ~", within,
        "\n level: 2 \n fb =~ y1 + y2 + y3 \n fb ~", between, "\n")
}

Data <- Demo.twolevel
Data$g <- ifelse(Data$cluster %% 3 == 0, "a", "b") # different sizes
Data <- Data[order(Data$g), ]

## several groups ------------------------------------------------------------

# no equality constraints: the same as separate analyses of the groups (the
# standard errors of the global approach were computed with the number of
# clusters of the first group; the local approach stopped)
model <- paste("group: a \n", levels("x1", "w1"),
               "group: b \n", levels("x1", "w1"))
for (method in c("local", "global")) {
  fit <- quiet(sam(model, Data, cluster = "cluster", group = "g",
                   se = "twostep", sam.method = method))
  one <- vapply(c("a", "b"), function(g) {
    slopes(quiet(sam(levels("x1", "w1"), Data[Data$g == g, ],
                     cluster = "cluster", se = "twostep",
                     sam.method = method)))
  }, numeric(4))
  # (within and between, per group)
  near(slopes(fit), c(one[1:2, ], one[3:4, ]), 5e-03)
}

# equal slopes: the same model as sem(), and nearly the same results
model <- paste("group: a \n", levels("s*x1", "t*w1"),
               "group: b \n", levels("s*x1", "t*w1"))
fit_sem <- quiet(sem(model, Data, cluster = "cluster", group = "g"))
for (method in c("local", "global")) {
  fit <- quiet(sam(model, Data, cluster = "cluster", group = "g",
                   sam.method = method))
  near(slopes(fit), slopes(fit_sem), 0.02)
  near(slopes(fit)[c(1, 2)], slopes(fit)[c(3, 4)], 1e-06)
}

## missing data (missing = "ml") ---------------------------------------------

# nearly the same results as sem(); some cases and one cluster have no data in
# one of the measurement blocks
set.seed(3)
miss <- Data
for (v in c("y1", "y2", "y3")) miss[[v]][sample(nrow(miss), 150)] <- NA
miss[sample(nrow(miss), 100), c("y1", "y2", "y3")] <- NA
miss[miss$cluster == 11, c("y4", "y5", "y6")] <- NA
model <- "level: 1
            fw =~ y1 + y2 + y3
            gw =~ y4 + y5 + y6
            fw ~ x1
            gw ~ x1
            fw ~~ 0*gw
          level: 2
            fb =~ y1 + y2 + y3
            gb =~ y4 + y5 + y6
            fb ~ w1
            gb ~ w1
            fb ~~ 0*gb"
fit_sem <- quiet(sem(model, miss, cluster = "cluster", missing = "ml"))
for (method in c("local", "global")) {
  fit <- quiet(sam(model, miss, cluster = "cluster", missing = "ml",
                   sam.method = method))
  near(slopes(fit), slopes(fit_sem), 0.02)
}
