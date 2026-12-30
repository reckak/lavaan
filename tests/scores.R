# tests for lavScores(): the scores are compared with numerical derivatives of
# the casewise loglikelihood (computed without lavaan), or with the scores of a
# separate model per group
library(lavaan)

near <- function(x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)),
            all(is.finite(y)), all(abs(x - y) < tol))
}

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

set.seed(1)
Data <- HolzingerSwineford1939[sample(301), ] # the groups are mixed
Data$x1[c(5, 100, 200)] <- NA
Data$school <- as.character(Data$school)
Data$third <- ifelse(Data$agemo > 6, "Third", Data$school)

## some of the groups, in any order -----------------------------------------

# casewise loglikelihood of the observed values of the one-factor model;
# par: two loadings, the residual variances, the factor variance, the means
one_factor <- "f =~ x1 + x2 + x3"
casewise <- function(par, y) {
  lambda <- c(1, par[1:2])
  sigma <- par[6] * tcrossprod(lambda) + diag(par[3:5])
  apply(as.matrix(y), 1L, function(row) {
    o <- which(!is.na(row))
    r <- row[o] - par[6 + o]
    s <- sigma[o, o, drop = FALSE]
    -0.5 * (length(o) * log(2 * pi) + log(det(s)) + sum(r * solve(s, r)))
  })
}
derivatives <- function(par, y, h = 1e-4) {
  sapply(seq_along(par), function(j) {
    e <- replace(numeric(length(par)), j, h)
    (casewise(par + e, y) - casewise(par - e, y)) / (2 * h)
  })
}

check_groups <- function(group, labels, missing) {
  fit <- cfa(one_factor, Data, group = group, group.label = labels,
             missing = missing)
  rows <- which(Data[[group]] %in% labels)
  scores <- lavScores(fit)
  stopifnot(nrow(scores) == length(rows))
  near(colSums(scores, na.rm = TRUE), numeric(ncol(scores)), 0.02)
  y <- Data[rows, c("x1", "x2", "x3")]
  # listwise deletion: the rows of the deleted cases are NA
  used <- missing == "ml" | complete.cases(y)
  stopifnot(all(is.na(scores[!used, ])))
  for (g in seq_along(labels)) {
    par <- (g - 1) * 9 + 1:9
    own <- Data[[group]][rows] == labels[g]
    near(scores[own & used, par],
         derivatives(coef(fit)[par], y[own & used, ]), 1e-5)
    stopifnot(all(abs(scores[!own & used, par]) < 1e-12))
  }
}
for (missing in c("listwise", "ml")) {
  check_groups("school", "Grant-White", missing)
  check_groups("school", "Pasteur", missing)
  check_groups("school", c("Grant-White", "Pasteur"), missing)
  check_groups("school", c("Pasteur", "Grant-White"), missing)
  check_groups("third", c("Third", "Pasteur"), missing)
}

# standard errors that use the scores: as for the data of these groups
some <- Data[Data$school == "Grant-White", ]
for (args in list(
  list(estimator = "MLR", information.meat.hc = "HC3"),
  list(se = "bootstrap", bootstrap = 10, iseed = 1,
       bootstrap.args = list(method = "ij"))
)) {
  fit1 <- quiet(do.call("cfa", c(list(one_factor, Data, group = "school",
                                      group.label = "Grant-White"), args)))
  fit2 <- quiet(do.call("cfa", c(list(one_factor, some, group = "school"),
                                 args)))
  near(vcov(fit1), vcov(fit2), 1e-6)
}

## ordered data, estimator = "WLS" ------------------------------------------

# several groups: the scores of separate models (also if the groups have other
# variables, in another order, with another number of categories); a case that
# was deleted has no scores, and does not change those of the others
Ordered <- Data
Ordered$x1 <- cut(Ordered$x1, 4, labels = FALSE)
Ordered$x2 <- cut(Ordered$x2, 3, labels = FALSE)
Ordered$x3 <- cut(Ordered$x3, 2, labels = FALSE)
Ordered$x4 <- cut(Ordered$x4, 3, labels = FALSE)
Ordered$g <- ifelse(Data$school == "Pasteur", "a", "b")
labels <- c("a", "b")
check_ordered <- function(models) {
  fit <- quiet(cfa(paste0("group: ", labels, "\n", models, collapse = "\n"),
                   Ordered, group = "g", group.label = labels,
                   estimator = "WLS", ordered = paste0("x", 1:4)))
  scores <- lavScores(fit)
  stopifnot(nrow(scores) == nrow(Ordered))
  start <- 0
  for (g in 1:2) {
    own <- which(Ordered$g == labels[g] &
                   complete.cases(Ordered[lavNames(fit, block = g)]))
    single <- quiet(cfa(models[g], Ordered[own, ], estimator = "WLS",
                        ordered = paste0("x", 1:4)))
    par <- start + seq_along(coef(single))
    # (the weight of a group is n_g - 1)
    nobs <- lavInspect(fit, "nobs")
    w_g <- (nobs[g] - 1) / (sum(nobs) - 2) / (nobs[g] / sum(nobs))
    near(scores[own, par], w_g * lavScores(single), 1e-4)
    stopifnot(all(abs(scores[own, -par]) < 1e-10))
    start <- max(par)
  }
  stopifnot(sum(is.na(scores[, 1])) == sum(is.na(Ordered$x1)))
}
check_ordered(rep("f =~ x1 + x2 + x3 + x4", 2))
check_ordered(c("f =~ x1 + x2 + x3 + x4", "f =~ x4 + x3 + x1"))
