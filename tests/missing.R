# tests for missing data: the results are compared with an independent
# computation (that does not use any lavaan code), with a fit to other data that
# should give the same results, or with separate models per group
library(lavaan)

near <- function(x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)),
            all(is.finite(y)), all(abs(x - y) < tol))
}

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

# casewise loglikelihood of the observed values, for a normal distribution
ref_logl <- function(y, mu, sigma) {
  y <- as.matrix(y)
  apply(y, 1L, function(row) {
    o <- which(!is.na(row))
    if (length(o) == 0L) return(0)
    r <- row[o] - mu[o]
    s <- sigma[o, o, drop = FALSE]
    -0.5 * (length(o) * log(2 * pi) + log(det(s)) + sum(r * solve(s, r)))
  })
}

# numerical first derivatives (one column per parameter)
ref_grad <- function(fun, par, h = 1e-4) {
  sapply(seq_along(par), function(j) {
    e <- replace(numeric(length(par)), j, h)
    (8 * (fun(par + e) - fun(par - e)) -
       (fun(par + 2 * e) - fun(par - 2 * e))) / (12 * h)
  })
}

# the results of two fits are the same
same <- function(fit1, fit2, tol = 1e-4,
                 measures = c("chisq", "df", "logl", "unrestricted.logl", "bic",
                              "ntotal", "cfi", "rmsea", "srmr")) {
  near(coef(fit1), coef(fit2), tol)
  near(sqrt(diag(vcov(fit1))), sqrt(diag(vcov(fit2))), tol)
  if (length(measures) > 0L) {
    near(fitMeasures(fit1, measures), fitMeasures(fit2, measures), 10 * tol)
  }
}

## data --------------------------------------------------------------------

set.seed(1)
n <- 240
x <- rnorm(n)
f <- 0.5 * x + rnorm(n)
Data <- data.frame(
  x = x,
  y1 = 1 + f + rnorm(n),
  y2 = 2 + 0.8 * f + rexp(n),
  y3 = 0.7 * f + rnorm(n),
  y4 = -1 + 0.6 * f + rnorm(n),
  g = rep(c("a", "b"), c(140, 100)),
  cl = rep(1:40, 6),
  w = rexp(n) + 0.2,
  k = sample(1:3, n, TRUE)
)
items <- paste0("y", 1:4)
for (v in items) Data[sample(n, 25), v] <- NA
# cases without any observed item; cluster 12 has only such cases
Data[c(3, 77, 78, 150, 221), items] <- NA
Data[Data$cl == 12, items] <- NA
empty <- rowSums(!is.na(Data[items])) == 0
Used <- Data[!empty, ]
model <- "f =~ y1 + y2 + y3 + y4"

## empty cases and sampling weights ----------------------------------------

# the loglikelihood from the raw data and the (normalized) weights; the
# estimates are its maximum
fit <- quiet(cfa(model, Data, missing = "ml", sampling.weights = "w"))
wt <- Used$w / sum(Used$w) * nrow(Used)
implied <- function(par) {
  lambda <- c(1, par[1:3])
  list(mu = par[9:12], sigma = par[8] * tcrossprod(lambda) + diag(par[4:7]))
}
logl <- function(par) {
  m <- implied(par)
  wt * ref_logl(Used[items], m$mu, m$sigma)
}
est <- coef(fit)[c(paste0("f=~", items[-1]), paste0(items, "~~", items),
                   "f~~f", paste0(items, "~1"))]
near(sum(logl(est)), logLik(fit), 1e-6)
near(colSums(ref_grad(logl, est)), numeric(12), 0.02)
near(nobs(fit), nrow(Used), 1e-6)

# the same results after deleting the empty cases
deleted <- function(...) {
  same(quiet(cfa(..., data = Data)), quiet(cfa(..., data = Used)))
}
deleted(model, missing = "ml", sampling.weights = "w")
deleted(model, missing = "ml.x", sampling.weights = "w", group = "g")
deleted(model, missing = "ml", sampling.weights = "w", group = "g",
        sampling.weights.normalization = "group")
deleted(model, missing = "robust.two.stage", sampling.weights = "w")
deleted(model, missing = "ml", sampling.weights = "w", cluster = "cl")
deleted(model, missing = "ml", cluster = "cl", group = "g")
deleted(paste(model, "\n f ~ x"), missing = "robust.two.stage",
        sampling.weights = "w", conditional.x = TRUE)
deleted(paste(model, "\n f ~ x"), missing = "ml", conditional.x = TRUE)

# weights of 1 change nothing
Data$one <- 1
near(coef(quiet(cfa(model, Data, missing = "ml", sampling.weights = "one"))),
     coef(quiet(cfa(model, Data, missing = "ml"))), 1e-5)

# integer weights are the same as replicated rows
Rep <- Data[rep(seq_len(n), Data$k), ]
fit1 <- quiet(cfa(model, Data, missing = "ml", sampling.weights = "k",
                  sampling.weights.normalization = "none", se = "standard",
                  group = "g"))
same(fit1, quiet(cfa(model, Rep, missing = "ml", se = "standard",
                     group = "g")))

# scores: one row for each case that is not empty
sc <- lavScores(fit1)
stopifnot(nrow(sc) == sum(!empty), !anyNA(sc))
near(colSums(sc), numeric(ncol(sc)), 0.02)

# categorical data: weighted pairwise likelihood
Ord <- Data
for (v in items) Ord[[v]] <- cut(Data[[v]], 3, labels = FALSE)
fit1 <- quiet(cfa(model, Ord, missing = "pairwise", sampling.weights = "k",
                  ordered = TRUE, estimator = "PML",
                  sampling.weights.normalization = "none"))
fit2 <- quiet(cfa(model, Ord[rep(seq_len(n), Data$k), ], missing = "pairwise",
                  ordered = TRUE, estimator = "PML"))
near(coef(fit1), coef(fit2), 1e-4)
near(fit1@optim$fx, fit2@optim$fx, 1e-6)

# parametric bootstrap: the weights belong to the cases that are not empty
# (the draws of the two fits are the same)
fit1 <- quiet(cfa(model, Data, missing = "ml", sampling.weights = "w"))
fit2 <- quiet(cfa(model, Used, missing = "ml", sampling.weights = "w"))
boot <- lapply(list(fit1, fit2), function(fit) {
  quiet(bootstrapLavaan(fit, R = 2, type = "parametric", iseed = 1))
})
near(boot[[1]], boot[[2]], 1e-3)

# two levels (also the modification indices)
set.seed(2)
u <- rnorm(40)
Two <- Data[Data$cl <= 25, ]
for (v in items) Two[[v]] <- Two[[v]] + 1.5 * u[Two$cl] + rnorm(40)[Two$cl]
Two$cw <- (rexp(40) + 0.3)[Two$cl]
level2 <- paste("level: 1 \n fw =~ y1 + y2 + y3 + y4",
                "level: 2 \n fb =~ y1 + y2 + y3 + y4", sep = "\n")
two <- function(data, ...) {
  quiet(sem(level2, data, cluster = "cl", missing = "ml", ...))
}
two_data <- list(Two, Two[rowSums(!is.na(Two[items])) > 0, ])
fits <- lapply(two_data, two, se = "none", baseline = FALSE,
               sampling.weights = "w", sampling.weights.cluster = "cw")
near(coef(fits[[1]]), coef(fits[[2]]), 1e-3)
measures <- c("chisq", "logl", "unrestricted.logl", "bic", "ntotal")
near(fitMeasures(fits[[1]], measures), fitMeasures(fits[[2]], measures), 1e-3)
fits <- lapply(two_data, two, se = "none", baseline = FALSE)
near(modindices(fits[[1]])$mi, modindices(fits[[2]])$mi, 0.01)

## sampling weights of zero ------------------------------------------------

# all the cases with the same missing pattern have a weight of zero: the same
# results as after deleting the cases with a weight of zero
Zero <- Used
pattern <- apply(is.na(Zero[items]), 1L, paste, collapse = "")
Zero$w0 <- Zero$w
Zero$w0[pattern == names(which.max(table(pattern[is.na(Zero$y1)])))] <- 0
stopifnot(sum(Zero$w0 == 0) > 5)
zero <- function(model, data, ..., missing = "ml") {
  fits <- lapply(list(data, data[data$w0 > 0, ]), function(d) {
    quiet(sem(model, d, missing = missing, sampling.weights = "w0",
              sampling.weights.normalization = "none", ...))
  })
  same(fits[[1]], fits[[2]])
  invisible(fits)
}
fits <- zero(model, Zero)
# (these cases have scores: those of new cases)
near(lavPredict(fits[[1]])[Zero$w0 == 0, ],
     lavPredict(fits[[2]], newdata = Zero[Zero$w0 == 0, ]), 1e-4)
zero(model, Zero, group = "g")
zero(model, Zero, cluster = "cl")
zero(model, Zero, missing = "robust.two.stage")
zero(paste(model, "\n f ~ x"), Zero)
zero(paste(model, "\n f ~ x"), Zero, conditional.x = TRUE)
# all the patterns but one (complete data), and all the complete cases
Zero$w0 <- Zero$w * complete.cases(Zero[items])
zero(model, Zero)
Zero$w0 <- Zero$w * !complete.cases(Zero[items])
zero(model, Zero, se = "standard", test = "standard")
# y1 and y2 are only observed together if the weight is zero
Zero <- Used
Zero$y1[1:110] <- NA
Zero$y2[121:nrow(Zero)] <- NA
Zero <- Zero[rowSums(!is.na(Zero[items])) > 0, ]
Zero$w0 <- ifelse(is.na(Zero$y1) | is.na(Zero$y2), Zero$w, 0)
stopifnot(sum(Zero$w0 == 0) > 5)
zero(model, Zero)
zero(paste(model, "\n f ~ x"), Zero, conditional.x = TRUE)

## zero coverage: variables that are never observed together ---------------

# the largest loglikelihood of a normal distribution without restrictions, by
# the EM algorithm
ref_h1 <- function(y) {
  y <- as.matrix(y)
  y <- y[rowSums(!is.na(y)) > 0, ]
  n <- nrow(y)
  p <- ncol(y)
  id <- apply(1 * !is.na(y), 1L, paste, collapse = "")
  mu <- colMeans(y, na.rm = TRUE)
  sigma <- diag(apply(y, 2L, var, na.rm = TRUE))
  old <- -Inf
  for (i in 1:2000) {
    full <- y
    extra <- matrix(0, p, p)
    logl <- 0
    for (rows in split(seq_len(n), id)) {
      o <- !is.na(y[rows[1L], ])
      s_inv <- solve(sigma[o, o])
      r <- sweep(y[rows, o, drop = FALSE], 2L, mu[o])
      logl <- logl - 0.5 * sum((r %*% s_inv) * r) - 0.5 * length(rows) *
        (sum(o) * log(2 * pi) + log(det(sigma[o, o, drop = FALSE])))
      if (all(o)) next
      b <- sigma[!o, o, drop = FALSE] %*% s_inv
      full[rows, !o] <- sweep(r %*% t(b), 2L, mu[!o], "+")
      extra[!o, !o] <- extra[!o, !o] + length(rows) *
        (sigma[!o, !o] - b %*% sigma[o, !o, drop = FALSE])
    }
    if (logl - old < 1e-7) break
    old <- logl
    mu <- colMeans(full)
    sigma <- (crossprod(sweep(full, 2L, mu)) + extra) / n
  }
  logl
}

Zero <- Data[!empty, ]
odd <- seq_len(nrow(Zero)) %% 2 == 1
Zero$y1[odd] <- NA
Zero$y2[!odd] <- NA
Zero <- Zero[rowSums(!is.na(Zero[items])) > 0, ]
measures <- c("logl", "unrestricted.logl", "chisq", "df", "baseline.chisq")
fits <- lapply(c("ml", "ml.x"), function(missing) {
  quiet(cfa(model, Zero, missing = missing, estimator = "MLR"))
})
h1 <- ref_h1(Zero[items])
moments <- lavInspect(fits[[1]], "implied")
h0 <- sum(ref_logl(Zero[items], moments$mean, moments$cov))
near(fitMeasures(fits[[1]], measures[1:3]), c(h0, h1, 2 * (h1 - h0)), 1e-3)
same(fits[[1]], fits[[2]], measures = c(measures, "chisq.scaled", "cfi.robust"))

# groups: with zero coverage in both, the first or the second group
single <- function(data, ...) {
  rowSums(sapply(split(data, data$g), function(d) {
    fitMeasures(quiet(cfa(model, d, ...)), measures)
  }))
}
for (setting in list(list(c("a", "b"), "ml"), list("a", "ml.x"),
                     list("b", "ml"))) {
  Part <- Zero
  full <- !Zero$g %in% setting[[1]]
  Part[full, items] <- Used[row.names(Zero), items][full, ]
  fit <- quiet(cfa(model, Part, missing = setting[[2]], group = "g"))
  near(fitMeasures(fit, measures), single(Part, missing = setting[[2]]), 1e-3)
}
near(fitMeasures(fit, "unrestricted.logl"),
     sum(sapply(split(Part[items], Part$g), ref_h1)), 1e-3)

# weights, and conditional.x = TRUE
fit1 <- quiet(cfa(model, Zero, missing = "ml", sampling.weights = "k",
                  sampling.weights.normalization = "none"))
fit2 <- quiet(cfa(model, Zero[rep(seq_along(Zero$k), Zero$k), ],
                  missing = "ml"))
near(fitMeasures(fit1, measures), fitMeasures(fit2, measures), 1e-3)
fits <- lapply(c(FALSE, TRUE), function(conditional) {
  quiet(sem(paste(model, "\n f ~ x"), Zero, missing = "ml", group = "g",
            conditional.x = conditional))
})
measures <- setdiff(measures, "baseline.chisq")
near(fitMeasures(fits[[1]], measures), fitMeasures(fits[[2]], measures), 1e-3)

# strongly related variables: a covariance of zero is not possible for y1 and y2
set.seed(3)
f <- rnorm(300)
Strong <- data.frame(sapply(1:4, function(i) f + rnorm(300, 0, 0.3)))
names(Strong) <- items
Strong$y1[1:150] <- NA
Strong$y2[151:300] <- NA
fit <- quiet(cfa(model, Strong, missing = "ml"))
near(fitMeasures(fit, "unrestricted.logl"), ref_h1(Strong), 1e-3)

## groups without covariates -----------------------------------------------

# the results are the sums of those of the separate models, in any order of the
# groups: a covariate is fixed in the groups that have one
Cat <- Data
for (v in items) Cat[[v]] <- as.integer(cut(Data[[v]], 3))
syntax <- c(a = model, b = paste(model, "\n f ~ x"))
settings <- list(
  list(data = Used, missing = "ml"),
  list(data = Used, missing = "ml", conditional.x = TRUE),
  list(data = Used, missing = "ml", conditional.x = TRUE,
       sampling.weights = "w", sampling.weights.normalization = "group"),
  list(data = Used, estimator = "GLS", conditional.x = TRUE),
  list(data = Cat, ordered = items, estimator = "DWLS")
)
for (setting in settings) {
  data <- setting$data
  setting$data <- NULL
  separate <- lapply(names(syntax), function(g) {
    if (g == "a") setting$conditional.x <- NULL
    quiet(do.call(sem, c(list(syntax[[g]], data[data$g == g, ],
                              meanstructure = TRUE), setting)))
  })
  fits <- lapply(list(c("a", "b"), c("b", "a")), function(groups) {
    quiet(do.call(sem, c(
      list(paste0("group: ", groups, "\n", syntax[groups], collapse = "\n"),
           data, group = "g", group.label = groups, meanstructure = TRUE),
      setting
    )))
  })
  measures <- intersect(c("logl", "unrestricted.logl", "chisq", "df",
                          "baseline.chisq"), names(fitMeasures(fits[[1]])))
  expected <- rowSums(sapply(separate, fitMeasures, measures))
  near(fitMeasures(fits[[1]], measures), expected, 0.01)
  near(fitMeasures(fits[[2]], measures), expected, 0.01)
  near(coef(fits[[1]]), unlist(lapply(separate, coef)), 1e-3)
  near(sqrt(diag(vcov(fits[[1]]))),
       unlist(lapply(separate, function(fit) sqrt(diag(vcov(fit))))), 2e-3)
  # the residuals of the group without covariates
  near(lavResiduals(fits[[1]])$a$summary$total[1],
       lavResiduals(separate[[1]])$summary$total[1], 1e-3)
}
# the same from the moments
Complete <- Used[rowSums(is.na(Used[items])) == 0, ]
moments <- lapply(split(Complete, Complete$g), function(d) {
  v <- if (d$g[1] == "b") c(items, "x") else items
  list(cov = cov(d[v]) * (1 - 1 / nrow(d)), mean = colMeans(d[v]), n = nrow(d))
})
for (conditional in c(FALSE, TRUE)) {
  text <- paste0("group: ", c("a", "b"), "\n", syntax, collapse = "\n")
  fit1 <- sem(text, Complete, group = "g", group.label = c("a", "b"),
              conditional.x = conditional)
  fit2 <- sem(text, sample.cov = lapply(moments, `[[`, "cov"),
              sample.mean = lapply(moments, `[[`, "mean"),
              sample.nobs = sapply(moments, `[[`, "n"),
              sample.cov.rescale = FALSE, conditional.x = conditional)
  same(fit1, fit2)
}

## two levels: the saturated model of every group --------------------------

# h1.missing.method = "fiml": as the EM algorithm, and as separate models
set.seed(2)
n <- 480
cl <- rep(1:80, each = 6)
f <- 1.2 * rnorm(80)[cl] + rnorm(n)
Two <- data.frame(cl = cl, g = ifelse(cl <= 50, "a", "b"))
for (v in items[1:3]) {
  Two[[v]] <- f * ifelse(Two$g == "a", 1, 1.4) + rnorm(80)[cl] + rnorm(n)
  Two[sample(n, 30), v] <- NA
}
two <- "level: 1 \n fw =~ y1 + y2 + y3 \n level: 2 \n fb =~ y1 + y2 + y3"
two_h1 <- function(syntax, data, method, ...) {
  fit <- quiet(sem(syntax, data, cluster = "cl", missing = "ml", se = "none",
                   baseline = FALSE, do.fit = FALSE, test = "none",
                   h1.missing.method = method, ...))
  fit@h1
}
text <- paste0("group: ", c("a", "b"), "\n", two, collapse = "\n")
em <- two_h1(text, Two, "em", group = "g")
fiml <- two_h1(text, Two, "fiml", group = "g")
near(fiml$logl$loglik.group, em$logl$loglik.group, 0.01)
near(unlist(fiml$implied$cov), unlist(em$implied$cov), 0.02)
near(fiml$logl$loglik.group[2],
     two_h1(two, Two[Two$g == "b", ], "em")$logl$loglik, 0.01)

## std.ov = TRUE and fixed covariates --------------------------------------

# the loglikelihood of the items (standardized within the groups) given the
# covariates, from the raw data and the implied moments
set.seed(3)
Std <- Data
Std$x2 <- 100 + 20 * (Std$x + rnorm(nrow(Std)))
covariates <- paste(model, "\n f ~ x + x2 \n y4 ~ x2")
std_logl <- function(data, fit) {
  given_x <- function(data, m) {
    x <- c("x", "x2")
    slopes <- m$cov[items, x] %*% solve(m$cov[x, x])
    centered <- t(t(as.matrix(data[x])) - m$mean[x])
    resid <- data[items] - t(m$mean[items] + slopes %*% t(centered))
    sum(ref_logl(resid, numeric(4),
                 m$cov[items, items] - slopes %*% m$cov[x, items]))
  }
  m <- lavInspect(fit, "implied")
  if (!is.null(m$cov)) return(given_x(data, m))
  sum(mapply(function(g, m) given_x(data[data$g == g, ], m), names(m), m))
}
for (missing in c("listwise", "ml")) {
  used <- missing == "ml" | complete.cases(Std[items])
  # (the items are standardized after the deletion of cases)
  hand <- Std[used, ]
  hand[items] <- scale(hand[items])
  fit <- quiet(sem(covariates, Std, std.ov = TRUE, missing = missing,
                   meanstructure = TRUE))
  near(logLik(fit), std_logl(hand, fit), 0.001)
  same(fit, quiet(sem(covariates, hand, missing = missing,
                       meanstructure = TRUE)))
  # conditional.x = TRUE: the same (the covariates are standardized too)
  near(logLik(quiet(sem(covariates, Std, std.ov = TRUE, missing = missing,
                        conditional.x = TRUE))), logLik(fit), 0.001)
  # groups
  hand <- Std[used, ]
  for (g in c("a", "b")) {
    hand[hand$g == g, items] <- scale(hand[hand$g == g, items])
  }
  fit <- quiet(sem(covariates, Std, std.ov = TRUE, missing = missing,
                   group = "g"))
  near(logLik(fit), std_logl(hand, fit), 0.001)
  same(fit, quiet(sem(covariates, hand, missing = missing, group = "g")))
}

## two-stage: items that are never observed together, and clusters ---------

warnings_of <- function(expr) {
  out <- character(0)
  withCallingHandlers(expr, warning = function(w) {
    out <<- c(out, gsub("[[:space:]]+", " ", conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
  out
}
# one clear warning for the two-stage methods, also if this is only the case in
# one of the groups; not for missing = "ml", and not if all pairs are observed
Planned <- Used
Planned$y1[Planned$g == "a"][1:70] <- NA
Planned$y2[Planned$g == "a" & !is.na(Planned$y1)] <- NA
only_a <- Planned[Planned$g == "a", ]
only_a <- only_a[rowSums(!is.na(only_a[items])) > 0, ]
n_warnings <- function(data, text, ...) {
  sum(grepl(text, warnings_of(cfa(model, data, ...))))
}
for (missing in c("two.stage", "robust.two.stage")) {
  stopifnot(
    n_warnings(only_a, "can not be trusted", missing = missing) == 1,
    n_warnings(only_a, "can not be trusted", missing = missing,
               estimator = "GLS") == 1,
    n_warnings(Planned, "can not be trusted", missing = missing,
               group = "g") == 1,
    n_warnings(Used, "can not be trusted", missing = missing) == 0,
    n_warnings(only_a, "will ignore this", missing = missing) == 0
  )
}
stopifnot(n_warnings(only_a, "can not be trusted|will ignore this",
                     missing = "ml") == 0)

# clusters: every row twice, with the same cluster, is the same as the data
# without clusters, apart from the factor G / (G - 1) of the clusters, and the
# N - 1 of the least-squares estimators (all the estimators use the same Gamma)
Twice <- Used[rep(seq_len(nrow(Used)), each = 2), ]
Twice$row <- rep(seq_len(nrow(Used)), each = 2)
n_used <- nrow(Used)
for (estimator in c("ML", "GLS", "ULS", "WLS")) {
  for (args in list(list(), list(sampling.weights = "w"), list(group = "g"))) {
    fits <- lapply(list(list(Used), list(Twice, cluster = "row")), function(x) {
      quiet(do.call("cfa", c(list(model, estimator = estimator,
                                  missing = "robust.two.stage"), x, args)))
    })
    n_g <- if (is.null(args$group)) n_used else c(table(Used$g))
    ls <- estimator != "ML"
    # (groups: G / (G - 1) differs, but only by 0.3%)
    factor <- sqrt(mean(n_g / (n_g - 1)) *
                     if (ls) 2 * (n_used - length(n_g)) /
                       (2 * n_used - length(n_g)) else 1)
    near(sqrt(diag(vcov(fits[[2]]))) / sqrt(diag(vcov(fits[[1]]))),
         rep(factor, length(coef(fits[[1]]))),
         if (length(n_g) == 1) 2e-4 else 4e-3)
    # the scaled test: twice the statistic, and (nearly) twice the factor
    scaled <- sapply(fits, fitMeasures, "chisq.scaled")
    stopifnot(abs(scaled[2] / scaled[1] - 1) < 0.02)
  }
}
# clusters with a random effect: about the standard errors of ML
Clustered <- Used
set.seed(4)
u <- rnorm(40)
for (v in items) Clustered[[v]] <- Clustered[[v]] + u[Clustered$cl]
se <- sapply(c("ML", "GLS", "ULS", "WLS"), function(estimator) {
  sqrt(diag(vcov(quiet(cfa(model, Clustered, missing = "robust.two.stage",
                           cluster = "cl", estimator = estimator)))))
})
stopifnot(all(abs(se[, c("GLS", "ULS")] / se[, "ML"] - 1) < 0.15))
# missing = "two.stage": normal theory, without the clusters, with a warning
for (estimator in c("ML", "GLS", "ULS")) {
  stopifnot(
    n_warnings(Clustered, "ignore the clusters", missing = "two.stage",
               cluster = "cl", estimator = estimator) == 1,
    n_warnings(Clustered, "ignore the clusters", missing = "robust.two.stage",
               cluster = "cl", estimator = estimator) == 0,
    n_warnings(Clustered, "ignore the clusters", missing = "two.stage",
               estimator = estimator) == 0
  )
}

## lavResiduals(): standard errors of the residuals ------------------------

# weights and clusters: every row twice, with the same cluster: the same
# standard errors as without clusters, apart from the factor G / (G - 1)
Twice <- Used[rep(seq_len(nrow(Used)), each = 2), ]
Twice$row <- rep(seq_len(nrow(Used)), each = 2)
fit1 <- quiet(cfa(model, Used, missing = "ml", sampling.weights = "w"))
fit2 <- quiet(cfa(model, Twice, missing = "ml", sampling.weights = "w",
                  cluster = "row"))
near(sqrt(diag(vcov(fit2)) / diag(vcov(fit1))),
     rep(sqrt(nrow(Used) / (nrow(Used) - 1)), 12), 1e-6)

# the standard errors of the residuals of the means and the covariances are
# those of the jackknife (without one cluster at a time). y1 is missing if y2 is
# large, so that its model-implied mean is not the saturated mean; the other
# means have no residual
set.seed(5)
u <- rnorm(80)
cl <- rep(1:80, each = 5)
f <- 0.7 * u[cl] + rnorm(400)
Mar <- data.frame(cl = cl, w = (rexp(80) + 0.5)[cl])
for (v in items) Mar[[v]] <- f + 0.6 * rnorm(80)[cl] + rnorm(400)
Mar$y1[Mar$y2 > 0.5 & runif(400) < 0.8] <- NA
mar <- function(data = Mar, ...) {
  quiet(cfa(model, data, missing = "ml", cluster = "cl", sampling.weights = "w",
            sampling.weights.normalization = "none", ...))
}
residuals_of <- function(fit) {
  obs <- lavInspect(fit, "sampstat")
  est <- lavInspect(fit, "implied")
  c(obs$mean - est$mean, (obs$cov - est$cov)[lower.tri(diag(4))])
}
jackknife <- sapply(1:80, function(j) {
  residuals_of(mar(Mar[Mar$cl != j, ], se = "none", test = "none",
                   baseline = FALSE))
})
jackknife <- sqrt(79 / 80 * rowSums((jackknife - rowMeans(jackknife))^2))
stopifnot(jackknife[1] > 0.01, all(jackknife[2:4] < 1e-5))
for (information in c("default", "expected")) {
  res <- lavResiduals(mar(information = information), type = "raw", se = TRUE)
  se <- c(res$mean.se, res$cov.se[lower.tri(diag(4))])
  stopifnot(all(abs(se[-(2:4)] / jackknife[-(2:4)] - 1) < 0.35),
            all(se[2:4] < 1e-5), all(abs(c(res$mean.z, res$cov.z)) < 10))
}

# a residual of zero stays zero, and the z values do not depend on the units
z_values <- function(units) {
  data <- Used
  data[items] <- data[items] * units
  fit <- quiet(cfa(model, data, missing = "ml"))
  res <- lavResiduals(fit, type = "raw")
  norm <- lavResiduals(fit, type = "normalized", se = FALSE, zstat = FALSE)
  c(res$mean.z, res$cov.z, norm$mean, norm$cov)
}
Used$y1[1:40] <- NA
Used$y2 <- ifelse(is.na(Used$y2), 0, Used$y2)
near(z_values(1000), z_values(1), 0.02)

## messages: all the parts are shown ---------------------------------------

message_of <- function(expr) {
  out <- character(0)
  try(withCallingHandlers(expr, warning = function(w) {
    out <<- c(out, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, error = function(e) out <<- c(out, conditionMessage(e))), silent = TRUE)
  gsub("[[:space:]]+", " ", paste(out, collapse = " "))
}
shows <- function(expr, text) {
  out <- message_of(expr)
  stopifnot(grepl(text, out, fixed = TRUE), !grepl("not used by format", out),
            !grepl("%", out, fixed = TRUE))
}
shows(cfa(model, Complete, group = "g", estimator = "WLS", NACOV = diag(14),
          WLS.V = list(diag(14), diag(14))), "a list of length 2")
shows(cfa(model, Complete[c(1:12, 141:150), ], group = "g",
          estimator = "ULSM", se = "none"), "Gamma in group 1")
shows(lavParseModelString("f =~ y1 + if*y2", parser = "old"), "\"if\"")
shows(lavParseModelString("f =~ y1 - y2", parser = "old"), "y1 - y2")
shows(lavParseModelString("y1 \n f =~ y2", parser = "old"), "line: y1.")

## the first-order information with two-stage estimation ---------------------

# close to the one of missing = "ml", with almost the same estimates
info_first <- function(missing) {
  Miss <- HolzingerSwineford1939[paste0("x", 1:4)]
  Miss$x1[1:40] <- NA
  Miss$x3[31:80] <- NA
  fit <- quiet(cfa("f =~ x1 + x2 + x3 + x4", Miss, missing = missing))
  diag(lavInspect(fit, "information.first.order"))
}
near(info_first("two.stage") / info_first("ml"), rep(1, 12), 0.35)
