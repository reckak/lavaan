# tests for robust standard errors and tests, sampling weights, clusters and
# PML: the results are compared with an independent computation, or with a fit
# to data in which the rows are replicated
library(lavaan)

near <- function(x, y, tol) {
  x <- as.numeric(x)
  y <- as.numeric(y)
  stopifnot(length(x) == length(y), length(x) > 0L, all(is.finite(x)),
            all(is.finite(y)), all(abs(x - y) < tol))
}

# stops with a message that contains 'text'
fails <- function(expr, text) {
  msg <- tryCatch({
    expr
    ""
  }, error = function(e) gsub("\\s+", " ", conditionMessage(e)))
  stopifnot(grepl(text, msg, fixed = TRUE))
}

## data --------------------------------------------------------------------

set.seed(1)
n <- 240
z <- rexp(n)
f <- 0.5 * z + rnorm(n)
Data <- data.frame(
  z = z,
  y1 = 1 + f + rnorm(n),
  y2 = 0.8 * f + 0.4 * z + rnorm(n),
  y3 = -1 + 1.2 * f + rexp(n),
  y4 = 0.7 * f + rnorm(n),
  y5 = 0.9 * f + rt(n, 6),
  w = rexp(n) + 0.1,
  k = sample(1:3, n, TRUE),
  cl = rep(1:40, 6),
  id = seq_len(n),
  g = rep(1:2, c(140, 100))
)
Rep <- Data[rep(seq_len(n), Data$k), ]
model1 <- "f =~ y1 + y2 + y3 + y4 + y5"
model0 <- "f =~ y1 + a*y2 + a*y3 + y4 + y5"

## frequency weights: tests based on Gamma ----------------------------------

freq <- list(data = Data, sampling.weights = "k",
             sampling.weights.normalization = "none",
             sampling.weights.type = "frequency")
stats <- function(fit, test) unlist(fit@test[[test]][c("stat", "df", "pvalue")])
for (extra in list(list(), list(group = "g", group.equal = "loadings"))) {
  all_tests <- c("satorra.bentler", "mean.var.adjusted", "scaled.shifted",
                 "peba4", "peba4_rls", "pall_ug", "sb_ug", "peba4_ug_rls")
  # all together, and (one group) a few of them alone
  for (tests in c(list(all_tests), if (!length(extra)) all_tests[c(1, 3, 4)])) {
    args <- c(list(model1, test = tests), extra)
    fit <- do.call(cfa, c(args, freq))
    ref <- do.call(cfa, c(args, list(data = Rep)))
    for (test in tests) near(stats(fit, test), stats(ref, test), 1e-3)
  }
}
# the test statistic does not depend on the standard errors, or on the other
# test statistics that are requested; also with (design) sampling weights
fits <- list(
  cfa(model1, Data, sampling.weights = "w", test = "scaled.shifted"),
  cfa(model1, Data, sampling.weights = "w", test = "scaled.shifted",
      se = "robust.sem"),
  cfa(model1, Data, sampling.weights = "w",
      test = c("yuan.bentler", "scaled.shifted", "peba4"))
)
fit <- cfa(model1, Data, sampling.weights = "w")
for (x in c(lapply(fits, function(x) x@test$scaled.shifted),
            list(lavTest(fit, "scaled.shifted")$scaled.shifted))) {
  near(x$stat, fits[[2]]@test$scaled.shifted$stat, 1e-5)
}
near(fits[[3]]@test$peba4$stat, lavTest(fits[[2]], "peba4")$peba4$stat, 1e-5)
near(fits[[3]]@test$yuan.bentler$stat,
     lavTest(fit, "yuan.bentler")$yuan.bentler$stat, 1e-5)
# the same for the matrices U and Gamma
near(lavInspect(fits[[1]], "ugamma"), lavInspect(fits[[2]], "ugamma"), 1e-5)
# difference tests
diffs <- function(...) {
  fits <- lapply(c(model1, model0), function(model) {
    cfa(model, estimator = "ML", test = "scaled.shifted", ...)
  })
  c(lavTestLRT(fits[[1]], fits[[2]])[2, "Chisq diff"],
    lavTestLRT(fits[[1]], fits[[2]], test = "pall_ug_rls")[2, "Pr(>Chisq)"])
}
near(do.call(diffs, freq), diffs(data = Rep), 1e-3)
# the unbiased Gamma matrix is not defined for design weights, and it is not
# available for clusters
fails(cfa(model1, Data, sampling.weights = "w", test = "peba4_ug"),
      "unbiased Gamma matrix is not available")
fails(lavTest(cfa(model1, Data, cluster = "cl", estimator = "MLM"),
              "peba4_ug"),
      "unbiased Gamma only available")

## two levels: U and Gamma, and the difference test --------------------------

# the independent computation uses the loglikelihood of each cluster, with
# numerical derivatives; two groups with different numbers of clusters, and
# with a different average cluster size
set.seed(2)
nj <- c(rep(c(4, 6), 70), rep(c(8, 12), 35))
cl <- rep(seq_along(nj), nj)
w1 <- rnorm(length(nj))
x1 <- rnorm(length(cl))
fb <- 0.5 * w1 + rexp(length(nj)) - 1
fw <- 0.4 * x1 + rnorm(length(cl))
Two <- data.frame(cl = cl, x1 = x1, w1 = w1[cl],
                  g = ifelse(cl <= 140, "a", "b"))
for (i in 1:3) {
  Two[[paste0("y", i)]] <- i + c(1, 0.8, 1.1)[i] * (fw + fb[cl]) +
    0.6 * (rexp(length(nj)) - 1)[cl] + rnorm(length(cl))
}

# loglikelihood of the clusters, given the covariates
cl_logl <- function(int, slope_w, cov_w, slope_b, cov_b, data) {
  y <- as.matrix(data[paste0("y", 1:3)]) - outer(data$x1, slope_w)
  size <- as.vector(table(data$cl))
  mean_y <- rowsum(y, data$cl) / size
  dev <- y - mean_y[match(data$cl, rownames(mean_y)), ]
  w <- data$w1[match(rownames(mean_y), data$cl)]
  res <- sweep(mean_y, 2, int) - outer(w, slope_b)
  within <- rowsum(rowSums((dev %*% solve(cov_w)) * dev), data$cl)[, 1]
  out <- numeric(length(size))
  for (m in unique(size)) {
    i <- which(size == m)
    v <- cov_w + m * cov_b
    out[i] <- -0.5 * (3 * m * log(2 * pi) + (m - 1) * log(det(cov_w)) +
      log(det(v)) + within[i] +
      m * rowSums((res[i, , drop = FALSE] %*% solve(v)) * res[i, ]))
  }
  out
}
# the parameters of the saturated model as a function of those of the model (in
# the order of coef())
sat_model <- function(p) {
  lw <- c(1, p[1:2])
  lb <- c(1, p[8:9])
  low <- lower.tri(diag(3), TRUE)
  c(p[15:17], lw * p[3], (p[7] * tcrossprod(lw) + diag(p[4:6]))[low],
    lb * p[10], (p[14] * tcrossprod(lb) + diag(p[11:13]))[low])
}
sym <- function(x) {
  m <- matrix(0, 3, 3)
  m[lower.tri(m, TRUE)] <- x
  m + t(m) - diag(diag(m))
}
logl_sat <- function(p, data) {
  cl_logl(p[1:3], p[4:6], sym(p[7:12]), p[13:15], sym(p[16:21]), data)
}
jacobian <- function(fun, par, h = 1e-4) {
  sapply(seq_along(par), function(j) {
    e <- replace(numeric(length(par)), j, h)
    (fun(par + e) - fun(par - e)) / (2 * h)
  })
}
# second derivatives of the sum of the values of 'fun'
hessian <- function(fun, par, h = 1e-4) {
  p <- length(par)
  out <- matrix(0, p, p)
  at <- function(i, j, si, sj) {
    e <- numeric(p)
    e[i] <- si * h
    e[j] <- e[j] + sj * h
    sum(fun(par + e))
  }
  for (i in seq_len(p)) for (j in seq_len(i)) {
    out[i, j] <- out[j, i] <- (at(i, j, 1, 1) - at(i, j, 1, -1) -
      at(i, j, -1, 1) + at(i, j, -1, -1)) / (4 * h^2)
  }
  out
}
# conditional statistics from the h1 estimates of lavaan
sat_par <- function(h1) {
  y <- 1:3
  slope <- lapply(h1, function(x) x$cov[y, 4] / x$cov[4, 4])
  res <- lapply(1:2, function(l) {
    v <- h1[[l]]$cov[y, y] - tcrossprod(slope[[l]]) * h1[[l]]$cov[4, 4]
    v[lower.tri(v, TRUE)]
  })
  int <- h1[[1]]$mean[y] + h1[[2]]$mean[y] - slope[[1]] * h1[[1]]$mean[4] -
    slope[[2]] * h1[[2]]$mean[4]
  c(int, slope[[1]], res[[1]], slope[[2]], res[[2]])
}
block <- function(a, b) {
  rbind(cbind(a, matrix(0, nrow(a), ncol(b))),
        cbind(matrix(0, nrow(b), ncol(a)), b))
}
two_model <- function(lab_a, lab_b) {
  paste(sprintf("group: %s
                 level: 1
                   fw =~ y1 + %s*y2 + %s*y3
                   fw ~ %s*x1
                 level: 2
                   fb =~ y1 + %s*y2 + %s*y3
                   fb ~ w1", c("a", "b"), c(lab_a[1], lab_b[1]),
                c(lab_a[2], lab_b[2]), c(lab_a[3], lab_b[3]),
                c(lab_a[4], lab_b[4]), c(lab_a[5], lab_b[5])), collapse = "\n")
}
lab <- c("a1", "a2", "a3", "a4", "a5")
two1 <- two_model(lab, toupper(lab))
two0 <- two_model(lab, lab)
fit_two <- function(...) {
  sem(..., cluster = "cl", estimator = "ML", se = "none",
      test = "yuan.bentler", information = "expected",
      h1.information = "unstructured", baseline = FALSE)
}
fits <- lapply(c(FALSE, TRUE), function(condx) {
  lapply(c(two1, two0), fit_two, data = Two, group = "g",
         conditional.x = condx)
})
fit <- fits[[1]][[1]]
h1 <- lavInspect(fit, "h1")
est <- split(coef(fit), rep(1:2, each = 17))
ref <- lapply(1:2, function(g) {
  data <- Two[Two$g == c("a", "b")[g], ]
  par <- sat_par(h1[2 * g - 1:0])
  score <- jacobian(function(p) logl_sat(p, data), par)
  near(colSums(score), rep(0, 21), 0.05)
  v <- -hessian(function(p) logl_sat(p, data), par)
  gamma <- solve(v, t(solve(v, crossprod(score))))
  # U = V - V D E^-1 D' V, with E = D' V D
  delta <- jacobian(sat_model, est[[g]])
  vd <- v %*% delta
  bread <- solve(crossprod(delta, vd))
  meat <- crossprod(vd, gamma %*% vd)
  list(trace = sum(v * gamma) - sum(bread * meat), bread = bread,
       robust = bread %*% meat %*% bread)
})
trace_ref <- ref[[1]]$trace + ref[[2]]$trace
# the difference test (Satorra, 2000), for the restrictions K theta = 0
restr <- cbind(diag(17)[c(1:3, 8, 9), ], -diag(17)[c(1:3, 8, 9), ])
v_ml <- restr %*% block(ref[[1]]$bread, ref[[2]]$bread) %*% t(restr)
v_rob <- restr %*% block(ref[[1]]$robust, ref[[2]]$robust) %*% t(restr)
ug <- solve(v_ml, v_rob)
scale_ref <- sum(diag(ug)) / 5
a_ref <- sqrt(5 / sum(ug * t(ug)))
results <- sapply(fits, function(x) {
  trace_ug <- sum(diag(lavInspect(x[[1]], "ugamma")))
  scaled <- lavTestLRT(x[[1]], x[[2]], method = "satorra.2000",
                       scaled_shifted = FALSE)
  shifted <- lavTestLRT(x[[1]], x[[2]], method = "satorra.2000")
  diff_ref <- diff(scaled[, "Chisq"])
  near(shifted[2, "Chisq diff"],
       a_ref * diff_ref + 5 * (1 - a_ref * scale_ref), 0.05)
  c(trace_ug, diff_ref / scaled[2, "Chisq diff"],
    x[[1]]@test[[2]]$scaling.factor * x[[1]]@test[[1]]$df)
})
near(results[1, ] / trace_ref, c(1, 1), 0.02)
near(results[2, ] / scale_ref, c(1, 1), 0.03)
# the results do not depend on conditional.x, and the scaling factor of the
# Yuan-Bentler test uses the same matrices
near(results[, 1], results[, 2], 1e-3)
near(results[1, ], results[3, ], 1e-3)
# U is on the scale of the Gamma matrix
fit <- fit_two(sub("group: a", "", sub("group: b.*", "", two1)),
               Two[Two$g == "b", ])
near(lavInspect(fit, "ufromugamma") %*% lavInspect(fit, "gamma"),
     lavInspect(fit, "ugamma"), 1e-8)


## sampling weights and likelihood = "wishart" -------------------------------

scaling <- function(...) {
  cfa(model1, ..., estimator = "MLR")@test$yuan.bentler.mplus$scaling.factor
}
# the scaling factor does not depend on the scale of the data (n or n - 1)
near(scaling(Data, sampling.weights = "w", likelihood = "wishart") /
       scaling(Data, sampling.weights = "w"), 1, 1e-4)
near(scaling(Data, sampling.weights = "w", cluster = "cl",
             likelihood = "wishart") /
       scaling(Data, sampling.weights = "w", cluster = "cl"), 1, 1e-4)
# weights that are all one
Data$one <- 1
fits <- lapply(list(NULL, "one"), function(weights) {
  sem("f =~ y1 + y2 + y3 + y4 + y5 \n f ~ z", Data, estimator = "ML",
      likelihood = "wishart", se = "robust.huber.white",
      test = c("yuan.bentler", "yuan.bentler.mplus", "satorra.bentler"),
      information = "observed", sampling.weights = weights,
      meanstructure = TRUE) # (the default if there are weights)
})
for (test in names(fits[[1]]@test)[-1]) {
  near(fits[[1]]@test[[test]]$scaling.factor,
       fits[[2]]@test[[test]]$scaling.factor, 1e-4)
}
near(sqrt(diag(vcov(fits[[1]]))), sqrt(diag(vcov(fits[[2]]))), 1e-5)

## missing = "ml" and clusters ----------------------------------------------

# effect of the clusters: the rows are sorted within blocks
Cl <- Data[order(rep(1:4, each = 60), Data$y1 + Data$y2), ]
Cl$cl <- rep(1:60, each = 4)
Miss <- Cl
Miss$y1[seq(3, n, 7)] <- NA
Miss$y3[Miss$y2 > quantile(Miss$y2, 0.8)] <- NA
# loglikelihood of the observed values of each row (saturated model)
logl_mi <- function(p, y) {
  v <- matrix(0, 5, 5)
  v[lower.tri(v, TRUE)] <- p[-(1:5)]
  v <- v + t(v) - diag(diag(v))
  out <- numeric(nrow(y))
  pattern <- apply(!is.na(y), 1, paste, collapse = " ")
  for (i in split(seq_along(pattern), pattern)) {
    o <- !is.na(y[i[1], ])
    res <- sweep(y[i, o, drop = FALSE], 2, p[1:5][o])
    out[i] <- -0.5 * (sum(o) * log(2 * pi) + log(det(v[o, o])) +
      rowSums((res %*% solve(v[o, o])) * res))
  }
  out
}
fit_mi <- function(model, data, missing = "ml", ...) {
  cfa(model, data, estimator = "MLR", cluster = "cl", missing = missing, ...)
}
fits <- lapply(c(model1, model0), fit_mi, data = Miss)
y <- as.matrix(Miss[paste0("y", 1:5)])
h1 <- lavInspect(fits[[1]], "h1")
h1 <- c(h1$mean, h1$cov[lower.tri(h1$cov, TRUE)])
score <- jacobian(function(p) logl_mi(p, y), h1)
near(colSums(score), rep(0, 20), 0.05)
hess <- hessian(function(p) logl_mi(p, y), h1)
gamma <- n * solve(hess, t(solve(hess, crossprod(rowsum(score, Miss$cl))))) *
  60 / 59
near(lavInspect(fits[[1]], "gamma") / max(gamma), gamma / max(gamma), 1e-4)
# the difference test, for the restriction that two loadings are equal
diff_mi <- function(fits) {
  lavTestLRT(fits[[1]], fits[[2]], method = "satorra.2000",
             scaled_shifted = FALSE)[2, "Chisq diff"]
}
restr <- as.numeric(names(coef(fits[[1]])) == "f=~y2") -
  as.numeric(names(coef(fits[[1]])) == "f=~y3")
scale_ref <- drop(restr %*% vcov(fits[[1]]) %*% restr) * n /
  drop(restr %*% lavInspect(fits[[1]], "inverted.information") %*% restr)
stat <- sapply(fits, function(fit) fit@test[[1]]$stat)
near(diff_mi(fits) * scale_ref / (stat[2] - stat[1]), 1, 0.05)
# without missing values: the same as missing = "listwise"
for (group in list(NULL, "g")) {
  fits <- lapply(c("ml", "listwise"), function(missing) {
    lapply(c(model1, if (is.null(group)) model0 else
      gsub("a*", "c(a, a)*", model0, fixed = TRUE)), fit_mi, data = Cl,
      missing = missing, group = group, information = "expected")
  })
  for (what in c("gamma", "ugamma")) {
    v <- lapply(fits, function(x) unlist(lavInspect(x[[1]], what)))
    near(v[[1]] / max(v[[2]]), v[[2]] / max(v[[2]]), 1e-3)
  }
  v <- sapply(fits, diff_mi)
  near(v[1] / v[2], 1, 1e-3)
}

## the difference test of Satorra and Bentler (2010) ------------------------

# the scaling factor of the larger model, at the estimates of the smaller one
sb2010 <- function(fit1, fit0, ...) {
  m10 <- sem(..., start = fit0, optim.method = "none",
             optim.force.converged = TRUE, baseline = FALSE,
             fixed.x = TRUE)
  near(m10@test[[1]]$stat, fit0@test[[1]]$stat, 1e-4)
  t_df_c <- sapply(list(fit1, fit0, m10), function(x) {
    c(x@test[[1]]$stat, x@test[[1]]$df, x@test[[2]]$scaling.factor)
  })
  (t_df_c[1, 2] - t_df_c[1, 1]) * (t_df_c[2, 2] - t_df_c[2, 1]) /
    (t_df_c[2, 2] * t_df_c[3, 2] - t_df_c[2, 1] * t_df_c[3, 3])
}
one_level <- list(paste(model1, "\n f ~ z"), paste(model0, "\n f ~ z"))
two_level <- lapply(c("", "a*"), function(a) {
  paste0("level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1
          level: 2 \n fb =~ y1 + ", a, "y2 + ", a, "y3 \n fb ~ w1")
})
for (args in list(
  list(one_level, data = Data, estimator = "MLR"),
  list(one_level, data = Data, estimator = "MLM"),
  list(two_level, data = Two[Two$g == "a", ], cluster = "cl",
       estimator = "ML", se = "none", test = "yuan.bentler",
       information = "expected")
)) {
  stat <- sapply(c(TRUE, FALSE), function(condx) {
    fits <- lapply(1:2, function(i) {
      do.call(sem, c(args[[1]][[i]], args[-1], conditional.x = condx,
                     meanstructure = TRUE, baseline = FALSE))
    })
    out <- lavTestLRT(fits[[1]], fits[[2]], method = "satorra.bentler.2010")
    if (condx || args$estimator == "MLM") {
      ref <- do.call(sb2010, c(fits, args[[1]][[1]], args[-1],
                               conditional.x = condx, meanstructure = TRUE))
      near(out[2, "Chisq diff"], ref, 1e-4)
    }
    out[2, "Chisq diff"]
  })
  # (MLM: the scaling factors of the models depend on conditional.x)
  if (args$estimator != "MLM") near(stat[1], stat[2], 1e-3)
}

## correlation = TRUE: weights and clusters ---------------------------------

same_cor <- function(args, data1, data2, tol = 1e-5, factor = 1) {
  fits <- lapply(list(data1, data2), function(data) {
    do.call(sem, c(list("f =~ y1 + y2 + y3 + y4 + y5 \n f ~ z",
                        conditional.x = FALSE, meanstructure = TRUE),
                   args, data))
  })
  near(coef(fits[[1]]), coef(fits[[2]]), tol)
  near(sqrt(diag(vcov(fits[[1]])) * factor), sqrt(diag(vcov(fits[[2]]))), tol)
  if (length(fits[[1]]@test) > 1L) {
    near(fits[[1]]@test[[2]]$stat / factor, fits[[2]]@test[[2]]$stat, 1e-3)
  }
  near(fits[[1]]@test[[1]]$stat, fits[[2]]@test[[1]]$stat, 1e-4)
}
# frequency weights are the same as replicated rows
sb <- list(se = "robust.sem", test = "satorra.bentler")
for (args in list(
  list(correlation = TRUE, estimator = "WLS"),
  list(correlation = TRUE, estimator = "GLS", se = "robust.sem",
       test = "browne.residual.adf"),
  list(correlation = c("y1", "y3"), estimator = "GLS", se = "standard",
       test = "standard", group = "g"),
  c(list(correlation = TRUE, estimator = "ULS", group = "g"), sb),
  c(list(correlation = TRUE, estimator = "ML"), sb)
)) {
  same_cor(args, freq, list(data = Rep))
}
# design weights: the same as clusters of identical rows, apart from the factor
# G / (G - 1)
design <- list(data = Data, sampling.weights = "k",
               sampling.weights.normalization = "none")
for (args in list(
  c(list(correlation = TRUE, estimator = "ULS"), sb),
  c(list(correlation = TRUE, estimator = "ML"), sb),
  list(correlation = TRUE, estimator = "WLS", se = "robust.sem",
       test = "none")
)) {
  if (args$test == "none") {
    fits <- lapply(list(design, list(data = Rep, cluster = "id")), function(x) {
      do.call(cfa, c(model1, args, x, meanstructure = TRUE))
    })
    near(coef(fits[[1]]), coef(fits[[2]]), 1e-5)
    near(diag(vcov(fits[[1]])) * n / (n - 1), diag(vcov(fits[[2]])), 1e-5)
  } else {
    same_cor(args, design, list(data = Rep, cluster = "id"),
             factor = n / (n - 1))
  }
}
fails(sem(model1, Data, correlation = TRUE, estimator = "ULS",
          sampling.weights = "w", cluster = "cl", se = "robust.sem"),
      "not available (yet) for clustered data")

## estimator = "PML": numeric and ordered variables, sampling weights -------

for (v in 1:3) {
  Data[[paste0("u", v)]] <- findInterval(Data[[paste0("y", v)]], c(0.2, 1.7))
}
same_pml <- function(model, ..., data = Data) {
  ord <- intersect(c("u1", "u2", "u3"), all.vars(parse(text = model)))
  args <- list(model, estimator = "PML", ordered = ord, baseline = FALSE,
               ...)
  weighted <- do.call(cfa, c(args, list(data, sampling.weights = "k",
                                        sampling.weights.type = "frequency",
                                        sampling.weights.normalization =
                                          "none")))
  replicated <- do.call(cfa, c(args, list(data[rep(seq_len(nrow(data)),
                                                     data$k), ])))
  near(coef(weighted), coef(replicated), 1e-5)
  near(vcov(weighted), vcov(replicated), 1e-5)
  # (NA in some small samples, with a warning)
  stat <- lapply(list(weighted, replicated), function(fit) fit@test[[2]]$stat)
  stopifnot(is.na(stat[[1]]) == is.na(stat[[2]]))
  if (!is.na(stat[[1]])) near(stat[[1]], stat[[2]], 1e-3)
}
# all kinds of pairs, also with missing values, and the univariate part
Mis <- Data
Mis$u1[1:30] <- Mis$y4[20:50] <- Mis$u3[60:80] <- Mis$y5[c(5, 90:110)] <- NA
same_pml("f =~ u1 + u2 + y4 + y5", data = Mis[1:120, ],
         missing = "pairwise")
same_pml("f =~ u1 + u2 + u3", data = Mis, missing = "available.cases")

# missing values: a pair that is observed contributes to the casewise scores
fit <- cfa("f =~ y1 + y2 + y4 + y5", Mis, estimator = "PML",
           missing = "pairwise", test = "none")
loglik_pairs <- function(x) {
  lambda <- c(1, x[1:3])
  Sigma <- x[8] * tcrossprod(lambda) + diag(x[4:7])
  Y <- sweep(as.matrix(Mis[c("y1", "y2", "y4", "y5")]), 2, x[9:12])
  rowSums(apply(utils::combn(4, 2), 2, function(p) {
    S <- Sigma[p, p]
    -log(2 * pi) - log(det(S)) / 2 - rowSums((Y[, p] %*% solve(S)) * Y[, p]) / 2
  }), na.rm = TRUE)
}
near(lavScores(fit), jacobian(loglik_pairs, coef(fit)), 1e-5)

# covariates (conditional.x = TRUE): the casewise pairwise loglikelihood of two
# ordered items and two numeric items
same_pml("f =~ u1 + u2 + y4 + y5 \n f ~ z")
loglik_mixed <- function(x, d = Mix) {
  lambda <- c(1, x[1:3])
  mean_z <- outer(d$z, lambda * x[4])
  R <- x[5] * tcrossprod(lambda)
  diag(R) <- c(1, 1, diag(R)[3:4] + x[6:7])
  th <- rbind(c(-Inf, x[8:9], Inf), c(-Inf, x[10:11], Inf))
  E <- cbind(d$y4 - x[12] - mean_z[, 3], d$y5 - x[13] - mean_z[, 4])
  cuts <- lapply(1:2, function(i) {
    cbind(th[i, d[[i]] + 1L], th[i, d[[i]] + 2L]) - mean_z[, i]
  })
  prob <- function(lo, up) pnorm(up) - pnorm(lo)
  # two ordered items: integrate over the first one
  both <- vapply(seq_len(nrow(d)), function(i) {
    r <- R[1, 2]
    integrate(function(v) {
      dnorm(v) * prob((cuts[[2]][i, 1] - r * v) / sqrt(1 - r^2),
                      (cuts[[2]][i, 2] - r * v) / sqrt(1 - r^2))
    }, max(cuts[[1]][i, 1], -9), min(cuts[[1]][i, 2], 9),
    rel.tol = 1e-10)$value
  }, numeric(1))
  out <- log(both)
  for (i in 1:2) {
    for (j in 1:2) {
      s <- R[j + 2, j + 2]
      b <- R[i, j + 2] / s
      v <- sqrt(1 - b * R[i, j + 2])
      out <- out + dnorm(E[, j], sd = sqrt(s), log = TRUE) +
        log(prob((cuts[[i]][, 1] - b * E[, j]) / v,
                 (cuts[[i]][, 2] - b * E[, j]) / v))
    }
  }
  S <- R[3:4, 3:4]
  out - log(2 * pi) - log(det(S)) / 2 - rowSums((E %*% solve(S)) * E) / 2
}
Mix <- Data[1:120, c("u1", "u2", "y4", "y5", "z")]
fit <- sem("f =~ u1 + u2 + y4 + y5 \n f ~ z", Mix, estimator = "PML",
           ordered = c("u1", "u2"), test = "none", baseline = FALSE,
           optim.gradient = "analytic")
order_x <- match(c("f=~u2", "f=~y4", "f=~y5", "f~z", "f~~f", "y4~~y4",
                   "y5~~y5", "u1|t1", "u1|t2", "u2|t1", "u2|t2", "y4~1",
                   "y5~1"), names(coef(fit)))
x <- coef(fit)[order_x]
scores <- jacobian(loglik_mixed, x)
near(colSums(scores), rep(0, 13), 0.02)
near(lavScores(fit)[, order_x], scores, 1e-4)
hess <- jacobian(function(x) {
  colSums(jacobian(loglik_mixed, x))
}, x, h = 1e-3)
expected <- sqrt(diag(solve(hess) %*% crossprod(scores) %*% solve(hess)))
near(sqrt(diag(vcov(fit)))[order_x] / expected, rep(1, 13), 0.01)

## estimator = "PML": the test statistic with covariates --------------------

pml <- function(model, shift = 0, scale = 1, ...) {
  sem(model, transform(Data[1:120, ], z = shift + scale * z),
      estimator = "PML", ordered = c("u1", "u2", "u3"), baseline = FALSE, ...)
}
model <- "f =~ u1 + u2 + u3 \n f ~ z"
fit <- pml(model)
test <- unlist(fit@test[[2]][c("stat", "df")])
# the origin and the unit of the covariate do not matter
near(unlist(pml(model, 2, 3)@test[[2]][c("stat", "df")]), test, 0.01)
# also with numeric items, and if the thresholds are restricted
set.seed(4)
One <- data.frame(z = rnorm(400))
fac <- 0.5 * One$z + rnorm(400)
for (v in c("y4", "y5", "u1", "u2")) One[[v]] <- fac + rnorm(400)
for (v in c("u1", "u2")) One[[v]] <- findInterval(One[[v]], c(0, 1))
mixed <- function(shift, scale = 1, extra = "", ...) {
  d <- transform(One, z = shift + scale * z)
  fit <- sem(paste("f =~ u1 + u2 + y4 + y5 \n f ~ z \n", extra), d,
             estimator = "PML", ordered = c("u1", "u2"), baseline = FALSE, ...)
  unlist(fit@test[[2]][c("stat", "df")])
}
near(mixed(2, 3), mixed(0), 0.01)
# (the thresholds are part of the test: another adjustment)
equal <- "u1 | a*t1 + b*t2 \n u2 | a*t1 + b*t2 \n u1 ~ 0*z \n u2 ~ 0*z"
near(mixed(0, 1, equal, ceq.simple = TRUE), mixed(0, 1, equal), 0.01)
# the mean of the unadjusted statistic, df / scaling factor, is the trace of
# U Gamma: the saturated model, evaluated at the moments of the model; the
# parameters x are the loadings, the slope, the variance, and the thresholds
check_mean <- function(fit, x, thresholds) {
  implied <- function(x) {
    R <- x[4] * tcrossprod(c(1, x[1:2]))
    c(R[lower.tri(R)], c(1, x[1:2]) * x[3], x[thresholds])
  }
  moments <- lavInspect(fit, "implied")
  values <- c(moments$res.cov[lower.tri(diag(3))], moments$res.slopes,
              moments$res.th)
  near(implied(x), values, 1e-5)
  saturated <- "u1 ~~ %f*u2 + %f*u3 \n u2 ~~ %f*u3
    u1 ~ %f*z \n u2 ~ %f*z \n u3 ~ %f*z
    u1 | %f*t1 + %f*t2 \n u2 | %f*t1 + %f*t2 \n u3 | %f*t1 + %f*t2"
  saturated <- do.call(sprintf, c(gsub("%f", "start(%f)", saturated),
                                  as.list(values)))
  free <- pml(saturated, test = "none", se = "none")
  at0 <- pml(saturated, test = "none", se = "none", optim.method = "none",
             optim.force.converged = TRUE)
  near(coef(at0), values, 1e-5)
  H <- lavInspect(at0, "information.observed")
  G <- solve(H) %*% lavInspect(at0, "information.first.order") %*% solve(H)
  D <- jacobian(implied, x)
  UG <- (H - H %*% D %*% solve(t(D) %*% H %*% D, t(D) %*% H)) %*% G
  lr <- 2 * (free@optim$logl - fit@optim$logl)
  test <- fit@test[[2]]
  near(test$df * lr / test$stat, sum(diag(UG)), 0.1)
}
est <- coef(fit)
free_names <- c("f=~u2", "f=~u3", "f~z", "f~~f")
th_names <- c("u1|t1", "u1|t2", "u2|t1", "u2|t2", "u3|t1", "u3|t2")
check_mean(fit, est[c(free_names, th_names)], 5:10)
# restricted thresholds (computed by another function)
model <- paste(model, "\n u1 | a*t1 + t2 \n u2 | a*t1 + t2")
fit <- pml(model)
near(unlist(pml(model, 0, 3)@test[[2]][c("stat", "df")]),
     unlist(fit@test[[2]][c("stat", "df")]), 0.01)
est <- parameterEstimates(fit)
est <- setNames(est$est, paste0(est$lhs, est$op, est$rhs))
check_mean(fit, est[c(free_names, th_names[-3])], c(5, 6, 5, 7:9))

## se = "none": the test statistics do not depend on se= --------------------

local({
  model <- "f =~ y1 + y2 + y3 + y4 + y5"
  incomplete <- Data
  incomplete$y2[Data$y1 > 2] <- NA
  test_stats <- function(...) {
    fit <- suppressWarnings(cfa(model, ...))
    unlist(lapply(fit@test, `[`, c("stat", "df", "scaling.factor")))
  }
  scaled <- c("satorra.bentler", "yuan.bentler", "yuan.bentler.mplus")
  cl <- list(cluster = "cl")
  w <- list(sampling.weights = "w")
  cases <- c(
    # complete data
    lapply(scaled, function(test) c(cl, test = test)),
    lapply(scaled, function(test) c(w, test = test)),
    lapply(scaled[-1], function(test) c(cl, w, test = test)),
    # missing data
    lapply(scaled[-1], function(test) c(cl, test = test, missing = "ml")),
    lapply(scaled[-1], function(test) c(cl, w, test = test, missing = "ml")),
    list(c(cl, missing = "robust.two.stage"),
         c(cl, w, missing = "robust.two.stage"),
         # the default test
         list(estimator = "MLR"), list(estimator = "MLM"), cl, w,
         c(cl, w), c(w, estimator = "ULS"), c(w, missing = "ml"))
  )
  for (args in cases) {
    data <- if (is.null(args$missing)) Data else incomplete
    args <- c(list(data = data), args)
    x <- do.call(test_stats, args)
    y <- do.call(test_stats, c(args, se = "none"))
    stopifnot(identical(names(x), names(y)), identical(is.na(x), is.na(y)))
    near(y[!is.na(y)], x[!is.na(x)], 1e-8)
  }
  # the observed information, also if it is set by the user
  args <- list(data = Data, cluster = "cl", se = "none")
  near(do.call(test_stats, args),
       do.call(test_stats, c(args, information = "observed")), 1e-8)
  # the information that the user sets is not changed
  expected <- c(args, information = "expected", test = "yuan.bentler")
  x <- do.call(test_stats, expected)
  near(x, do.call(test_stats, modifyList(expected, list(se = "default"))), 1e-8)
  y <- do.call(test_stats, c(args, test = "yuan.bentler"))
  stopifnot(any(abs(x - y) > 0.1))
})

## clusters: the noniterative estimators ------------------------------------

# every row is there twice, in one cluster: the standard errors (and the tests)
# of the data without the copies, up to the correction G / (G - 1)
local({
  model <- "f =~ y1 + y2 + y3 + y4 + y5"
  incomplete <- Data
  incomplete$y2[Data$y1 > 2] <- NA
  messages <- character(0)
  fit_model <- function(...) {
    messages <<- character(0)
    withCallingHandlers(cfa(model, ..., meanstructure = TRUE),
      warning = function(w) {
        messages <<- c(messages, gsub("\\s+", " ", conditionMessage(w)))
        invokeRestart("muffleWarning")
      })
  }
  twice <- function(data) {
    data$cl <- seq_len(nrow(data))
    rbind(data, data)
  }
  ses <- function(fit) sqrt(diag(vcov(fit)))
  adf <- "browne.residual.adf"
  stat <- function(fit) lavTest(fit, test = adf, output = "list")[[adf]]$stat
  for (estimator in c("IV", "JS", "MGM")) {
    gamma <- setNames(list("nt"), paste0(tolower(estimator), "_gamma"))
    for (missing in c("listwise", "robust.two.stage")) {
      data <- if (missing == "listwise") Data else incomplete
      for (group in list(NULL, "g")) {
        args <- list(estimator = estimator, missing = missing, group = group)
        one <- if (missing == "listwise") list(se = "robust") else list()
        one <- do.call(fit_model, c(list(data), args, one))
        two <- do.call(fit_model, c(list(twice(data)), args, cluster = "cl"))
        stopifnot(length(messages) == 0L)
        near(ses(two) / ses(one), rep(1, length(ses(one))), 0.03)
        near(stat(two) / stat(one), 1, 0.02)
        stopifnot(names(two@test)[2] == adf)
      }
    }
    # these versions ignore the clusters: there is a warning
    fit_model(incomplete, estimator = estimator, missing = "two.stage",
              cluster = "cl")
    stopifnot(any(grepl("ignore the clusters", messages)))
    fit_model(Data, estimator = estimator, cluster = "cl",
              estimator.args = gamma)
    stopifnot(any(grepl("ignore the clusters", messages)))
  }
})

## PML: ceq.simple = TRUE ----------------------------------------------------

# the same results as with explicit equality constraints
local({
  items <- paste0("o", 1:4)
  ordinal <- data.frame(z = Data$z, g = rep(1:2, length.out = nrow(Data)))
  for (j in 1:4) {
    y <- Data[[paste0("y", j)]]
    ordinal[[items[j]]] <- findInterval(y, quantile(y, c(0.3, 0.7))) + 1
  }
  pml <- function(model, ...) {
    suppressWarnings(sem(model, ordinal, ordered = items, estimator = "PML",
                         ...))
  }
  test_stats <- function(fit) {
    unlist(lapply(fit@test, `[`, c("stat", "df", "pvalue", "scaling.factor")))
  }
  free <- "f =~ o1 + o2 + o3 + o4"
  equal <- "f =~ o1 + a*o2 + a*o3 + o4 \n twice := 2 * a"
  for (args in list(
    list(equal),
    list(paste(equal, "\n f ~ z"), parameterization = "theta"),
    list(free, group = "g", group.equal = c("loadings", "thresholds"))
  )) {
    explicit <- do.call(pml, args)
    simple <- do.call(pml, c(args, ceq.simple = TRUE))
    stopifnot(lavInspect(simple, "converged"), simple@Model@ceq.simple.only,
              !explicit@Model@ceq.simple.only)
    x <- parameterEstimates(explicit)
    y <- parameterEstimates(simple)
    stopifnot(identical(x[c("lhs", "op", "rhs")], y[c("lhs", "op", "rhs")]))
    near(y$est, x$est, 1e-3)
    near(y$se, x$se, 1e-3)
    x <- test_stats(explicit)
    y <- test_stats(simple)
    stopifnot(identical(is.na(x), is.na(y)),
              !is.na(x[["mean.var.adjusted.stat"]]))
    near(y[!is.na(y)] / x[!is.na(x)], rep(1, sum(!is.na(x))), 0.01)
    near(lavScores(simple), lavScores(explicit), 0.01)
  }
  # difference test
  diff_test <- function(...) {
    fit <- pml(equal, ...)
    unlist(suppressWarnings(lavTestLRT(pml(free), fit))[2, 5:7])
  }
  near(diff_test(ceq.simple = TRUE), diff_test(), 1e-3)
})

## sampling weights and clusters together ------------------------------------

# the sandwich standard errors and the scaled test of a one-factor model, from
# the numerical derivatives of the weighted log-likelihood
own_sandwich <- function(y, w, cluster) {
  w <- w / mean(w)
  n <- nrow(y)
  p <- ncol(y)
  correction <- length(unique(cluster)) / (length(unique(cluster)) - 1)
  logl <- function(mean, cov) {
    e <- t(t(y) - mean)
    -0.5 * w * (p * log(2 * pi) + c(determinant(cov)$modulus) +
                  rowSums((e %*% solve(cov)) * e))
  }
  lower <- lower.tri(diag(p), TRUE)
  model <- function(x) {
    lambda <- c(1, x[seq_len(p - 1)])
    logl(x[p - 1 + seq_len(p)],
         x[2 * p] * tcrossprod(lambda) + diag(x[2 * p + seq_len(p)]))
  }
  saturated <- function(x) {
    cov <- matrix(0, p, p)
    cov[lower] <- x[-seq_len(p)]
    logl(x[seq_len(p)], cov + t(cov) - diag(diag(cov)))
  }
  sandwich <- function(fun, x) {
    k <- length(x)
    step <- function(i, h) replace(numeric(k), i, h)
    h <- 1e-4
    scores <- sapply(seq_len(k), function(i) {
      (fun(x + step(i, h)) - fun(x - step(i, h))) / (2 * h)
    })
    meat <- crossprod(rowsum(scores, cluster))
    h <- 1e-3
    total <- function(x) sum(fun(x))
    hessian <- outer(seq_len(k), seq_len(k), Vectorize(function(i, j) {
      a <- step(i, h)
      b <- step(j, h)
      (total(x + a + b) - total(x + a - b) - total(x - a + b) +
         total(x - a - b)) / (4 * h^2)
    }))
    bread <- solve(-hessian)
    list(se = sqrt(correction * diag(bread %*% meat %*% bread)),
         trace = correction * sum(bread * meat), logl = total(x))
  }
  mean <- colSums(w * y) / n
  cov <- crossprod(sqrt(w) * t(t(y) - mean)) / n
  list(model = function(x) sandwich(model, x),
       saturated = sandwich(saturated, c(mean, cov[lower])))
}

local({
  model <- "f =~ y1 + y2 + y3 + y4"
  fit_model <- function(...) {
    suppressWarnings(sem(..., sampling.weights = "w", cluster = "cl"))
  }
  # the default of estimator = "ML", and the independent computation
  fit <- fit_model(model, Data)
  own <- own_sandwich(as.matrix(Data[paste0("y", 1:4)]), Data$w, Data$cl)
  names <- c(paste0("f=~y", 2:4), paste0("y", 1:4, "~1"), "f~~f",
             paste0("y", 1:4, "~~y", 1:4))
  h0 <- own$model(coef(fit)[names])
  near(sqrt(diag(vcov(fit)))[names] / h0$se, rep(1, 12), 0.002)
  chisq <- 2 * (own$saturated$logl - h0$logl)
  near(fitMeasures(fit, "chisq"), chisq, 0.001)
  near(fitMeasures(fit, "chisq.scaled"),
       chisq / ((own$saturated$trace - h0$trace) / 2), 0.02)

  # the same as with estimator = "MLR"
  missing <- Data
  missing$y1[seq(1, n, 7)] <- NA
  covariate <- paste(model, "\n f ~ z")
  for (args in list(
    list(model, Data),
    list(covariate, Data),
    list(covariate, Data, conditional.x = TRUE),
    list(model, Data, group = "g"),
    list(model, Data, likelihood = "wishart"),
    list(model, missing, missing = "ml"),
    list("f =~ y1 + a*y2 + b*y3 + y4 \n a == b", Data)
  )) {
    ml <- do.call(fit_model, args)
    mlr <- do.call(fit_model, c(args, estimator = "MLR"))
    near(vcov(ml), vcov(mlr), 1e-8)
    near(fitMeasures(ml, "chisq.scaled"), fitMeasures(mlr, "chisq.scaled"),
         1e-6)
  }
  # without standard errors: the same test
  near(fitMeasures(fit_model(model, Data, se = "none"), "chisq.scaled"),
       fitMeasures(fit, "chisq.scaled"), 1e-6)
  # se = "robust.huber.white" uses the clusters, also without weights
  se <- lapply(c("robust.huber.white", "robust.cluster"), function(se) {
    vcov(sem(model, Data, cluster = "cl", se = se))
  })
  near(se[[1]], se[[2]], 1e-8)
  # missing = "ml": the standard errors of se = "standard" do not depend on the
  # clusters, and the scaled test does not depend on se=
  for (weights in list(NULL, "w")) {
    fit_missing <- function(...) {
      sem(model, missing, missing = "ml", sampling.weights = weights, ...)
    }
    standard <- fit_missing(se = "standard", cluster = "cl")
    near(vcov(standard), vcov(fit_missing(se = "standard")), 1e-8)
    near(fitMeasures(standard, "chisq.scaled"),
         fitMeasures(fit_missing(se = "robust.cluster", cluster = "cl"),
                     "chisq.scaled"), 1e-6)
  }
  # a choice of the user is respected
  options <- lavInspect(fit_model(model, Data, information = "expected"),
                        "options")
  stopifnot(options$information == "expected")
})
