# Checks of correctness: a result is compared with an independent computation,
# or with a rule that must hold. A rule returns differences and tolerances;
# it is broken if a difference is larger than its tolerance.
#
# The formulas here use only the model matrices and the raw data of a fitted
# model, never the sample statistics or the results that they check.

check <- function(difference, tolerance) {
  difference <- suppressWarnings(max(abs(difference)))
  if (is.na(difference)) difference <- Inf
  c(difference = difference, tolerance = tolerance)
}

# the largest difference of two named vectors; names must agree
apart <- function(a, b, relative = TRUE) {
  a <- flatten(a)
  b <- flatten(b)
  if (!length(a) || !setequal(names(a), names(b))) return(Inf)
  b <- b[names(a)]
  if (!identical(unname(is.na(a)), unname(is.na(b)))) return(Inf)
  same <- is.na(a) | a == b
  if (all(same)) return(0)
  max((abs(a - b) / if (relative) pmax(1, abs(a), abs(b)) else 1)[!same])
}

quiet_fit <- function(model, data, ..., fun = "sem") {
  suppressMessages(suppressWarnings(
    do.call(fun, list(model = model, data = data, ...))))
}
estimates <- function(fit, what = "est") {
  p <- parameterEstimates(fit)
  p <- p[!(p$op == "~~" & p$lhs %in% lavNames(fit, "ov.x")) &
           !(p$op == "~1" & p$lhs %in% lavNames(fit, "ov.x")), ]
  stats::setNames(p[[what]], parameter_names(p))
}
chisq <- function(fit) fitMeasures(fit, c("chisq", "df"))

## ---------------------------------------------------------------------------
## the normal model, from the model matrices (LISREL notation)

# the matrices of every block, with names; x = other values of the parameters
model_matrices <- function(fit, x = NULL) {
  model <- fit@Model
  if (!is.null(x)) model <- lavaan:::lav_model_set_parameters(model, x)
  end <- cumsum(model@nmat)
  lapply(seq_along(end), function(b) {
    k <- seq(end[b] - model@nmat[b] + 1, end[b])
    out <- lapply(k, function(i) {
      m <- model@GLIST[[i]]
      dimnames(m) <- model@dimNames[[i]]
      m
    })
    stats::setNames(out, names(model@GLIST)[k])
  })
}

# moments of the observed (y) and of the latent variables (eta) of one block
normal_moments <- function(m, x = NULL) {
  q <- ncol(m$lambda)
  beta <- if (is.null(m$beta)) matrix(0, q, q) else m$beta
  total <- solve(diag(q) - beta)
  alpha <- if (is.null(m$alpha)) numeric(q) else as.numeric(m$alpha)
  nu <- if (is.null(m$nu)) numeric(nrow(m$lambda)) else as.numeric(m$nu)
  cov_eta <- total %*% m$psi %*% t(total)
  mean_eta <- as.numeric(total %*% alpha)
  list(mean = nu + as.numeric(m$lambda %*% mean_eta),
       cov = m$lambda %*% cov_eta %*% t(m$lambda) + m$theta,
       mean_eta = mean_eta, cov_eta = cov_eta,
       cross = cov_eta %*% t(m$lambda),
       slopes = if (!is.null(m$gamma)) total %*% m$gamma,
       names = rownames(m$lambda), factors = colnames(m$lambda))
}

log_density <- function(y, mean, cov) {
  if (!length(mean)) return(rep(0, NROW(y)))
  r <- chol(cov)
  z <- backsolve(r, t(y) - mean, transpose = TRUE)
  -0.5 * length(mean) * log(2 * pi) - sum(log(diag(r))) - 0.5 * colSums(z^2)
}

# log-likelihood of each case (one level) given the covariates in 'x_names'
case_logl <- function(moments, y, x_names = character(0)) {
  y <- as.matrix(y)
  part <- function(names) {
    k <- match(names, moments$names)
    values <- y[, names, drop = FALSE]
    pattern <- apply(!is.na(values), 1, paste, collapse = " ")
    out <- numeric(nrow(y))
    for (p in unique(pattern)) {
      rows <- which(pattern == p)
      seen <- !is.na(values[rows[1], ])
      out[rows] <- log_density(values[rows, seen, drop = FALSE],
                               moments$mean[k[seen]],
                               moments$cov[k[seen], k[seen], drop = FALSE])
    }
    out
  }
  part(moments$names) - if (length(x_names)) part(x_names) else 0
}

# all values of one cluster as one normal vector: the mean, the covariance
# matrix, and the covariances with the factors of the two levels
cluster_vector <- function(w, b, y) {
  both <- c(w$names, setdiff(b$names, w$names))
  n <- nrow(y)
  only_b <- setdiff(b$names, w$names)
  row <- c(rep(seq_len(n), length(w$names)), rep(1, length(only_b)))
  name <- c(rep(w$names, each = n), only_b)
  value <- y[cbind(row, match(name, colnames(y)))]
  keep <- !is.na(value)
  row <- row[keep]
  name <- name[keep]
  iw <- match(name, w$names)
  ib <- match(name, b$names)
  pick <- function(m, i, j) {
    out <- m[cbind(c(i[row(diag(length(i)))]), c(j[col(diag(length(j)))]))]
    out[is.na(out)] <- 0
    matrix(out, length(i))
  }
  zero <- function(x) replace(x, is.na(x), 0)
  list(value = value[keep], name = name, row = row,
       mean = zero(w$mean[iw]) + zero(b$mean[ib]),
       cov = pick(w$cov, iw, iw) * outer(row, row, "==") +
         pick(b$cov, ib, ib),
       cross_w = function(i) {
         zero(w$cross[, iw, drop = FALSE]) *
           rep(row == i, each = nrow(w$cross))
       },
       cross_b = zero(b$cross[, ib, drop = FALSE]))
}

cluster_logl <- function(w, b, y, cluster, x_names = character(0)) {
  vapply(split(seq_len(nrow(y)), cluster), function(rows) {
    v <- cluster_vector(w, b, y[rows, , drop = FALSE])
    x <- v$name %in% x_names
    log_density(rbind(v$value), v$mean, v$cov) -
      log_density(rbind(v$value[x]), v$mean[x], v$cov[x, x, drop = FALSE])
  }, 0)
}

# the log-likelihood of each case or cluster, for a fitted model
unit_logl <- function(fit, data, x = NULL) {
  options <- lavInspect(fit, "options")
  blocks <- lapply(model_matrices(fit, x), normal_moments)
  labels <- lavInspect(fit, "group.label")
  groups <- if (length(labels)) lapply(labels, function(g) data[data$g == g, ])
  else list(data)
  x_names <- if (options$fixed.x) lavNames(fit, "ov.x") else character(0)
  unlist(lapply(seq_along(groups), function(g) {
    y <- groups[[g]]
    if (lavInspect(fit, "nlevels") == 1) {
      m <- blocks[[g]]
      return(case_logl(m, y[m$names], intersect(x_names, m$names)))
    }
    w <- blocks[[2 * g - 1]]
    b <- blocks[[2 * g]]
    cluster_logl(w, b, as.matrix(y[union(w$names, b$names)]), y$id,
                 intersect(x_names, union(w$names, b$names)))
  }))
}

# log-likelihood, and standard errors from numerical derivatives of it
rule_likelihood <- function(model, data, ..., se = TRUE) {
  d <- bench_data(data)
  fit <- quiet_fit(model, d, meanstructure = TRUE, information = "observed",
                   ...)
  out <- list(`log-likelihood` =
                check(sum(unit_logl(fit, d)) - as.numeric(logLik(fit)), 1e-5))
  if (se) {
    x <- coef(fit)
    logl <- function(x) unit_logl(fit, d, x)
    bread <- solve(-numDeriv::hessian(function(x) sum(logl(x)), x,
                                      method.args = list(r = 2)))
    if (lavInspect(fit, "options")$se == "standard") {
      expected <- sqrt(diag(bread))
    } else {
      scores <- numDeriv::jacobian(logl, x, method = "simple",
                                   method.args = list(eps = 1e-5))
      if (!is.null(list(...)$cluster) && nrow(scores) == nrow(d)) {
        scores <- rowsum(scores, d$id)
      }
      n <- nrow(scores)
      correction <- if (is.null(list(...)$cluster) ||
                          lavInspect(fit, "nlevels") > 1) 1 else n / (n - 1)
      expected <- sqrt(diag(bread %*% crossprod(scores) %*% bread) *
                         correction)
    }
    out$`standard errors` <- check(sqrt(diag(vcov(fit))) / expected - 1, 1e-3)
  }
  out
}

# E(eta | y) and the maximum of p(y | eta), for a normal model
rule_scores <- function(model, data, ...) {
  d <- bench_data(data)
  fit <- quiet_fit(model, d, meanstructure = TRUE, ...)
  blocks <- lapply(model_matrices(fit), normal_moments)
  labels <- lavInspect(fit, "group.label")
  groups <- if (length(labels)) lapply(labels, function(g) d[d$g == g, ]) else
    list(d)
  out <- list()
  as_list <- function(x) if (is.list(x)) x else list(x)
  if (lavInspect(fit, "nlevels") == 1) {
    s <- as_list(lavPredict(fit))
    for (g in seq_along(groups)) {
      m <- blocks[[g]]
      y <- as.matrix(groups[[g]][m$names])
      own <- t(apply(y, 1, function(v) {
        k <- !is.na(v)
        if (!any(k)) return(rep(NA_real_, length(m$mean_eta)))
        m$mean_eta + m$cross[, k, drop = FALSE] %*%
          solve(m$cov[k, k], v[k] - m$mean[k])
      }))
      colnames(own) <- m$factors
      if (nrow(own) == 1) own <- t(own)
      own <- own[, colnames(s[[g]]), drop = FALSE]
      out[[paste("scores, group", g)]] <- check(unname(own) -
                                                  unname(unclass(s[[g]])),
                                                1e-5)
    }
    return(out)
  }
  s1 <- as_list(lavPredict(fit, level = 1))
  s2 <- as_list(lavPredict(fit, level = 2))
  for (g in seq_along(groups)) {
    w <- blocks[[2 * g - 1]]
    b <- blocks[[2 * g]]
    y <- as.matrix(groups[[g]][union(w$names, b$names)])
    id <- factor(groups[[g]]$id, unique(groups[[g]]$id))
    own1 <- matrix(NA, nrow(y), length(w$factors), dimnames = list(NULL,
                                                                   w$factors))
    own2 <- matrix(NA, nlevels(id), length(b$factors),
                   dimnames = list(NULL, b$factors))
    for (j in seq_len(nlevels(id))) {
      rows <- which(as.integer(id) == j)
      v <- cluster_vector(w, b, y[rows, , drop = FALSE])
      e <- solve(v$cov, v$value - v$mean)
      own2[j, ] <- b$mean_eta + v$cross_b %*% e
      for (i in seq_along(rows)) {
        own1[rows[i], ] <- w$mean_eta + v$cross_w(i) %*% e
      }
    }
    for (l in 1:2) {
      own <- list(own1, own2)[[l]]
      s <- list(s1, s2)[[l]][[g]]
      if (ncol(s)) {
        out[[paste0("scores, group ", g, ", level ", l)]] <-
          check(unname(own[, colnames(s), drop = FALSE]) - unname(unclass(s)),
                1e-5)
      }
    }
  }
  out
}

## ---------------------------------------------------------------------------
## rules

# integer weights are the same as replicated rows (not for the standard errors
# and weight matrices of the WLS family: there they are sampling weights)
rule_weights <- function(model, ..., test = FALSE, tolerance = 1e-4) {
  # (with weights, a mean structure is the default)
  standard <- c(list(meanstructure = TRUE), if (test) list(se = "standard"))
  fit <- function(data, ...) {
    do.call(quiet_fit, c(list(model, bench_data(data), ...), standard))
  }
  a <- fit("one", sampling.weights = "k",
           sampling.weights.normalization = "none", ...)
  b <- fit("one_replicated", ...)
  out <- list(estimates = check(apart(estimates(a), estimates(b)), tolerance))
  if (test) {
    out$`standard errors` <- check(apart(estimates(a, "se"),
                                         estimates(b, "se")), tolerance)
    out$`chi-square` <- check(apart(chisq(a), chisq(b)), tolerance)
  }
  out
}

# cases without any observed item are ignored: the results are the same after
# deleting them (also with weights and clusters)
rule_empty <- function(model, data, items, ..., tolerance = 1e-4) {
  d <- bench_data(data)
  d$wt <- 0.5 + seq_len(nrow(d)) %% 3
  d[seq(3, nrow(d), 40), items] <- NA
  empty <- rowSums(!is.na(d[items])) == 0
  a <- quiet_fit(model, d, ...)
  b <- quiet_fit(model, d[!empty, ], ...)
  out <- list(
    estimates = check(apart(estimates(a), estimates(b)), tolerance),
    tests = check(apart(all_tests(a), all_tests(b)), 1e-3),
    n = check(lavInspect(a, "ntotal") - lavInspect(b, "ntotal"), 1e-6))
  if (a@Model@estimator == "ML") {
    out$`log-likelihood` <- check(logLik(a) - logLik(b), 1e-3)
  }
  if (lavInspect(a, "options")$se != "none") {
    out$`standard errors` <- check(apart(estimates(a, "se"),
                                         estimates(b, "se")), tolerance)
  }
  out
}

# the largest loglikelihood of the normal distribution (saturated model) with
# missing values, by the EM algorithm; also if two variables are never observed
# together
saturated_logl <- function(y) {
  y <- as.matrix(y)
  y <- y[rowSums(!is.na(y)) > 0, ]
  id <- apply(1 * !is.na(y), 1, paste, collapse = "")
  mu <- colMeans(y, na.rm = TRUE)
  sigma <- diag(apply(y, 2, var, na.rm = TRUE))
  old <- -Inf
  for (i in 1:5000) {
    full <- y
    extra <- 0 * sigma
    logl <- 0
    for (rows in split(seq_len(nrow(y)), id)) {
      o <- !is.na(y[rows[1], ])
      s <- sigma[o, o, drop = FALSE]
      r <- sweep(y[rows, o, drop = FALSE], 2, mu[o])
      logl <- logl - 0.5 * sum((r %*% solve(s)) * r) - 0.5 * length(rows) *
        (sum(o) * log(2 * pi) + log(det(s)))
      if (all(o)) next
      b <- sigma[!o, o, drop = FALSE] %*% solve(s)
      full[rows, !o] <- sweep(r %*% t(b), 2, mu[!o], "+")
      extra[!o, !o] <- extra[!o, !o] + length(rows) *
        (sigma[!o, !o] - b %*% sigma[o, !o, drop = FALSE])
    }
    if (logl - old < 1e-8) break
    old <- logl
    mu <- colMeans(full)
    sigma <- (crossprod(sweep(full, 2, mu)) + extra) / nrow(y)
  }
  logl
}

# y1 and y2 are never observed together: the loglikelihood of the saturated
# model, and the chi-square, in one or several groups. strong: y1 and y2 have a
# strong relation with the other items (a covariance of 0 is then impossible)
rule_coverage <- function(items, ..., strong = FALSE, tolerance = 1e-3) {
  d <- bench_data("one")
  if (strong) for (v in items) d[[v]] <- d$y1 + 0.4 * d[[v]] + d$y4
  odd <- seq_len(nrow(d)) %% 4 < 2
  d[odd, items[1]] <- NA
  d[!odd, items[2]] <- NA
  fit <- quiet_fit(paste("f =~", paste(items, collapse = " + ")), d, ...)
  groups <- if (fit@Data@ngroups > 1) split(d[items], d$g) else list(d[items])
  h1 <- sum(vapply(groups, saturated_logl, 0))
  m <- fitMeasures(fit, c("logl", "unrestricted.logl", "chisq"))
  list(saturated = check(m[[2]] - h1, tolerance),
       `chi-square` = check(m[[3]] - 2 * (h1 - m[[1]]), 2 * tolerance))
}

# all test statistics of a fitted model, also the scaled ones
all_tests <- function(fit) {
  unlist(lapply(lavInspect(fit, "test"), function(t) t[c("stat", "df")]))
}

# frequency weights are the same as replicated rows: also the weight matrices,
# the scaled tests and the robust standard errors (not for the default ones of
# estimator ML: there they are always sampling weights)
rule_frequency <- function(model, ..., errors = TRUE, tolerance = 1e-3) {
  a <- quiet_fit(model, bench_data("one"), sampling.weights = "k",
                 sampling.weights.normalization = "none",
                 sampling.weights.type = "frequency", meanstructure = TRUE, ...)
  b <- quiet_fit(model, bench_data("one_replicated"), meanstructure = TRUE,
                 ...)
  out <- list(
    estimates = check(apart(estimates(a), estimates(b)), tolerance),
    tests = check(apart(all_tests(a), all_tests(b)), tolerance))
  if (errors) {
    out$`standard errors` <- check(apart(estimates(a, "se"),
                                         estimates(b, "se")), tolerance)
  }
  out
}

# the origin of the covariates does not change the tests
rule_origin <- function(model, data, covariates, ...) {
  d <- e <- bench_data(data)
  e[covariates] <- d[covariates] + 3
  list(tests = check(apart(all_tests(quiet_fit(model, d, ...)),
                           all_tests(quiet_fit(model, e, ...))), 1e-2))
}

# scaled tests and difference tests do not depend on conditional.x (one level:
# not the test of Satorra and Bentler, with another Gamma matrix)
rule_scaled_condx <- function(model, restricted, data, sb = FALSE, ...) {
  tests <- function(conditional_x) {
    fit <- lapply(c(model, restricted), quiet_fit, bench_data(data),
                  estimator = "MLR", conditional.x = conditional_x, ...)
    lrt <- function(method, ...) {
      lavTestLRT(fit[[1]], fit[[2]], method = method, ...)[2, "Chisq diff"]
    }
    c(sb = if (sb) lavTest(fit[[1]], "satorra.bentler")$satorra.bentler$stat,
      lrt2000 = lrt("satorra.2000", scaled.shifted = FALSE),
      lrt2010 = lrt("satorra.bentler.2010"))
  }
  a <- tests(TRUE)
  list(finite = check(sum(!is.finite(a) | a <= 0), 0.5),
       tests = check(apart(a, tests(FALSE)), 1e-2))
}

# a difference test does not depend on the way in which the larger model (model)
# and the smaller model (restricted) are written: each of them is one model,
# written in one or more ways
rule_difference <- function(model, restricted, data, ..., lrt = list(),
                            tolerance = 1e-3) {
  fit <- function(m) quiet_fit(m, bench_data(data), ...)
  larger <- lapply(model, fit)
  smaller <- lapply(restricted, fit)
  one <- function(a, b) {
    out <- do.call(lavTestLRT, c(list(larger[[a]], smaller[[b]]), lrt,
                                 list(model_names = c("larger", "smaller"))))
    unlist(out[2, c("Chisq diff", "Df diff")])
  }
  test <- cbind(vapply(seq_along(smaller), one, numeric(2L), a = 1L),
                vapply(seq_along(larger)[-1L], one, numeric(2L), b = 1L))
  list(finite = check(sum(!is.finite(test) | test <= 0), 0.5),
       tests = check(apply(test, 1L, function(x) diff(range(x)) / max(1, x)),
                     tolerance))
}

# two degrees of freedom: the p values of the tests of Foldnes, Moss and
# Gronneberg are integrals over the angle of two normal variables
rule_fmg <- function(seeds) {
  p <- vapply(seeds, function(seed) {
    set.seed(seed)
    f <- rnorm(200)
    d <- as.data.frame(sapply(c(y1 = 1, y2 = 0.8, y3 = 0.9, y4 = 0.7),
                              function(l) l * f + rexp(200)))
    fit <- quiet_fit("f =~ y1 + y2 + y3 + y4", d, test = c("all", "pall"))
    l <- Re(eigen(lavInspect(fit, "ugamma"))$values)[1:2]
    stat <- fit@test$standard$stat
    own <- function(l) {
      angle <- (seq_len(5000) - 0.5) * pi / 5000
      mean(exp(-0.5 * stat / (l[1] * cos(angle)^2 + l[2] * sin(angle)^2)))
    }
    c(fit@test$all$pvalue, fit@test$pall$pvalue,
      own(l), own((l + mean(l)) / 2))
  }, numeric(4L))
  list(`p values` = check(p[1:2, ] - p[3:4, ], 1e-6))
}

# the U and UGamma matrices do not need a test
rule_no_test <- function(model, data, ...) {
  a <- quiet_fit(model, bench_data(data), ...)
  b <- quiet_fit(model, bench_data(data), test = "none", ...)
  out <- lapply(c(UGamma = "ugamma", U = "ufromugamma"), function(what) {
    check(c(lavInspect(a, what)) - c(lavInspect(b, what)), 1e-6)
  })
  out
}

# with ML, conditional.x = TRUE and FALSE are the same model
rule_condx <- function(model, data, ...) {
  a <- quiet_fit(model, bench_data(data), conditional.x = TRUE, ...)
  b <- quiet_fit(model, bench_data(data), conditional.x = FALSE,
                 meanstructure = TRUE, ...)
  out <- list(
    estimates = check(apart(estimates(a), estimates(b)), 1e-3),
    `standard errors` = check(apart(estimates(a, "se"), estimates(b, "se")),
                              1e-3),
    `chi-square` = check(apart(chisq(a), chisq(b)), 1e-3),
    `log-likelihood` = check(as.numeric(logLik(a)) - as.numeric(logLik(b)),
                             1e-3))
  if (!length(lavNames(a, "lv"))) return(out)
  # a case with covariates only has scores with conditional.x = FALSE (N110)
  for (l in seq_len(lavInspect(a, "nlevels"))) for (m in c("EBM", "ML")) {
    out[[paste("scores", m, "level", l)]] <-
      check(apart(lavPredict(a, method = m, level = l),
                  lavPredict(b, method = m, level = l)), 1e-2)
  }
  out
}

# the units of the variables do not change the fit, the standardized solution,
# nor the z values of the residuals and the correlation residuals
rule_units <- function(model, data, factors, ...) {
  d <- e <- bench_data(data)
  for (v in names(factors)) e[[v]] <- d[[v]] * factors[[v]]
  a <- quiet_fit(model, d, ...)
  b <- quiet_fit(model, e, ...)
  std <- function(f) {
    s <- standardizedSolution(f)
    s <- s[s$op != "~1", ]
    stats::setNames(s$est.std, parameter_names(s))
  }
  # (with many observations, a z value depends on small differences of the
  # estimates)
  residuals <- function(f) {
    out <- lapply(c("raw", "cor.bentler"), function(type) {
      r <- lavResiduals(f, type = type, summary = FALSE)
      if (!is.null(r$type)) r <- list(r)
      lapply(r, function(x) x[grepl("[.]z$", names(x))])
    })
    out <- unlist(out)
    replace(out, is.na(out), 0)
  }
  baseline <- function(f) {
    if (length(f@baseline) == 0L) return(0)
    suppressWarnings(fitMeasures(f, "baseline.chisq"))
  }
  list(`chi-square` = check(apart(chisq(a), chisq(b)), 1e-3),
       baseline = check(apart(baseline(a), baseline(b)), 1e-3),
       standardized = check(apart(std(a), std(b)), 1e-3),
       residuals = check(apart(residuals(a), residuals(b)), 0.05))
}

# the order of the rows and of the columns changes nothing
# likelihood = "wishart" (S has the divisor n - 1) is the normal likelihood
# (divisor n) for data where the deviations from the mean are multiplied by
# sqrt(n / (n - 1)); the test statistic and the information have the factor
# n - 1, not n
rule_wishart <- function(model, data, ...) {
  d <- e <- bench_data(data)
  n <- nrow(d)
  num <- vapply(d, function(x) is.numeric(x) && length(unique(x)) > 5, NA)
  num[c("k", "w", "g")] <- FALSE
  for (v in names(d)[num[names(d)]]) {
    e[[v]] <- mean(d[[v]]) + (d[[v]] - mean(d[[v]])) * sqrt(n / (n - 1))
  }
  a <- quiet_fit(model, d, likelihood = "wishart", meanstructure = TRUE, ...)
  b <- quiet_fit(model, e, meanstructure = TRUE, ...)
  scaling <- function(f) {
    out <- unlist(lapply(lavInspect(f, "test"), "[[", "scaling.factor"))
    c(one = 1, out)
  }
  list(estimates = check(apart(estimates(a), estimates(b)), 1e-3),
       `standard errors` = check(apart(estimates(a, "se") * sqrt((n - 1) / n),
                                       estimates(b, "se")), 1e-3),
       `chi-square` = check(apart(chisq(a) * c(n / (n - 1), 1), chisq(b)),
                            1e-3),
       `scaling factor` = check(apart(scaling(a), scaling(b)), 1e-3))
}
rule_order <- function(model, data, ...) {
  d <- bench_data(data)
  set.seed(1)
  rows <- sample(nrow(d))
  labels <- if (!is.null(list(...)$group)) c("b", "a")
  a <- quiet_fit(model, d, group.label = labels, ...)
  b <- quiet_fit(model, d[rows, rev(names(d))], group.label = labels, ...)
  list(estimates = check(apart(estimates(a), estimates(b)), 1e-4),
       `standard errors` = check(apart(estimates(a, "se"),
                                       estimates(b, "se")), 1e-3),
       `chi-square` = check(apart(chisq(a), chisq(b)), 1e-3))
}

# without equal parameters, several groups are the same as separate models
# (model: one for both groups, or one for each group)
# groups with a different size (300 and 30)
data_one_unequal <- function(seed = 1) {
  d <- data_one(seed, n = 600)
  d[d$g == "b" | cumsum(d$g == "a") <= 30, ]
}
rule_groups <- function(model, data, labels = c("b", "a"), ...) {
  d <- bench_data(data)
  joint <- if (length(model) > 1 || grepl("level:", model)) {
    paste("group:", labels, "\n", model, collapse = "\n")
  } else {
    model
  }
  a <- quiet_fit(joint, d, group = "g", group.label = labels,
                 meanstructure = TRUE, ...)
  model <- rep_len(model, 2)
  s <- lapply(1:2, function(i) {
    quiet_fit(model[i], d[d$g == labels[i], ], meanstructure = TRUE, ...)
  })
  values <- function(what) {
    unlist(lapply(1:2, function(g) {
      e <- estimates(s[[g]], what)
      stats::setNames(e, sub("/1/", paste0("/", g, "/"), names(e)))
    }))
  }
  scores <- function(f) lapply(seq_len(lavInspect(f, "nlevels")), function(l) {
    lavPredict(f, level = l)
  })
  # (the loglikelihood of the model and of the saturated model)
  logl <- function(f) {
    m <- fitMeasures(f)
    m[names(m) %in% c("logl", "unrestricted.logl")]
  }
  logl_diff <- logl(a) - logl(s[[1]]) - logl(s[[2]])
  joint <- scores(a)
  apart_scores <- unlist(lapply(1:2, function(g) {
    own <- scores(s[[g]])
    vapply(seq_along(own), function(l) {
      apart(unname(unclass(joint[[l]][[g]])), unname(unclass(own[[l]])))
    }, 0)
  }))
  list(estimates = check(apart(estimates(a), values("est")), 1e-3),
       `standard errors` = check(apart(estimates(a, "se"), values("se")),
                                 1e-3),
       `chi-square` = check(apart(chisq(a), chisq(s[[1]]) + chisq(s[[2]])),
                            1e-3),
       `log-likelihood` = check(max(0, abs(logl_diff)), 1e-2),
       scores = check(apart_scores, 1e-2))
}

# "group: label": neither the order of the blocks nor that of the groups in the
# data matters (the parameters are named by the labels)
rule_labels <- function(blocks, data, ...) {
  d <- bench_data(data)
  values <- function(order, first) {
    fit <- quiet_fit(paste("group:", order, "\n", blocks[order],
                           collapse = "\n"),
                     d[order(d$g != first), ], group = "g", ...)
    p <- parameterEstimates(fit)
    label <- p$group
    if (is.numeric(label)) label <- lavInspect(fit, "group.label")[label]
    p$group <- label
    list(est = stats::setNames(p$est, row_names(p)),
         chisq = chisq(fit))
  }
  want <- values(names(blocks), names(blocks)[1])
  got <- values(rev(names(blocks)), names(blocks)[1])
  also <- values(names(blocks), names(blocks)[2])
  list(`order of the blocks` = check(c(apart(got$est, want$est),
                                       apart(got$chisq, want$chisq)), 1e-3),
       `order of the data` = check(c(apart(also$est, want$est),
                                     apart(also$chisq, want$chisq)), 1e-3))
}
row_names <- function(p) {
  level <- if (is.null(p$level)) 1 else p$level
  make.unique(paste0(p$lhs, p$op, p$rhs, ".", p$group, ".", level))
}

# syntax of a saturated level: the covariance matrix is LL', therefore it is
# positive semidefinite, like the one of the h1 model
saturated <- function(v, l) {
  k <- seq_along(v)
  factor <- paste0("l", l, k)
  paste(c(paste0(factor, " =~ NA*", vapply(k, function(i) {
    paste(v[i:length(v)], collapse = " + ")
  }, "")), paste0(factor, " ~~ 1*", factor), paste0(v, " ~~ 0*", v),
  if (length(k) > 1) utils::combn(factor, 2, paste, collapse = " ~~ 0*")),
  collapse = "\n")
}

# the loglikelihood of the h1 model of two-level data is the maximum
rule_h1 <- function(names, data, ...) {
  fit <- quiet_fit(paste("level: 1\n", saturated(names[[1]], 1),
                         "\nlevel: 2\n", saturated(names[[2]], 2)),
                   bench_data(data), cluster = "id", fixed.x = FALSE,
                   se = "none", baseline = FALSE, fit.by.level = FALSE, ...)
  logl <- fitMeasures(fit, c("logl", "unrestricted.logl"))
  list(`chi-square` = check(2 * (logl[[1]] - logl[[2]]), 1e-3))
}

# congeneric items ('items': a list with the names for every factor):
# cov(a, factor) * cov(b, factor) / var(factor) = cov(a, b)
rule_cov_all <- function(model, data, items, ...) {
  value <- lavInspect(quiet_fit(model, bench_data(data), ...), "cov.all")
  if (!is.list(value)) value <- list(value)
  difference <- lapply(value, function(v) {
    lapply(intersect(names(items), colnames(v)), function(f) {
      y <- items[[f]]
      own <- tcrossprod(v[y, f]) / v[f, f]
      (own - v[y, y])[lower.tri(own)]
    })
  })
  list(covariances = check(unlist(difference), 1e-8))
}

# the chi-square of a single level is a likelihood ratio statistic: the other
# level is saturated ('names': the variables of the two levels)
rule_levels <- function(within, between, names, data, ...) {
  d <- bench_data(data)
  model <- function(w, b) paste("level: 1\n", w, "\nlevel: 2\n", b)
  fit <- quiet_fit(model(within, between), d, cluster = "id", ...)
  own <- list(model(within, saturated(names[[2]], 2)),
              model(saturated(names[[1]], 1), between))
  out <- lapply(1:2, function(l) {
    ref <- quiet_fit(own[[l]], d, cluster = "id", fixed.x = FALSE, se = "none",
                     baseline = FALSE, fit.by.level = FALSE)
    a <- fitMeasures(fit, c("chisq", "df"), level = l)
    check(apart(a, chisq(ref)), 5e-3)
  })
  stats::setNames(out, paste("chi-square, level", 1:2))
}

# scores of a case do not depend on the other rows of newdata
rule_newdata <- function(model, data, ...) {
  d <- bench_data(data)
  fit <- quiet_fit(model, d, ...)
  out <- list()
  for (m in c("EBM", "ML", "EAP")) {
    s <- unclass(lavPredict(fit, newdata = d, method = m))
    value <- function(e) unname(unclass(lavPredict(fit, newdata = e,
                                                   method = m)))
    s <- unname(s)
    attributes(s) <- attributes(s)["dim"]
    apart_rows <- function(rows, e = d[rows, ]) {
      v <- value(e)
      attributes(v) <- attributes(v)["dim"]
      apart(v, s[rows, , drop = FALSE])
    }
    rows <- c(400, 1, 7, 7, 200)
    out[[paste(m, "some rows")]] <- check(apart_rows(rows), 1e-5)
    out[[paste(m, "one row")]] <- check(apart_rows(11), 1e-5)
    out[[paste(m, "columns")]] <-
      check(apart_rows(1:400, d[rev(names(d))]), 1e-5)
  }
  out
}

# estimator = "MML" and EAP scores: integration over a fine grid
rule_integration <- function() {
  d <- bench_data("one")
  y <- paste0("u", 1:3)
  fit <- quiet_fit("f =~ u1 + u2 + u3", d, estimator = "MML", ordered = y,
                   integration.ngh = 31)
  m <- model_matrices(fit)[[1]]
  link <- lavInspect(fit, "options")$link
  cdf <- if (link == "logit") plogis else pnorm
  eta <- seq(-10, 10, length.out = 4001) * sqrt(m$psi[1])
  prior <- dnorm(eta, 0, sqrt(m$psi[1])) * (eta[2] - eta[1])
  p <- matrix(prior, length(eta), nrow(d))
  scale <- sqrt(diag(m$theta))
  for (j in 1:3) {
    tau <- c(-Inf, m$tau[startsWith(rownames(m$tau), y[j])], Inf)
    at <- function(k) cdf(outer(-m$lambda[j, 1] * eta, tau[k], "+") / scale[j])
    p <- p * (at(d[[y[j]]] + 1) - at(d[[y[j]]]))
  }
  list(`log-likelihood` = check(sum(log(colSums(p))) - as.numeric(logLik(fit)),
                                1e-2))
}

rule_eap <- function() {
  d <- bench_data("one")
  y <- paste0("u", 1:3)
  fit <- quiet_fit("f =~ u1 + u2 + u3", d, ordered = y,
                   parameterization = "theta")
  m <- model_matrices(fit)[[1]]
  sd <- sqrt(m$psi[1])
  eta <- seq(-12, 12, length.out = 6001) * sd
  p <- matrix(dnorm(eta, 0, sd), length(eta), nrow(d))
  for (j in 1:3) {
    tau <- c(-Inf, m$tau[startsWith(rownames(m$tau), y[j])], Inf)
    at <- function(k) pnorm(outer(-m$lambda[j, 1] * eta, tau[k], "+"))
    p <- p * (at(d[[y[j]]] + 1) - at(d[[y[j]]]))
  }
  list(EAP = check(as.numeric(lavPredict(fit, method = "EAP")) -
                     colSums(p * eta) / colSums(p), 1e-3))
}

# polychoric correlations: the maximum of the likelihood given the thresholds
rule_polychoric <- function() {
  d <- bench_data("one")
  own <- function(a, b) {
    n <- table(a, b)
    cut <- function(v) c(-Inf, qnorm(cumsum(table(v)) / length(v)))
    ta <- cut(a)
    tb <- cut(b)
    ta[length(ta)] <- tb[length(tb)] <- Inf
    logl <- function(r) {
      # P(b in a category | a), integrated over a
      total <- 0
      for (i in seq_len(nrow(n))) for (j in seq_len(ncol(n))) {
        p <- integrate(function(z) {
          dnorm(z) * (pnorm((tb[j + 1] - r * z) / sqrt(1 - r^2)) -
                        pnorm((tb[j] - r * z) / sqrt(1 - r^2)))
        }, ta[i], ta[i + 1], rel.tol = 1e-10)$value
        total <- total + n[i, j] * log(p)
      }
      total
    }
    optimize(logl, c(-0.99, 0.99), maximum = TRUE, tol = 1e-8)$maximum
  }
  r <- lavCor(d[c("u1", "u3", "u4")], ordered = TRUE)
  list(correlations = check(c(r[1, 2] - own(d$u1, d$u3),
                              r[1, 3] - own(d$u1, d$u4)), 1e-4))
}

## ---------------------------------------------------------------------------
## sam(), and the arguments of the fitting functions

# the regressions of a model fitted by sam()
sam_paths <- function(fit, what = "est") {
  p <- parTable(fit)
  p <- p[p$op == "~" & p$free > 0, ]
  stats::setNames(p[[what]], paste(p$lhs, p$rhs, p$block))
}
sam_same <- function(a, b, tolerance = 1e-3) {
  test <- function(fit) vapply(fit@test, function(x) x$stat[1], 0)
  list(estimates = check(apart(sam_paths(a), sam_paths(b)), tolerance),
       `standard errors` = check(apart(sam_paths(a, "se"), sam_paths(b, "se")),
                                 tolerance),
       tests = check(apart(test(a), test(b)), 10 * tolerance))
}

# the means of the covariates do not matter (the intercepts are free)
# a saturated two-level model with ordered items: the implied moments are the
# sample moments, and those from the estimates in the scale of the statistics
# (within variances of 1)
rule_implied_two <- function(v) {
  all <- paste(vapply(seq_along(v), function(i) {
    paste(v[i], "~~", paste(v[i:length(v)], collapse = " + "))
  }, ""), collapse = "\n")
  fit <- quiet_fit(paste("level: 1", all, "level: 2", all, sep = "\n"),
                   bench_data("two"), cluster = "id", ordered = v,
                   estimator = "WLSMV", se = "none", test = "none")
  sigma <- lapply(model_matrices(fit), `[[`, "theta") # (no factors)
  scale <- 1 / sqrt(diag(sigma[[1]]))
  implied <- lavInspect(fit, "implied")[[2]]
  sample <- lavInspect(fit, "sampstat")[[2]]
  list(estimates = check(implied$cov[v, v] -
                           (sigma[[2]] * outer(scale, scale))[v, v], 1e-6),
       sample = check(implied$cov[v, v] - sample$cov[v, v], 1e-3),
       thresholds = check(implied$th - sample$th, 1e-3))
}
rule_sam_origin <- function(model, data, ..., shift = c(x = 3, z = -5),
                            method = "global") {
  d <- e <- bench_data(data)
  for (v in intersect(names(shift), names(d))) e[[v]] <- d[[v]] + shift[[v]]
  sam_same(quiet_fit(model, d, fun = "sam", sam.method = method, ...),
           quiet_fit(model, e, fun = "sam", sam.method = method, ...))
}

# frequency weights are the same as replicated rows
rule_sam_weights <- function(model, ...) {
  sam_same(quiet_fit(model, bench_data("one"), fun = "sam",
                     sampling.weights = "k",
                     sampling.weights.normalization = "none",
                     sampling.weights.type = "frequency", ...),
           quiet_fit(model, bench_data("one_replicated"), fun = "sam", ...))
}

# the standard errors are similar to the robust ones of sem()
rule_sam_se <- function(model, data, ..., method = "local") {
  a <- quiet_fit(model, bench_data(data), fun = "sam", sam.method = method,
                 ...)
  b <- quiet_fit(model, bench_data(data), estimator = "MLR", ...)
  list(estimates = check(apart(sam_paths(a), sam_paths(b)), 0.1),
       `ratio of the standard errors` =
         check(log(sam_paths(a, "se") / sam_paths(b, "se")), 0.15))
}

# without equal parameters: the same as sam() for the data of each group, also
# the standard errors
rule_sam_groups <- function(model, data, ...) {
  d <- bench_data(data)
  a <- quiet_fit(model, d, fun = "sam", group = "g", ...)
  b <- lapply(unique(d$g), function(g) {
    quiet_fit(model, d[d$g == g, ], fun = "sam", ...)
  })
  differences <- function(what) {
    unname(sam_paths(a, what)) - unlist(lapply(b, sam_paths, what))
  }
  list(estimates = check(differences("est"), 1e-3),
       `standard errors` = check(differences("se"), 1e-3))
}

# an ordered variable in the structural part: the thresholds (and the
# regressions) are close to those of sem(), for any mean of the covariates
rule_sam_ordered <- function(model, data, y, ..., method = "local") {
  d <- bench_data(data)
  d[[y]] <- findInterval(d[[y]], quantile(d[[y]], c(0.3, 0.7)))
  fits <- list(quiet_fit(model, d, fun = "sam", sam.method = method,
                         ordered = y, ...),
               quiet_fit(model, d, ordered = y, ...))
  pars <- lapply(fits, function(fit) {
    pt <- parTable(fit)
    pt[pt$op %in% c("~", "|") & pt$free > 0, c("op", "est", "se")]
  })
  slope <- pars[[1]]$op == "~"
  list(estimates = check(pars[[1]]$est - pars[[2]]$est, 0.25),
       `ratio of the standard errors` =
         check(log(pars[[1]]$se[slope] / pars[[2]]$se[slope]), 0.25))
}

# the intercepts and thresholds of the items: local as global, and the same
# slopes with fixed intercepts of the factors
rule_sam_means <- function(model, data, zero, ...) {
  d <- bench_data(data)
  for (v in intersect(c("x", "z", "w"), names(d))) d[[v]] <- d[[v]] + 3
  fit <- function(model, ...) {
    quiet_fit(model, d, fun = "sam", meanstructure = TRUE, ...)
  }
  int <- function(fit, what = "est") {
    p <- parTable(fit)
    p <- p[p$op %in% c("~1", "|") & p$free > 0 &
             grepl("^[yu][0-9]", p$lhs), ]
    stats::setNames(p[[what]], paste(p$lhs, p$op, p$rhs, p$block))
  }
  a <- fit(model, ...)
  b <- fit(model, sam.method = "global", ...)
  list(intercepts = check(apart(int(a), int(b)), 0.05),
       `ratio of their standard errors` =
         check(log(int(a, "se") / int(b, "se")[names(int(a))]), 0.15),
       `fixed intercepts of the factors` =
         check(apart(sam_paths(fit(paste(model, zero, sep = "\n"), ...)),
                     sam_paths(a)), 1e-4))
}

# an exogenous factor with a fixed intercept: the same as without this line
rule_sam_zero <- function(model, data, zero, ...) {
  model <- c(model, paste(model, zero, sep = "\n"))
  fits <- lapply(model, quiet_fit, bench_data(data), fun = "sam",
                 meanstructure = TRUE, ...)
  sam_same(fits[[1]], fits[[2]], 1e-5)
}

# a factor that does not depend on the covariates: conditional.x = TRUE and
# FALSE are the same structural model
rule_sam_exogenous <- function(model, data, ...) {
  fits <- lapply(c(TRUE, FALSE), function(condx) {
    quiet_fit(model, bench_data(data), fun = "sam", conditional.x = condx, ...)
  })
  paths <- lapply(fits, sam_paths)
  list(estimates = check(apart(paths[[1]], paths[[2]]), 1e-3),
       `chi-square` = check(apart(chisq(fits[[1]]), chisq(fits[[2]])), 1e-2))
}

# equal latent means in the groups: the restriction of sem(), local as global
rule_sam_equal_means <- function(model, data, ...) {
  equal <- c("loadings", "intercepts", "means")
  fit <- function(equal, ...) {
    quiet_fit(model, bench_data(data), group = "g", group.equal = equal, ...)
  }
  a <- fit(equal, fun = "sam", ...)
  b <- fit(equal, fun = "sam", sam.method = "global", ...)
  df <- function(...) {
    chisq(fit(equal, ...))[[2]] - chisq(fit(equal[-3], ...))[[2]]
  }
  list(estimates = check(apart(sam_paths(a), sam_paths(b)), 0.05),
       `degrees of freedom` = check(df(fun = "sam", ...) - df(), 1e-6))
}

# a defined parameter with labels of both steps (a loading times a slope): the
# product, and nearly the standard error of sem()
rule_sam_defined <- function(model, data, name = "d", ...) {
  a <- quiet_fit(model, bench_data(data), fun = "sam", ...)
  b <- quiet_fit(model, bench_data(data), estimator = "MLR")
  value <- function(fit, what) {
    p <- parTable(fit)
    p[[what]][p$op == ":=" & p$lhs == name]
  }
  x <- coef(a)
  list(estimate = check(value(a, "est") - x[["a"]] * x[["s"]], 1e-6),
       `ratio of the standard errors` =
         check(log(value(a, "se") / value(b, "se")), 0.15))
}

# two levels: several groups = separate models
rule_sam_two_groups <- function(model, data, ...) {
  d <- bench_data(data)
  label <- unique(d$g)
  a <- quiet_fit(paste0("group: ", label, "\n", model, collapse = "\n"), d,
                 fun = "sam", group = "g", cluster = "id", se = "twostep", ...)
  b <- lapply(label, function(g) {
    quiet_fit(model, d[d$g == g, ], fun = "sam", cluster = "id",
              se = "twostep", ...)
  })
  both <- function(what) {
    unname(sam_paths(a, what)) - unlist(lapply(b, sam_paths, what))
  }
  list(estimates = check(both("est"), 1e-3),
       `standard errors` = check(both("se"), 5e-3))
}

# two levels, ordered items: the mean of a covariate does not matter
rule_implied_origin <- function(model, data, variable, ...) {
  d <- e <- bench_data(data)
  e[[variable]] <- d[[variable]] + 3
  fits <- lapply(list(d, e), function(data) {
    quiet_fit(model, data, conditional.x = FALSE, fixed.x = FALSE, ...)
  })
  th <- function(fit, what) {
    x <- lavInspect(fit, what)
    x[[1]]$th + x[[2]]$th
  }
  paths <- lapply(fits, sam_paths)
  list(estimates = check(apart(paths[[1]], paths[[2]]), 1e-3),
       `chi-square` = check(apart(chisq(fits[[1]]), chisq(fits[[2]])), 1e-2),
       thresholds = check(th(fits[[2]], "implied") - th(fits[[2]], "sampstat"),
                          1e-2))
}

# two levels: conditional.x = TRUE and FALSE have the same regressions
rule_sam_condx <- function(model, data, ...) {
  sam_same(quiet_fit(model, bench_data(data), fun = "sam",
                     conditional.x = TRUE, ...),
           quiet_fit(model, bench_data(data), fun = "sam",
                     conditional.x = FALSE, ...))
}

# a ~~ b is the same as b ~~ a
rule_covariance <- function(model, data, pairs, swapped, ...) {
  fits <- lapply(list(pairs, swapped), function(lines) {
    quiet_fit(paste(model, lines, sep = "\n"), bench_data(data), ...)
  })
  value <- function(fit) c(chisq(fit), fitMeasures(fit, "npar"))
  pt <- parTable(fits[[2]])
  pt <- pt[pt$op == "~~", ]
  key <- paste(pmin(pt$lhs, pt$rhs), pmax(pt$lhs, pt$rhs), pt$block)
  list(fit = check(apart(value(fits[[1]]), value(fits[[2]])), 1e-3),
       twice = check(sum(duplicated(key)), 0.5))
}

# several data sets, with another order of the groups = separate fits
rule_list <- function(model, data, ...) {
  d <- bench_data(data)
  d <- d[order(d$g), ]
  lists <- list(d, d[rev(seq_len(nrow(d))), ])
  a <- suppressMessages(suppressWarnings(
    cfaList(model, lists, group = "g", ...)))
  b <- lapply(lists, function(x) {
    coef(quiet_fit(model, x, fun = "cfa", group = "g",
                   group.label = unique(d$g), ...))
  })
  list(estimates = check(as.numeric(coef(a)) - unlist(b), 1e-3))
}

# sample statistics with the names of the groups in another order = raw data
rule_group_names <- function(model, data, variables, ...) {
  d <- bench_data(data)
  parts <- split(d[variables], d$g)
  label <- rev(names(parts))
  a <- quiet_fit(model, d, group = "g", group.label = label,
                 meanstructure = TRUE, ...)
  b <- quiet_fit(model, NULL, sample.cov = lapply(parts, cov),
                 sample.mean = lapply(parts, colMeans)[label],
                 sample.nobs = vapply(parts, nrow, 1L), group.label = label,
                 ...)
  list(estimates = check(apart(estimates(a), estimates(b)), 1e-3),
       `chi-square` = check(apart(chisq(a), chisq(b)), 1e-3))
}

# update() of a model with a computed model argument = a new model
rule_update <- function(model, data, add) {
  d <- bench_data(data)
  fit <- cfa(paste(model), d)
  list(estimator = check(apart(chisq(update(fit, estimator = "GLS")),
                               chisq(cfa(model, d, estimator = "GLS"))), 1e-3),
       add = check(apart(chisq(update(fit, add = add)),
                         chisq(cfa(paste(model, "\n", add), d))), 1e-3))
}

# data that are drawn in the call: every call has a new sample, the same as if
# it was drawn before the call
rule_random_data <- function(model, data) {
  d <- bench_data(data)
  draw <- function() d[sample(nrow(d), replace = TRUE), ]
  fit <- function(data) coef(cfa(model, data = data, se = "none"))
  set.seed(1)
  inside <- c(replicate(2, fit(draw())))
  set.seed(1)
  before <- c(replicate(2, {
    x <- draw()
    fit(x)
  }))
  list(estimates = check(apart(inside, before), 1e-4))
}

# cases with a sampling weight of zero (all the cases without y1, so that whole
# missing patterns have no weight) are ignored: as after deleting them
rule_zero_weights <- function(model, data, ..., tolerance = 1e-4) {
  d <- bench_data(data)
  d$wt <- ifelse(is.na(d$y1), 0, 0.5 + seq_len(nrow(d)) %% 3)
  fit <- function(d) {
    quiet_fit(model, d, sampling.weights = "wt",
              sampling.weights.normalization = "none", ...)
  }
  a <- fit(d)
  b <- fit(d[d$wt > 0, ])
  list(
    estimates = check(apart(estimates(a), estimates(b)), tolerance),
    `standard errors` = check(apart(estimates(a, "se"), estimates(b, "se")),
                              tolerance),
    tests = check(apart(all_tests(a), all_tests(b)), 1e-3))
}

# every row twice, as clusters of two identical rows: the standard errors (also
# those of the residuals) are those of the single rows, apart from the factor
# G / (G - 1) of the clusters and the N - 1 of the least-squares estimators
rule_clusters <- function(model, data, ..., tolerance = 1e-3) {
  d <- bench_data(data)
  d$row <- seq_len(nrow(d))
  a <- quiet_fit(model, d, ...)
  b <- quiet_fit(model, d[rep(d$row, each = 2), ], cluster = "row", ...)
  n <- nrow(d)
  factor <- sqrt(n / (n - 1))
  if (a@Model@estimator %in% c("GLS", "WLS", "ULS")) {
    factor <- factor * sqrt(2 * (n - 1) / (2 * n - 1))
  }
  residual_se <- function(fit) {
    r <- lavResiduals(fit, type = "raw", se = TRUE)
    c(r$mean.se, r$cov.se)
  }
  out <- list(
    estimates = check(apart(estimates(a), estimates(b)), tolerance),
    `standard errors` = check(apart(estimates(a, "se") * factor,
                                    estimates(b, "se")), tolerance))
  # (not available for estimator ML and missing = "robust.two.stage")
  if (lavInspect(a, "options")$se != "robust.two.stage" &&
      a@Model@estimator %in% c("ML", "GLS", "WLS", "ULS")) {
    out$residuals <- check(max(abs(residual_se(b) - residual_se(a))), 0.01)
  }
  out
}

# lavScores(): the columns add up to zero, also for some of the groups; the
# rows are the cases of these groups, and those of a separate model
rule_casewise <- function(model, data, ..., group = NULL, labels = NULL,
                          sandwich = FALSE) {
  d <- bench_data(data)
  fit <- quiet_fit(model, d, group = group, group.label = labels, ...)
  scores <- lavScores(fit, remove_empty_cases = FALSE)
  out <- list(`sum of the scores` = check(colSums(scores, na.rm = TRUE), 0.05))
  if (!is.null(group)) {
    last <- labels[length(labels)]
    selected <- d[d[[group]] %in% labels, ]
    single <- quiet_fit(model, d[d[[group]] == last, ], meanstructure = TRUE,
                        ...)
    single <- lavScores(single, remove_empty_cases = FALSE)
    k <- ncol(single)
    out$rows <- check(nrow(scores) - nrow(selected), 0)
    own <- scores[selected[[group]] == last, ncol(scores) - k + seq_len(k)]
    out$`separate model` <- check(c(anyNA(own) - anyNA(single),
                                     (own - single)[!is.na(single)]), 1e-3)
  }
  # the scores are the meat of the robust standard errors
  if (sandwich) {
    scores <- lavScores(fit, ignore_constraints = TRUE)
    influence <- scores %*% lavInspect(fit, "inverted.information")
    out$`standard errors` <- check(
      sqrt(colSums(influence^2) / diag(vcov(fit))) / nrow(scores) - 1, 0.01)
  }
  out
}

# the test statistics do not depend on se =
rule_se_none <- function(model, data, ...) {
  d <- bench_data(data)
  a <- quiet_fit(model, d, ...)
  b <- quiet_fit(model, d, se = "none", ...)
  list(tests = check(apart(all_tests(a), all_tests(b)), 1e-6))
}

# weights or clusters, and estimator = "ML": by default, lavaan uses the robust
# standard errors and the scaled test of estimator = "MLR"
rule_robust_default <- function(model, data, ...) {
  d <- bench_data(data)
  a <- quiet_fit(model, d, estimator = "ML", ...)
  b <- quiet_fit(model, d, estimator = "MLR", ...)
  scaled <- function(fit) fitMeasures(fit, c("chisq.scaled", "df.scaled"))
  list(`standard errors` = check(apart(estimates(a, "se"),
                                       estimates(b, "se")), 1e-6),
       tests = check(apart(scaled(a), scaled(b)), 1e-6))
}

# se = "standard": the clusters do not change the standard errors
rule_se_standard <- function(model, data, cluster, ...) {
  d <- bench_data(data)
  a <- quiet_fit(model, d, se = "standard", cluster = cluster, ...)
  b <- quiet_fit(model, d, se = "standard", ...)
  list(`standard errors` = check(apart(estimates(a, "se"),
                                       estimates(b, "se")), 1e-6))
}

# ceq.simple = TRUE: the same as with explicit equality constraints
rule_ceq_simple <- function(model, data, ...) {
  d <- bench_data(data)
  a <- quiet_fit(model, d, ...)
  b <- quiet_fit(model, d, ceq.simple = TRUE, ...)
  list(estimates = check(apart(estimates(a), estimates(b)), 1e-3),
       `standard errors` = check(apart(estimates(a, "se"),
                                       estimates(b, "se")), 1e-3),
       tests = check(apart(all_tests(a), all_tests(b)), 0.01))
}

# std.ov = TRUE: the same as standardizing the items (not the covariates)
rule_std_ov <- function(model, data, items, ..., group = NULL) {
  d <- hand <- bench_data(data)
  g <- if (is.null(group)) rep(1, nrow(d)) else d[[group]]
  for (v in items) {
    hand[[v]] <- stats::ave(d[[v]], g, FUN = function(x) c(scale(x)))
  }
  a <- quiet_fit(model, d, std.ov = TRUE, group = group, ...)
  b <- quiet_fit(model, hand, group = group, ...)
  list(estimates = check(apart(estimates(a), estimates(b)), 1e-4),
       `log-likelihood` = check(logLik(a) - logLik(b), 1e-3),
       tests = check(apart(all_tests(a), all_tests(b)), 1e-3))
}


rule_cases <- function() {
  one <- one_level_models()
  u <- one_level_models("u")
  two <- two_level_models()
  out <- list()
  add <- function(id, quick, rule, ...) {
    out[[id]] <<- list(id = id, type = "rule", quick = quick, rule = rule,
                       args = list(...))
  }
  # own likelihood
  add("likelihood.cfa3", TRUE, "rule_likelihood", one[["cfa1b"]], "one")
  add("likelihood.mimic", FALSE, "rule_likelihood", one[["mimic"]], "one")
  add("likelihood.mimic.MLR", TRUE, "rule_likelihood", one[["direct1"]],
      "one", estimator = "MLR")
  add("likelihood.FIML", TRUE, "rule_likelihood", one[["cfa1b"]],
      "one_missing", missing = "ml")
  add("likelihood.FIMLR", FALSE, "rule_likelihood", one[["direct1"]],
      "one_missing", missing = "ml", estimator = "MLR")
  add("likelihood.cluster", TRUE, "rule_likelihood", one[["cfa1"]], "one",
      cluster = "id", estimator = "MLR")
  add("likelihood.clusterFIML", FALSE, "rule_likelihood", one[["cfa1"]],
      "one_missing", cluster = "id", missing = "ml", estimator = "MLR")
  add("likelihood.groups", FALSE, "rule_likelihood", one[["cfa1"]], "one",
      group = "g")
  add("likelihood.outcome", FALSE, "rule_likelihood", one[["outcome"]], "one",
      se = FALSE)
  for (m in c("two", "two_x", "two_both", "two_endo", "two_outcome")) {
    add(paste0("likelihood.", m), m == "two_x", "rule_likelihood", two[[m]],
        "two", cluster = "id", se = FALSE)
  }
  add("likelihood.two.se", FALSE, "rule_likelihood", two[["two"]], "two",
      cluster = "id")
  add("likelihood.two.MLR", FALSE, "rule_likelihood", two[["two"]], "two",
      cluster = "id", estimator = "MLR")
  add("likelihood.two.FIML", TRUE, "rule_likelihood", two[["two_x"]],
      "two_missing", cluster = "id", missing = "ml", se = FALSE)
  add("likelihood.two_groups", FALSE, "rule_likelihood", two[["two_groups_x"]],
      "two", cluster = "id", group = "g", group.label = c("b", "a"),
      se = FALSE)
  # own scores
  for (m in c("cfa3", "rescov", "second", "bifactor", "mimic", "direct",
              "outcome", "predictor", "single")) {
    add(paste0("scores.", m), m %in% c("direct", "predictor"), "rule_scores",
        one[[m]], "one")
  }
  add("scores.FIML", TRUE, "rule_scores", one[["direct"]], "one_missing",
      missing = "ml")
  add("scores.groups", TRUE, "rule_scores", one[["groups"]], "one",
      group = "g", group.label = c("b", "a"))
  for (m in c("two", "two_x", "two_both", "two_endo", "two_outcome")) {
    add(paste0("scores.", m), m == "two_both", "rule_scores", two[[m]], "two",
        cluster = "id")
  }
  add("scores.two_groups", TRUE, "rule_scores", two[["two_groups_x"]], "two",
      cluster = "id", group = "g", group.label = c("b", "a"))
  # two levels, ordered items: the scale of the implied moments
  add("implied.two.ordered", FALSE, "rule_implied_two", v = paste0("v", 1:4))
  # frequency weights
  add("weights.ML", TRUE, "rule_weights", one[["mimic"]], test = TRUE)
  add("weights.ML.condx", TRUE, "rule_weights", one[["mimic"]],
      conditional.x = TRUE, test = TRUE)
  add("weights.GLS", FALSE, "rule_weights", one[["cfa3"]], estimator = "GLS")
  add("weights.groups", FALSE, "rule_weights", one[["cfa3"]], group = "g",
      test = TRUE)
  add("weights.correlation", FALSE, "rule_weights", one[["cfa3"]],
      correlation = TRUE)
  add("weights.composite", FALSE, "rule_weights", one[["composite"]],
      test = TRUE)
  for (e in c("WLSMV", "PML", "MML")) {
    add(paste0("weights.", e), e != "WLSMV", "rule_weights", u[["cfa1"]],
        estimator = e, ordered = paste0("u", 1:3), tolerance = 1e-3)
  }
  add("weights.ULSMV.x", TRUE, "rule_weights", u[["mimic"]],
      estimator = "ULSMV", ordered = paste0("u", 1:6), tolerance = 1e-3)
  add("frequency.SB", TRUE, "rule_frequency", one[["mimic"]],
      test = "satorra.bentler", errors = FALSE)
  add("frequency.FMG", FALSE, "rule_frequency", one[["cfa1b"]],
      test = "peba4", group = "g", errors = FALSE)
  add("frequency.corWLS", FALSE, "rule_frequency", one[["mimic"]],
      estimator = "WLS", correlation = TRUE)
  add("frequency.corULS", FALSE, "rule_frequency", one[["mimic"]],
      estimator = "ULS", correlation = TRUE, se = "robust.sem",
      test = "satorra.bentler")
  add("frequency.mixedPML", FALSE, "rule_frequency",
      "f1 =~ u1 + y2 + u3 + y4", estimator = "PML",
      ordered = c("u1", "u3"), baseline = FALSE)
  # two items that are never observed together
  five <- paste0("y", 1:5)
  add("coverage.FIML", FALSE, "rule_coverage", five, missing = "ml")
  add("coverage.FIML.x", FALSE, "rule_coverage", five, missing = "ml.x")
  add("coverage.strong", FALSE, "rule_coverage", five, missing = "ml",
      strong = TRUE)
  add("coverage.groups", TRUE, "rule_coverage", five, missing = "ml.x",
      group = "g")
  # cases without items
  y4 <- paste0("y", 1:4)
  f4 <- "f =~ y1 + y2 + y3 + y4"
  for (g in list(NULL, "g")) {
    end <- if (is.null(g)) "" else ".groups"
    add(paste0("empty.FIML", end), is.null(g), "rule_empty", f4,
        "one_missing", y4, missing = "ml", sampling.weights = "wt", group = g)
    add(paste0("empty.cluster", end), FALSE, "rule_empty", f4,
        "one_missing", y4, missing = "ml", cluster = "id", group = g)
    add(paste0("empty.two.stage", end), FALSE, "rule_empty", f4,
        "one_missing", y4, missing = "robust.two.stage", group = g,
        sampling.weights = "wt")
  }
  add("empty.condx", FALSE, "rule_empty", paste(f4, "\n f ~ x"),
      "one_missing", y4, missing = "ml", sampling.weights = "wt",
      conditional.x = TRUE)
  add("empty.PML", FALSE, "rule_empty", "f =~ u1 + u2 + u3 + u4", "one",
      paste0("u", 1:4), missing = "pairwise", sampling.weights = "wt",
      ordered = paste0("u", 1:4), estimator = "PML")
  add("empty.two", FALSE, "rule_empty", two[["two"]], "two_missing",
      y4, missing = "ml", sampling.weights = "wt",
      cluster = "id", se = "none", baseline = FALSE, tolerance = 1e-3)
  # weights of zero
  add("zero.FIML", TRUE, "rule_zero_weights", f4, "one_missing",
      missing = "ml")
  add("zero.FIML.x", FALSE, "rule_zero_weights", paste(f4, "\n f ~ x"),
      "one_missing", missing = "ml", conditional.x = TRUE)
  add("zero.cluster", FALSE, "rule_zero_weights", f4, "one_missing",
      missing = "ml", cluster = "id")
  add("zero.two.stage", FALSE, "rule_zero_weights", f4, "one_missing",
      missing = "robust.two.stage", estimator = "GLS")
  # clusters of identical rows
  add("clusters.FIML", TRUE, "rule_clusters", f4, "one_missing",
      missing = "ml", sampling.weights = "w")
  add("clusters.FIMLR", FALSE, "rule_clusters", f4, "one_missing",
      missing = "ml", estimator = "MLR")
  for (e in c("ML", "GLS", "WLS", "ULS")) {
    add(paste0("clusters.two.stage.", e), FALSE, "rule_clusters", f4,
        "one_missing", missing = "robust.two.stage", estimator = e)
  }
  for (e in c("IV", "MGM")) {
    add(paste0("clusters.two.stage.", e), FALSE, "rule_clusters", f4,
        "one_missing", missing = "robust.two.stage", estimator = e,
        meanstructure = TRUE)
    add(paste0("clusters.", e), FALSE, "rule_clusters", f4, "one",
        estimator = e, se = "robust", meanstructure = TRUE, tolerance = 0.01)
  }
  # the tests without standard errors
  add("se.none.MLR", TRUE, "rule_se_none", f4, "one", estimator = "MLR")
  add("se.none.cluster", FALSE, "rule_se_none", f4, "one", cluster = "id",
      test = "satorra.bentler")
  add("se.none.weights", FALSE, "rule_se_none", f4, "one",
      sampling.weights = "w")
  add("se.none.FIML", FALSE, "rule_se_none", f4, "one_missing",
      cluster = "id", missing = "ml")
  # the default of estimator = "ML" with weights or clusters
  add("robust.default.weights", FALSE, "rule_robust_default", f4, "one",
      sampling.weights = "w")
  add("robust.default.cluster", FALSE, "rule_robust_default", f4, "one",
      cluster = "id")
  add("robust.default.both", TRUE, "rule_robust_default", f4, "one",
      sampling.weights = "w", cluster = "id")
  add("robust.default.both.condx", FALSE, "rule_robust_default",
      one[["mimic"]], "one", sampling.weights = "w", cluster = "id",
      conditional.x = TRUE)
  add("robust.default.both.groups", FALSE, "rule_robust_default", f4, "one",
      sampling.weights = "w", cluster = "id", group = "g")
  add("robust.default.both.FIML", FALSE, "rule_robust_default", f4,
      "one_missing", sampling.weights = "w", cluster = "id", missing = "ml")
  add("se.standard.cluster", FALSE, "rule_se_standard", f4, "one",
      cluster = "id", meanstructure = TRUE)
  add("se.standard.cluster.FIML", FALSE, "rule_se_standard", f4,
      "one_missing", cluster = "id", missing = "ml")
  # equality constraints
  add("ceq.simple.PML", FALSE, "rule_ceq_simple", "f =~ u1 + a*u2 + a*u3 + u4",
      "one", estimator = "PML", ordered = paste0("u", 1:4))
  # casewise scores
  add("casewise.FIML", FALSE, "rule_casewise", f4, "one_missing",
      missing = "ml", group = "g", labels = "b")
  add("casewise.ML", TRUE, "rule_casewise", f4, "one", group = "g",
      labels = c("b", "a"))
  add("casewise.WLS", FALSE, "rule_casewise", u[["cfa1"]], "one", group = "g",
      labels = c("a", "b"), estimator = "WLS", ordered = paste0("u", 1:3),
      sandwich = TRUE)
  # std.ov
  add("std.ov.ML", FALSE, "rule_std_ov", one[["mimic"]], "one",
      paste0("y", 1:9))
  add("std.ov.groups", FALSE, "rule_std_ov", paste(f4, "\n f ~ x"),
      "one", y4, group = "g")
  # tests
  add("origin.PML", FALSE, "rule_origin", u[["direct1"]], "one",
      c("x", "z"), estimator = "PML", ordered = paste0("u", 1:3),
      baseline = FALSE)
  add("origin.PML.mixed", FALSE, "rule_origin",
      "f1 =~ y1 + u2 + y3 + u4\nf1 ~ x", "one", "x", ordered = c("u2", "u4"),
      estimator = "PML", baseline = FALSE)
  add("scaled.condx", FALSE, "rule_scaled_condx", one[["mimic"]],
      sub("y2 + y3", "a*y2 + a*y3", one[["mimic"]], fixed = TRUE), "one")
  add("scaled.condx.two", FALSE, "rule_scaled_condx", two[["two_x"]],
      sub("y2 + y3", "a*y2 + a*y3", two[["two_x"]], fixed = TRUE), "two",
      sb = TRUE, cluster = "id")
  # difference tests: other ways to write the smaller model
  exact <- list(method = "satorra.2000", A.method = "exact")
  cfa3b <- paste0("f3 =~ y7 + y9 + b*y8\nf2 =~ y4 + a*y6 + a*y5\n",
                  "f1 =~ y1 + y2 + y3\nb == 1")
  add("difference.exact", TRUE, "rule_difference", one[["cfa3"]],
      c(sub("y5 + y6", "a*y5 + a*y6", sub("y8", "1*y8", one[["cfa3"]]),
            fixed = TRUE), cfa3b), "one", estimator = "MLM", lrt = exact)
  add("difference.exact.groups", FALSE, "rule_difference",
      "f =~ y1 + y2 + y3 + y4",
      c("f =~ y1 + c(a, a)*y2 + y3 + c(b, b)*y4",
        "f =~ y1 + c(a, c)*y2 + y3 + c(b, d)*y4\na == c\nb - d == 0"),
      "one", estimator = "MLM", group = "g", lrt = exact)
  add("difference.exact.two", TRUE, "rule_difference", two[["two"]],
      c(sub("y2 + y3", "y2 + 0.9*y3", two[["two"]], fixed = TRUE),
        paste0(sub("y2 + y3", "y2 + a*y3", two[["two"]], fixed = TRUE),
               "\na == 0.9")), "two", cluster = "id", estimator = "MLR",
      lrt = exact)
  to_y <- function(x) gsub("u([1-4])", "y\\1", x)
  u4 <- c("f =~ NA*u1 + a*u1 + a*u2 + u3 + u4\nf ~~ 1*f",
          "f =~ 1*u1 + 1*u2 + u3 + u4", "f =~ u4 + u3 + a*u2 + a*u1")
  u_names <- paste0("u", 1:4)
  larger <- c("f =~ u1 + u2 + u3 + u4", "f =~ NA*u1 + u2 + u3 + u4\nf ~~ 1*f",
              "f =~ u4 + u2 + u3 + u1",
              "f =~ NA*u1 + a*u1 + b*u2 + c*u3 + d*u4\na + b + c + d == 4")
  # the test of Satorra and Bentler (2010), and another order of the variables
  sb2010 <- list(method = "satorra.bentler.2010")
  add("difference.sb2010", TRUE, "rule_difference", to_y(larger), to_y(u4),
      "one", estimator = "MLM", lrt = sb2010)
  add("difference.sb2010.groups", FALSE, "rule_difference", to_y(larger[1:3]),
      to_y(u4[1]), "one", estimator = "MLM", group = "g", lrt = sb2010)
  add("difference.sb2010.WLSM", FALSE, "rule_difference", larger, u4, "one",
      estimator = "WLSM", ordered = u_names, lrt = sb2010)
  add("difference.sb2010.FIML", FALSE, "rule_difference", to_y(larger),
      to_y(u4), "one_missing", estimator = "MLR", missing = "ml",
      information = "expected", lrt = sb2010)
  add("difference.order", TRUE, "rule_difference", to_y(larger[c(1, 3)]),
      to_y(u4), "one", estimator = "MLM",
      lrt = list(method = "satorra.2000"))
  add("difference.order.WLSMV", FALSE, "rule_difference", larger[c(1, 3)],
      u4, "one", estimator = "WLSMV", ordered = u_names,
      lrt = list(method = "satorra.2000"))
  pml <- function(id, quick, model, restricted, ...) {
    add(paste0("difference.PML", id), quick, "rule_difference", model,
        restricted, "one", estimator = "PML", ...)
  }
  pml("", TRUE, larger[1:2], u4, ordered = u_names)
  pml(".larger", FALSE, larger, u4[1], ordered = u_names)
  pml(".saturated", FALSE, c("u1 ~~ u2 + u3 + u4\nu2 ~~ u3 + u4\nu3 ~~ u4",
                             "u4 ~~ u1 + u3 + u2\nu1 ~~ u2 + u3\nu3 ~~ u2"),
      u4, ordered = u_names)
  pml(".theta", FALSE, larger, u4, ordered = u_names,
      parameterization = "theta")
  pml(".condx", FALSE, paste(larger, "\nf ~ x"), paste(u4[1], "\nf ~ x"),
      ordered = u_names, conditional.x = TRUE)
  mixed <- function(x) gsub("u([12])", "y\\1", x)
  pml(".mixed", FALSE, mixed(larger), mixed(u4[1]), ordered = u_names[3:4])
  pml(".groups", FALSE, larger[1:3],
      c("f =~ u1 + c(a, a)*u2 + c(b, b)*u3 + c(c, c)*u4",
        paste("f =~ NA*u1 + c(a, a)*u1 + c(b, b)*u2 + c(c, c)*u3 +",
              "c(d, d)*u4\nf ~~ c(1, NA)*f")), ordered = u_names, group = "g")
  # p values, and matrices without a test
  add("fmg.two_df", TRUE, "rule_fmg", 1:12)
  add("no_test.ML", TRUE, "rule_no_test", one[["cfa3"]], "one")
  add("no_test.MLR.groups", FALSE, "rule_no_test", one[["mimic"]], "one",
      estimator = "MLR", group = "g")
  add("no_test.WLSMV", FALSE, "rule_no_test", u[["cfa1b"]], "one",
      ordered = paste0("u", 1:5))
  add("no_test.two", FALSE, "rule_no_test", two[["two_x"]], "two",
      cluster = "id")
  # conditional.x
  for (m in c("mimic", "direct", "path", "outcome", "predictor", "growth")) {
    add(paste0("condx.", m), m %in% c("direct", "outcome"), "rule_condx",
        one[[m]], "one", fun = if (m == "growth") "growth" else "sem")
  }
  add("condx.FIML", FALSE, "rule_condx", one[["direct"]], "one_missing",
      missing = "ml")
  add("condx.groups", FALSE, "rule_condx", one[["groups_x"]], "one",
      group = "g", group.label = c("a", "b"))
  add("condx.two_x", TRUE, "rule_condx", two[["two_x"]], "two",
      cluster = "id")
  # units
  big <- list(y1 = 1000, y2 = 0.01, y6 = 100, x = 50)
  add("units.cfa3", FALSE, "rule_units", one[["cfa3"]], "one", big)
  add("units.mimic", TRUE, "rule_units", one[["mimic"]], "one", big)
  add("units.FIML", FALSE, "rule_units", one[["mimic"]], "one_missing", big,
      missing = "ml")
  add("units.composite", TRUE, "rule_units", one[["composite"]], "one", big)
  add("units.composites", FALSE, "rule_units", one[["composites"]], "one", big)
  add("units.GLS", FALSE, "rule_units", one[["cfa3"]], "one", big,
      estimator = "GLS")
  add("units.two", TRUE, "rule_units", two[["two_x"]], "two",
      list(y1 = 10, y3 = 0.2, z = 5, w = 0.5), cluster = "id")
  hundred <- as.list(c(y1 = 100, y2 = 100, y3 = 100, y4 = 100, z = 100,
                       w = 100))
  add("units.two.large", FALSE, "rule_units", two[["two_x"]], "two",
      hundred, cluster = "id")
  add("units.two.small_x", TRUE, "rule_units", two[["two_x"]], "two",
      list(z = 0.01, w = 0.01), cluster = "id")
  add("units.mixed", FALSE, "rule_units",
      "f1 =~ u1 + u2 + u3\nf2 =~ y4 + y5 + y6", "one",
      list(y4 = 1000, y5 = 1000, y6 = 1000),
      ordered = c("u1", "u2", "u3"))
  # the Wishart likelihood
  add("wishart.ML", FALSE, "rule_wishart", one[["mimic"]], "one")
  add("wishart.MLM", FALSE, "rule_wishart", one[["mimic"]], "one",
      estimator = "MLM")
  add("wishart.MLR", TRUE, "rule_wishart", one[["mimic"]], "one",
      estimator = "MLR")
  add("wishart.condx", FALSE, "rule_wishart", one[["mimic"]], "one",
      estimator = "MLR", conditional.x = TRUE)
  # order
  add("order.cfa3", TRUE, "rule_order", one[["direct"]], "one",
      estimator = "MLR")
  add("order.FIML", FALSE, "rule_order", one[["mimic"]], "one_missing",
      missing = "ml", estimator = "MLR")
  add("order.WLSMV", FALSE, "rule_order", u[["mimic"]], "one",
      ordered = paste0("u", 1:6))
  add("order.groups", TRUE, "rule_order", one[["groups"]], "one", group = "g")
  add("order.two", FALSE, "rule_order", two[["two_both"]], "two",
      cluster = "id")
  add("order.two.condx", FALSE, "rule_order", two[["two_both"]], "two",
      cluster = "id", conditional.x = TRUE)
  # groups
  add("groups.ML", TRUE, "rule_groups", one[["mimic"]], "one")
  add("groups.MLR", FALSE, "rule_groups", one[["mimic"]], "one", c("a", "b"),
      estimator = "MLR")
  add("groups.wishart", TRUE, "rule_groups", one[["mimic"]], "one_unequal",
      likelihood = "wishart")
  add("groups.wishart.MLR", FALSE, "rule_groups", one[["mimic"]],
      "one_unequal", likelihood = "wishart", estimator = "MLR")
  add("groups.GLS", FALSE, "rule_groups", one[["cfa3"]], "one_unequal",
      estimator = "GLS")
  add("groups.FIML", FALSE, "rule_groups", one[["mimic"]], "one_missing",
      missing = "ml")
  add("groups.condx", FALSE, "rule_groups", one[["mimic"]], "one",
      conditional.x = TRUE)
  add("groups.WLSMV", FALSE, "rule_groups", u[["cfa1b"]], "one",
      ordered = paste0("u", 1:5), test = "standard")
  add("groups.composite", FALSE, "rule_groups", one[["composite"]], "one")
  add("groups.two", FALSE, "rule_groups", two[["two_x"]], "two",
      cluster = "id")
  add("groups.two.condx", FALSE, "rule_groups", two[["two_x"]], "two",
      cluster = "id", conditional.x = TRUE)
  mixed <- c(sub("level: 1", "level: 1\nfw ~ z", two[["two"]]),
             sub("level: 2", "level: 2\nfb ~ w + a", two[["two"]]))
  add("groups.two.different", TRUE, "rule_groups", mixed, "two",
      cluster = "id", fixed.x = FALSE)
  add("groups.two.different.fixed", FALSE, "rule_groups", mixed, "two",
      cluster = "id")
  add("groups.two.fiml", FALSE, "rule_groups", two[["two"]], "two_missing",
      cluster = "id", missing = "ml", h1.missing.method = "fiml")
  # one of the groups has no covariate
  cfa <- sub("\nf1 ~.*", "", one[["mimic"]])
  add("groups.no_x", TRUE, "rule_groups", c(cfa, one[["mimic"]]), "one")
  add("groups.no_x.condx", FALSE, "rule_groups", c(cfa, one[["mimic"]]), "one",
      conditional.x = TRUE)
  add("groups.no_x.FIML", FALSE, "rule_groups", c(cfa, one[["mimic"]]),
      "one_missing", missing = "ml", conditional.x = TRUE)
  # labels of the groups in the syntax
  blocks <- c(b = "f =~ y1 + y2 + y3\ny1 ~~ 0.7*y1\nf ~ x",
              a = "f =~ y1 + y2 + y3\ny1 ~~ 0.3*y1\nf ~ z")
  add("labels.ML", TRUE, "rule_labels", blocks, "one")
  add("labels.condx", FALSE, "rule_labels", blocks, "one",
      conditional.x = TRUE)
  add("labels.equal", FALSE, "rule_labels",
      c(b = "f =~ y1 + k*y2 + y3 + y4", a = "f =~ y1 + k*y2 + m*y3\nm == 2*k"),
      "one")
  add("labels.two", FALSE, "rule_labels",
      c(b = mixed[1], a = mixed[2]), "two", cluster = "id")
  # the test of a single level
  y <- paste0("y", 1:4)
  w <- paste("fw =~", items(1:4))
  b <- paste("fb =~", items(1:4))
  add("levels.two", FALSE, "rule_levels", w, b, list(y, y), "two")
  add("levels.two_x", FALSE, "rule_levels", paste(w, "\nfw ~ z"),
      paste(b, "\nfb ~ w"), list(c(y, "z"), c(y, "w")), "two")
  add("levels.two_endo", TRUE, "rule_levels", paste(w, "\nfw ~ x\nx ~ z"),
      paste(b, "\nfb ~ w + x"), list(c(y, "x", "z"), c(y, "x", "w")), "two",
      fixed.x = FALSE)
  add("levels.singular", FALSE, "rule_levels", w,
      "y1 ~~ y1 + y2 + 0*y3 + 0*y4\ny2 ~~ y2 + 0*y3 + 0*y4\ny3 ~~ y3 + y4\ny4 ~~ y4",
      list(y, y), "two_singular")
  # the saturated model for two levels
  add("h1.singular", TRUE, "rule_h1", list(y, y), "two_singular")
  add("h1.FIML", FALSE, "rule_h1", list(c(y, "x"), c(y, "x", "w")),
      "two_missing", missing = "ml")
  # covariances of the items with the factors
  u_items <- list(f1 = paste0("u", 1:3))
  add("cov_all.correlation", FALSE, "rule_cov_all", one[["cfa1"]], "one",
      list(f1 = paste0("y", 1:3)), correlation = TRUE)
  add("cov_all.theta", TRUE, "rule_cov_all", u[["cfa1"]], "one", u_items,
      ordered = u_items$f1, parameterization = "theta")
  add("cov_all.groups", FALSE, "rule_cov_all", u[["cfa1"]], "one", u_items,
      ordered = u_items$f1, group = "g",
      group.equal = c("loadings", "thresholds"))
  v <- paste0("v", 1:4)
  add("cov_all.two", FALSE, "rule_cov_all", two_level_models("v")[["two"]],
      "two", list(fw = v, fb = v), ordered = v, cluster = "id",
      estimator = "WLSMV")
  # new data
  add("newdata.cfa3", TRUE, "rule_newdata", one[["cfa3"]], "one")
  add("newdata.FIML", FALSE, "rule_newdata", one[["cfa3"]], "one_missing",
      missing = "ml")
  add("newdata.ordered", FALSE, "rule_newdata", u[["cfa1b"]], "one",
      ordered = paste0("u", 1:5))
  # sam()
  add("sam.origin", TRUE, "rule_sam_origin", one[["mimic"]], "one",
      meanstructure = TRUE)
  add("sam.origin.outcome", FALSE, "rule_sam_origin", one[["outcome"]], "one",
      meanstructure = TRUE, se = "twostep.robust")
  add("sam.origin.FIML", FALSE, "rule_sam_origin", one[["mimic"]],
      "one_missing", missing = "ml")
  add("sam.origin.groups", FALSE, "rule_sam_origin", one[["mimic"]], "one",
      group = "g", group.equal = c("loadings", "intercepts"))
  add("sam.origin.WLSMV", FALSE, "rule_sam_origin", u[["mimic"]], "one",
      ordered = paste0("u", 1:6))
  add("sam.origin.two", FALSE, "rule_sam_origin", two[["two_x"]], "two",
      cluster = "id", shift = c(z = -5, w = 4))
  add("sam.origin.local", TRUE, "rule_sam_origin", one[["mimic"]], "one",
      meanstructure = TRUE, se = "twostep", method = "local")
  add("sam.origin.local.hw", FALSE, "rule_sam_origin", one[["outcome"]], "one",
      meanstructure = TRUE, se = "twostep.huber.white", method = "local")
  add("sam.origin.local.FIML", FALSE, "rule_sam_origin", one[["mimic"]],
      "one_missing", missing = "ml", se = "twostep.robust", method = "local")
  add("sam.origin.local.condx", FALSE, "rule_sam_origin", one[["mimic"]],
      "one", group = "g", conditional.x = TRUE, method = "local")
  add("sam.origin.local.WLSMV", FALSE, "rule_sam_origin", u[["mimic"]], "one",
      ordered = paste0("u", 1:6), conditional.x = FALSE, se = "twostep.robust",
      method = "local")
  zero <- "f1 ~ 0*1"
  add("sam.means", TRUE, "rule_sam_means", one[["mimic"]], "one", zero)
  add("sam.means.twostep", FALSE, "rule_sam_means", one[["mimic"]], "one",
      zero, se = "twostep")
  add("sam.means.FIML", FALSE, "rule_sam_means", one[["mimic"]],
      "one_missing", zero, missing = "ml")
  add("sam.means.groups", FALSE, "rule_sam_means", one[["mimic"]], "one",
      "f1 ~ c(0, NA)*1", group = "g",
      group.equal = c("loadings", "intercepts"))
  add("sam.means.WLSMV", FALSE, "rule_sam_means", u[["mimic"]], "one", zero,
      ordered = paste0("u", 1:6), conditional.x = FALSE)
  add("sam.means.two", FALSE, "rule_sam_means", two[["two_x"]], "two",
      "fb ~ 0*1", cluster = "id")
  zero <- "f1 ~ 0*1\nf2 ~ 0*1"
  add("sam.zero.condx", TRUE, "rule_sam_zero", one[["outcome"]], "one", zero,
      conditional.x = TRUE)
  add("sam.zero.condx.WLSMV", FALSE, "rule_sam_zero", u[["outcome"]], "one",
      zero, ordered = paste0("u", 1:6), conditional.x = TRUE)
  add("sam.zero.condx.groups", FALSE, "rule_sam_zero", one[["outcome"]],
      "one", "f1 ~ c(0, NA)*1\nf2 ~ c(0, NA)*1", conditional.x = TRUE,
      group = "g", group.equal = c("loadings", "intercepts"))
  add("sam.weights", TRUE, "rule_sam_weights", one[["mimic"]])
  add("sam.weights.global", FALSE, "rule_sam_weights", one[["mimic"]],
      sam.method = "global", se = "twostep.robust")
  add("sam.weights.groups", FALSE, "rule_sam_weights", one[["mimic"]],
      group = "g")
  add("sam.weights.WLSMV", FALSE, "rule_sam_weights", u[["mimic"]],
      ordered = paste0("u", 1:6))
  add("sam.se", FALSE, "rule_sam_se", one[["mimic"]], "one")
  for (method in c("local", "global")) {
    add(paste0("sam.se.weights.", method), FALSE, "rule_sam_se",
        one[["mimic"]], "one", sampling.weights = "w", method = method)
    add(paste0("sam.se.cluster.", method), FALSE, "rule_sam_se",
        one[["mimic"]], "one", sampling.weights = "w", cluster = "id",
        method = method)
    add(paste0("sam.se.clusterFIML.", method), FALSE, "rule_sam_se",
        one[["mimic"]], "one_missing", missing = "ml", cluster = "id",
        method = method)
  }
  add("sam.groups.condx", TRUE, "rule_sam_groups", one[["mimic"]], "one",
      conditional.x = TRUE)
  add("sam.groups.condx.WLSMV", FALSE, "rule_sam_groups", u[["mimic"]], "one",
      ordered = paste0("u", 1:6), conditional.x = TRUE)
  add("sam.groups.PML", FALSE, "rule_sam_groups",
      "f1 =~ u1 + u2 + u3\nf2 =~ u4 + u5 + u6\nf2 ~ f1", "one",
      ordered = paste0("u", 1:6), estimator = "PML")
  add("sam.groups.std.lv", FALSE, "rule_sam_groups", one[["mimic"]], "one",
      std.lv = TRUE)
  ordered <- "f1 =~ y1 + y2 + y3\nf1 ~ x\no1 ~ f1 + x"
  for (condx in c(TRUE, FALSE)) {
    for (method in c("local", "global")) {
      name <- paste0("sam.ordered.", method, if (condx) ".condx")
      add(name, method == "local", "rule_sam_ordered", ordered, "one", "o1",
          method = method, conditional.x = condx)
      add(paste0(name, ".groups"), FALSE, "rule_sam_ordered", ordered, "one",
          "o1", method = method, conditional.x = condx, group = "g",
          group.equal = c("loadings", "intercepts", "thresholds"))
    }
  }
  add("sam.exogenous", TRUE, "rule_sam_exogenous",
      paste(one[["cfa1"]], "o1 ~ f1 + x", sep = "\n"), "one")
  add("sam.exogenous.groups", FALSE, "rule_sam_exogenous",
      paste(one[["cfa3"]], "f3 ~ f1 + f2 + x + z", sep = "\n"), "one",
      group = "g")
  add("sam.equal_means", FALSE, "rule_sam_equal_means", one[["mimic"]], "one")
  add("sam.equal_means.condx", FALSE, "rule_sam_equal_means",
      one[["outcome"]], "one", conditional.x = TRUE)
  defined <- paste0("f1 =~ y1 + a*y2 + y3\nf2 =~ y4 + y5 + y6\n",
                    "f2 ~ s*f1 + x\nf1 ~ z\nd := a*s")
  add("sam.defined", TRUE, "rule_sam_defined", defined, "one")
  add("sam.defined.twostep", FALSE, "rule_sam_defined", defined, "one",
      se = "twostep")
  add("sam.defined.global", FALSE, "rule_sam_defined", defined, "one",
      sam.method = "global")
  add("sam.two.groups", FALSE, "rule_sam_two_groups", two[["two_x"]], "two")
  add("sam.two.groups.global", FALSE, "rule_sam_two_groups", two[["two_x"]],
      "two", sam.method = "global")
  add("sam.two.FIML", FALSE, "rule_sam_se", two[["two_x"]], "two_missing",
      missing = "ml", cluster = "id")
  add("implied.origin.two", FALSE, "rule_implied_origin",
      "level: 1\nfw =~ v1 + v2 + y3\nfw ~ z\nlevel: 2\nfb =~ v1 + v2 + y3",
      "two", "z", cluster = "id", ordered = c("v1", "v2"),
      estimator = "WLSMV")
  add("sam.condx.two", FALSE, "rule_sam_condx", two[["two_x"]], "two",
      cluster = "id")
  # arguments
  add("covariance.latent", TRUE, "rule_covariance", one[["cfa3"]], "one",
      "f1 ~~ f2\nf1 ~~ f3", "f2 ~~ f1\nf3 ~~ f1")
  add("covariance.observed", TRUE, "rule_covariance", "y3 + y2 + y1 ~ x",
      "one", "y1 ~~ y2\ny2 ~~ 0*y3", "y2 ~~ y1\ny3 ~~ 0*y2")
  add("covariance.covariates", FALSE, "rule_covariance", one[["mimic"]],
      "one", "x ~~ z", "z ~~ x", fixed.x = FALSE)
  add("covariance.two", FALSE, "rule_covariance",
      "level: 1\ny1 + y2 + y3 ~ z\nlevel: 2\ny3 + y2 + y1 ~ w", "two",
      "y1 ~~ y2\ny2 ~~ y3", "y2 ~~ y1\ny3 ~~ y2", cluster = "id", se = "none")
  add("list.groups", TRUE, "rule_list", one[["cfa1"]], "one")
  add("list.blocks", FALSE, "rule_list", one[["groups"]], "one")
  add("names.groups", TRUE, "rule_group_names", one[["cfa3"]], "one",
      paste0("y", 1:9))
  add("update.model", TRUE, "rule_update", one[["cfa3"]], "one", "y1 ~~ y4")
  add("random.data", TRUE, "rule_random_data", one[["cfa3"]], "one")
  # integration
  add("integration.MML", TRUE, "rule_integration")
  add("integration.EAP", TRUE, "rule_eap")
  add("integration.polychoric", TRUE, "rule_polychoric")
  out
}

run_rule_case <- function(case) {
  start <- proc.time()[["elapsed"]]
  value <- attempt(do.call(case$rule, case$args))
  out <- if (inherits(value, "failed")) {
    list(rule = structure(unclass(value), error = TRUE))
  } else {
    stats::setNames(value, paste("rule:", names(value)))
  }
  list(outputs = out, warnings = character(0),
       seconds = proc.time()[["elapsed"]] - start)
}
