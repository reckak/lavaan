# Models with known parameters, for lavPredict(): the parameters are fixed in
# the syntax, so that only the scores are computed. The scores are compared
# between versions, and (for a few cases of each model) with reference.R.

number <- function(x) formatC(x, digits = 17, format = "g")

# eta = alpha + beta eta + zeta, V(zeta) = psi
score_syntax <- function(loadings, beta, psi, alpha, theta, common, tau, nu) {
  f <- colnames(loadings)
  y <- rownames(loadings)
  higher <- which(colSums(loadings != 0) == 0)
  out <- character(0)
  add <- function(...) out <<- c(out, paste0(...))
  for (k in seq_along(f)) {
    from <- if (k %in% higher) beta[, k] else loadings[, k]
    name <- if (k %in% higher) f else y
    i <- which(from != 0)
    if (length(i)) {
      add(f[k], " =~ ", paste0(number(from[i]), "*", name[i],
                               collapse = " + "))
    }
  }
  for (k in setdiff(seq_along(f), higher)) for (i in which(beta[, k] != 0)) {
    add(f[i], " ~ ", number(beta[i, k]), "*", f[k])
  }
  covariances <- function(m, name) {
    for (i in seq_along(name)) for (j in seq_len(i)) {
      if (i == j || m[i, j] != 0) {
        add(name[i], " ~~ ", number(m[i, j]), "*", name[j])
      }
    }
  }
  covariances(psi, f)
  add(f, " ~ ", number(alpha), "*1")
  add(y, " ~ ", number(nu), "*1")
  residual <- diag(theta, length(theta))
  for (v in common) residual <- residual + tcrossprod(v)
  covariances(residual, y)
  for (i in seq_along(y)) if (!is.null(tau[[i]])) {
    add(y[i], " | ", paste0(number(tau[[i]]), "*t", seq_along(tau[[i]]),
                            collapse = " + "))
  }
  paste(out, collapse = "\n")
}

# eta: a function that returns the values of the factors of the cases
score_model <- function(id, loadings, psi, theta, tau, eta, beta = NULL,
                        alpha = NULL, nu = NULL, common = list(),
                        missing = NULL, seed = 1, ncal = 60) {
  set.seed(seed)
  d <- ncol(loadings)
  n_items <- nrow(loadings)
  if (is.null(beta)) beta <- matrix(0, d, d)
  if (is.null(alpha)) alpha <- rep(0, d)
  if (is.null(nu)) nu <- rep(0, n_items)
  if (is.null(colnames(loadings))) colnames(loadings) <- paste0("f", 1:d)
  rownames(loadings) <- paste0("y", seq_len(n_items))
  total <- solve(diag(d) - beta)
  m <- reference_model(loadings, nu, theta, common, tau, total %*% alpha,
                       total %*% psi %*% t(total))
  respond <- function(eta) {
    n <- nrow(eta)
    x <- eta %*% t(loadings) + rep(nu, each = n) +
      matrix(rnorm(n * n_items), n) * rep(sqrt(theta), each = n)
    for (v in common) x <- x + outer(rnorm(n), v)
    for (j in seq_len(n_items)) if (!is.null(tau[[j]])) {
      x[, j] <- findInterval(x[, j], tau[[j]]) + 1
    }
    colnames(x) <- rownames(loadings)
    x
  }
  new <- respond(eta(m))
  if (!is.null(missing)) new <- missing(new, loadings)
  # the data of the model: all the categories must occur
  cal <- respond(matrix(rnorm(ncal * d), ncal) %*% chol(m$cov) +
                   rep(m$mean, each = ncal))
  for (j in seq_len(n_items)) if (!is.null(tau[[j]])) {
    cal[, j] <- sample(rep_len(seq_len(length(tau[[j]]) + 1), ncal))
  }
  list(id = id, type = "scores", reference = m,
       model = score_syntax(loadings, beta, psi, alpha, theta, common, tau,
                            nu),
       ordered = rownames(loadings)[!vapply(tau, is.null, NA)],
       cal = as.data.frame(cal), new = as.data.frame(new))
}

# 12 structures x 7 types of items
score_grid <- function() {
  grid <- expand.grid(
    type = c("cont", "o2", "o3", "o5", "o7", "mixin", "mixfac"),
    structure = c("f1", "r0", "r3", "r7", "r95", "second", "third", "bif",
                  "bifcor", "cross", "rescov", "sem"),
    stringsAsFactors = FALSE)
  lapply(seq_len(nrow(grid)), function(i) {
    grid_model(grid$structure[i], grid$type[i], 100 + i)
  })
}

grid_model <- function(structure, type, seed) {
  set.seed(seed)
  u <- function(n, a = 0.5, b = 0.9) round(runif(n, a, b), 3)
  simple <- function(d, k) {
    l <- matrix(0, d * k, d)
    for (j in 1:d) l[(j - 1) * k + 1:k, j] <- u(k)
    l
  }
  beta <- NULL
  common <- list()
  if (structure == "f1") {
    l <- simple(1, 6)
    psi <- matrix(1)
  } else if (structure == "second") {
    l <- cbind(simple(3, 4), 0)
    beta <- matrix(0, 4, 4)
    beta[1:3, 4] <- c(0.8, 0.6, 0.9)
    psi <- diag(c(0.36, 0.64, 0.19, 1))
  } else if (structure == "third") {
    l <- cbind(simple(4, 3), 0, 0, 0)
    beta <- matrix(0, 7, 7)
    beta[1:2, 5] <- c(0.8, 0.7)
    beta[3:4, 6] <- c(0.9, 0.6)
    beta[5:6, 7] <- c(0.7, 0.8)
    psi <- diag(c(0.36, 0.51, 0.19, 0.64, 0.51, 0.36, 1))
  } else if (structure %in% c("bif", "bifcor")) {
    l <- cbind(u(12), 0, 0, 0)
    for (j in 1:3) l[(j - 1) * 4 + 1:4, j + 1] <- u(4, 0.3, 0.7)
    psi <- diag(4)
    if (structure == "bifcor") {
      psi[2:4, 2:4] <- 0.3
      diag(psi) <- 1
    }
  } else {
    l <- simple(3, 4)
    r <- c(r0 = 0, r3 = 0.3, r7 = 0.7, r95 = 0.95, cross = 0.4, rescov = 0.4,
           sem = 0)[[structure]]
    psi <- matrix(r, 3, 3)
    diag(psi) <- 1
    if (structure == "sem") {
      beta <- matrix(0, 3, 3)
      beta[2, 1] <- 0.6
      beta[3, 1:2] <- c(-0.3, 0.5)
      diag(psi) <- c(1, 0.64, 0.7)
    }
    if (structure == "cross") l[cbind(c(5, 1, 10), c(1, 3, 2))] <-
      c(0.3, -0.25, 0.4)
    if (structure == "rescov") {
      common <- list(replace(numeric(12), c(1, 5), 0.4),
                     replace(numeric(12), c(2, 10), c(0.5, -0.4)))
    }
  }
  n_items <- nrow(l)
  theta <- round(runif(n_items, 0.3, 0.8), 3)
  thresholds <- function(k) {
    if (k > 1) round(sort(qnorm(seq_len(k - 1) / k) * 1.3 +
                            runif(k - 1, -0.1, 0.1)), 3)
  }
  k <- switch(type, cont = 1, o2 = 2, o3 = 3, o5 = 5, o7 = 7,
              mixin = c(1, 3, 5, 2),
              mixfac = if (structure == "f1") c(1, 1, 1, 4, 4, 4) else
                rep(c(1, 4, 4), each = n_items / 3))
  k <- rep_len(k, n_items)
  alpha <- if (seed %% 2 == 0) round(rnorm(ncol(l), 0, 0.5), 2)
  nu <- ifelse(k == 1, round(rnorm(n_items, 2), 2), 0)
  # ordinary and extreme cases, each with nine patterns of missing values
  eta <- function(m) {
    d <- length(m$mean)
    sd <- sqrt(diag(m$cov))
    e <- rbind(matrix(rnorm(8 * d), 8) %*% chol(m$cov),
               outer(c(4, -4, 6, -6, 10, -10), sd),
               6 * sd * rep_len(c(1, -1), d), c(10, rep(0, d - 1)) * sd)
    e <- sweep(e, 2, m$mean, "+")
    e[rep(seq_len(nrow(e)), 9), , drop = FALSE]
  }
  missing <- function(x, l) {
    n <- nrow(x) / 9
    for (b in 1:9) for (i in 1:n) {
      r <- (b - 1) * n + i
      order <- if (i %% 2) sample(n_items) else
        order(-x[r, ] / apply(x, 2, max))
      drop <- c(0, 1, round(n_items / 4), round(n_items / 2),
                round(0.75 * n_items), n_items - 1, 0, n_items, 0)[b]
      if (drop > 0) x[r, order[seq_len(drop)]] <- NA
      if (b == 7) { # no indicators of the first factor
        x[r, if (n_items == 6) 1:5 else l[, 1] != 0 &
            (if (structure %in% c("bif", "bifcor")) l[, 2] != 0 else TRUE)] <-
          NA
      }
    }
    x
  }
  score_model(paste("grid", structure, type, sep = "."), l, psi, theta,
              lapply(k, thresholds), eta, beta = beta, alpha = alpha, nu = nu,
              common = common, missing = missing, seed = seed)
}

# awkward parameters
score_extremes <- function() {
  out <- list()
  add <- function(id, ...) out[[id]] <<- score_model(paste0("ext.", id), ...)
  points <- function(a = c(-1, 1, 3, 10)) function(m) {
    d <- length(m$mean)
    sd <- sqrt(diag(m$cov))
    e <- matrix(rnorm(12 * d), 12) %*% chol(m$cov + diag(1e-14 * sd^2, d))
    for (k in a) e <- rbind(e, k * sd, -k * sd, k * sd * rep_len(c(1, -1), d))
    sweep(e, 2, m$mean, "+")
  }
  one <- function(l) matrix(l, ncol = 1)
  two <- function(l) {
    k <- length(l) / 2
    cbind(c(l[1:k], rep(0, k)), c(rep(0, k), l[k + 1:k]))
  }
  cor2 <- function(r) matrix(c(1, r, r, 1), 2)
  t5 <- c(-1.5, -0.5, 0.5, 1.5)
  th <- function(n, t = t5) rep(list(t), n)
  half <- rep(0.5, 8)
  usual <- c(0.8, 0.7, 0.6, 0.5, 0.9, 0.7, 0.6, 0.8)

  # loadings close to 0 and 1
  for (l in c(0.001, 0.1, 0.95, 0.99, 0.999, 0.9999)) {
    add(paste0("load", l), one(rep(l, 6)), matrix(1), rep(1 - l^2, 6), th(6),
        points())
    add(paste0("load2f", l), two(rep(l, 8)), cor2(0.5), rep(1 - l^2, 8), th(8),
        points())
  }
  mixed <- c(0.001, 0.3, 0.6, 0.9, 0.99, 0.9999)
  add("loadmix", one(mixed), matrix(1), 1 - mixed^2, th(6), points())
  add("negative", one(c(0.7, -0.8, 0.6, -0.5, 0.9, -0.7)), matrix(1),
      rep(0.5, 6), th(6), points())
  # very different units of the factors
  for (s in c(1e-3, 1e3)) {
    add(paste0("scale", s), two(usual / s), cor2(0.5) * s^2, half, th(8),
        points())
  }
  add("scalemix", two(usual * rep(c(1, 1e3), each = 4)),
      matrix(c(1, 5e-4, 5e-4, 1e-6), 2), half, th(8), points())
  # thresholds far away, and very close to each other
  for (k in c(4, 8)) {
    add(paste0("threshold", k), one(rep(0.7, 6)), matrix(1), rep(0.51, 6),
        th(6, c(-k, 0, k)), points(c(1, 5, 10)))
  }
  add("shifted", one(rep(0.7, 6)), matrix(1), rep(0.51, 6), th(6, 6:8),
      points(c(1, 5, 10)))
  for (gap in c(1e-2, 1e-6, 1e-10)) {
    add(paste0("narrow", gap), one(rep(0.7, 6)), matrix(1), rep(0.51, 6),
        th(6, c(-1, 0.5, 0.5 + gap, 1)), points(),
        missing = function(x, l) {
          x[1:12, 1:3] <- 3
          x[7:12, ] <- 3
          x
        })
  }
  # (almost) perfect correlations of factors and residuals
  for (r in c(0.999, -0.999)) {
    add(paste0("cor", r), two(usual), cor2(r), half, th(8), points())
  }
  for (r in c(0.9, 0.999, -0.999)) {
    z <- sqrt(abs(r) * 0.5)
    common <- list(replace(numeric(8), c(1, 5), z * c(1, sign(r))),
                   replace(numeric(8), c(2, 6), z * c(1, sign(r))))
    theta <- replace(half, c(1, 2, 5, 6), 0.5 * (1 - abs(r)))
    add(paste0("residual", r), two(rep(0.7, 8)), cor2(0.5), theta, th(8),
        points(), common = common)
    tau <- th(8)
    tau[c(1, 6)] <- list(NULL)
    add(paste0("residualmix", r), two(rep(0.7, 8)), cor2(0.5), theta, tau,
        points(), common = common, missing = function(x, l) {
          x[3:8, 5] <- NA
          x[5:9, 2] <- NA
          x
        })
  }
  # blocks of four items with residual covariances (simulated probabilities)
  for (r in c(0.3, 0.6)) {
    v <- replace(numeric(8), c(1:3, 5), sqrt(r * 0.5))
    add(paste0("block", r), two(rep(0.7, 8)), cor2(0.5), 0.5 - v^2, th(8),
        points(), common = list(v))
  }
  # factor means far from zero
  for (m in c(5, -50)) {
    add(paste0("mean", m), two(rep(0.7, 8)), cor2(0.5), half, th(8), points(),
        alpha = c(m, 0))
    add(paste0("meanthreshold", m), two(rep(0.7, 8)), cor2(0.5), half,
        c(th(4, t5 + 0.7 * m), th(4)), points(), alpha = c(m, 0))
  }
  # numeric items: outliers, very small and large variances
  tau <- th(8)
  tau[c(1, 5, 6)] <- list(NULL)
  for (o in c(100, 1e4)) {
    local({
      o <- o
      add(paste0("outlier", o), two(rep(0.7, 8)), cor2(0.5), half, tau,
          points(), missing = function(x, l) {
            x[1:6, 1] <- o * c(1, -1)
            x[5:10, 5] <- -o
            x[7:8, 6] <- o
            x
          })
    })
  }
  tau <- th(8)
  tau[c(1, 5)] <- list(NULL)
  for (v in c(1e-6, 1e4)) {
    add(paste0("variance", v), two(rep(0.7, 8)), cor2(0.5),
        replace(half, c(1, 5), v), tau, points())
  }
  # many categories, many items, few items, contradictory answers
  add("categories12", two(rep(0.7, 8)), cor2(0.5), half,
      th(8, seq(-2.5, 2.5, length.out = 11)), points())
  add("items60", one(rep(c(0.5, 0.7, 0.9), 20)), matrix(1), rep(0.5, 60),
      th(60), points())
  add("twoitems", two(rep(0.7, 4)), cor2(0.5), rep(0.5, 4), th(4), points())
  add("oneitem", one(0.7), matrix(1), 0.51, th(1), points())
  add("contradictory", one(rep(0.95, 6)), matrix(1), rep(0.0975, 6), th(6),
      points(), missing = function(x, l) {
        x[1:12, ] <- matrix(c(1, 5), 12, 6, byrow = TRUE)
        x[7:12, 1] <- c(1:5, 1)
        x[7:12, 4] <- 3
        x
      })
  for (v in c(1e-4, 1e4)) {
    add(paste0("factorvariance", v), two(rep(0.7, 8)), diag(c(v, 1)), half,
        th(8), points())
  }
  unname(out)
}

# random models
score_random <- function(which = 1:240) lapply(which, function(i) {
  set.seed(5000 + i)
  d <- sample(1:4, 1, prob = c(3, 4, 2, 1))
  per <- sample(2:6, 1)
  n_items <- d * per
  l <- matrix(0, n_items, d)
  for (j in 1:d) {
    l[(j - 1) * per + 1:per, j] <- runif(per, 0.2, 1.5) *
      sample(c(1, 1, 1, -1), per, TRUE)
  }
  if (d > 1 && runif(1) < 0.5) {
    for (j in sample(n_items, ceiling(n_items / 5))) {
      l[j, sample(d, 1)] <- runif(1, -0.6, 0.6)
    }
  }
  sd <- 10^runif(d, -1.5, 1.5)
  l <- round(l %*% diag(1 / sd, d), 6)
  a <- matrix(rnorm(d^2), d)
  psi <- diag(sd, d) %*% cov2cor(tcrossprod(a) + diag(0.3, d)) %*% diag(sd, d)
  k <- if (runif(1) < 0.4) sample(1:8, n_items, TRUE) else
    rep(sample(2:7, 1), n_items)
  if (all(k == 1)) k[1] <- 3
  tau <- lapply(k, function(k) {
    if (k > 1) sort(round(rnorm(k - 1, runif(1, -1, 1), 1.2), 3) +
                      seq_len(k - 1) * 1e-3)
  })
  theta <- runif(n_items, 0.1, 1.5)
  common <- list()
  if (n_items >= 4 && runif(1) < 0.35) {
    m <- sample(2:3, 1, prob = c(3, 1))
    v <- numeric(n_items)
    v[sample(n_items, m)] <- runif(m, 0.2, 0.9) * sample(c(-1, 1), m, TRUE)
    common <- list(v)
  }
  score_model(
    sprintf("random.%03d", i), l, (psi + t(psi)) / 2, theta, tau,
    alpha = if (runif(1) < 0.5) round(rnorm(d) * sd, 4), common = common,
    nu = ifelse(k == 1, 1, 0), seed = 6000 + i,
    eta = function(m) {
      e <- matrix(rnorm(24 * d), 24) %*% chol(m$cov) * c(1, 1, 3)
      sweep(e, 2, m$mean, "+")
    },
    missing = function(x, l) {
      x[runif(length(x)) < sample(c(0, 0.2, 0.6), 1)] <- NA
      x
    })
})

score_cases <- function() {
  out <- c(score_grid(), score_extremes(), score_random())
  names(out) <- vapply(out, `[[`, "", "id")
  quick <- c(paste0("grid.", c("f1.cont", "r3.o3", "second.o5", "third.mixin",
                               "bif.cont", "cross.mixin", "rescov.o3",
                               "sem.mixfac")),
             paste0("ext.", c("load0.99", "scale1000", "residual0.999",
                              "outlier100", "contradictory")),
             sprintf("random.%03d", seq(1, 240, 20)))
  stopifnot(quick %in% names(out))
  lapply(out, function(x) c(x, list(quick = x$id %in% quick)))
}

run_score_case <- function(case) {
  start <- proc.time()[["elapsed"]]
  log <- new.env()
  log$warnings <- character(0)
  is_ordered <- length(case$ordered) > 0
  fit <- attempt(lavaan(
    case$model, case$cal, ordered = if (is_ordered) case$ordered,
    do.fit = FALSE, meanstructure = TRUE, baseline = FALSE, h1 = FALSE,
    parameterization = if (is_ordered) "theta" else "default",
    missing = if (is_ordered) "pairwise" else "ml"))
  out <- list()
  if (inherits(fit, "failed")) {
    return(list(outputs = list(fit = structure(unclass(fit), error = TRUE)),
                warnings = character(0), seconds = 0))
  }
  m <- case$reference
  sd <- sqrt(diag(m$cov))
  y <- as.matrix(case$new)
  for (method in c("EBM", "ML", "EAP")) {
    s <- attempt(lavPredict(fit, newdata = case$new, method = method,
                            se = "standard"), log)
    if (inherits(s, "failed")) {
      out[[paste("scores", method)]] <- structure(unclass(s), error = TRUE)
      next
    }
    scaled <- sweep(unclass(s), 2, sd, "/")
    out[[paste("scores", method)]] <- flatten(scaled)
    se <- attr(s, "se")
    if (is.list(se)) se <- se[[1]]
    if (nrow(se) == nrow(s)) {
      out[[paste("scores se", method)]] <- flatten(sweep(se, 2, sd, "/"))
    }
    if (method == "EBM") {
      # the reference, for eight cases
      rows <- which(rowSums(!is.na(y)) > 0)
      rows <- rows[unique(round(seq(1, length(rows), length.out = 8)))]
      difference <- vapply(rows, function(i) {
        r <- posterior_mode(m, y[i, ])
        if (!r$converged) return(0)
        max(abs(r$eta / sd - scaled[i, ]))
      }, 0)
      out[["rule: EBM scores = reference"]] <-
        # (three or more items with a common residual: simulated probabilities)
        c(difference = max(difference),
          tolerance = if (any(vapply(m$common, function(v) sum(v != 0), 0) >
                                2)) 1e-3 else 1e-4)
    }
  }
  list(outputs = out, warnings = unique(log$warnings),
       seconds = proc.time()[["elapsed"]] - start)
}
