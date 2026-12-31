# tests for the U and Gamma matrices, the FMG tests and the difference tests
# of lavTestLRT(): the results are compared with an independent computation, or
# with the same model written in another way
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

HS <- HolzingerSwineford1939

## lavInspect() without a test or standard errors (N124) --------------------

model <- "f =~ x1 + a*x2 + b*x3 + x4 \n d := a * b"
none <- cfa(model, HS, test = "none")
none2 <- cfa(model, HS, test = "none", se = "none")
start <- cfa(model, HS, do.fit = FALSE)
# U = V - V D (D'V D)^-1 D'V, with the Gamma matrix of the raw data
Y <- as.matrix(HS[, paste0("x", 1:4)])
Yc <- sweep(Y, 2, colMeans(Y))
idx <- which(lower.tri(diag(4), diag = TRUE), arr.ind = TRUE)
Z <- Yc[, idx[, 1]] * Yc[, idx[, 2]]
Gamma <- crossprod(sweep(Z, 2, colMeans(Z))) / nrow(Z)
for (fit in list(none, none2, start)) {
  Sinv <- solve(fitted(fit)$cov)
  V <- 0.25 * Sinv[idx[, 1], idx[, 1]] * Sinv[idx[, 2], idx[, 2]] +
    0.25 * Sinv[idx[, 1], idx[, 2]] * Sinv[idx[, 2], idx[, 1]]
  w <- ifelse(idx[, 1] == idx[, 2], 1, 2)
  V <- V * tcrossprod(w)
  # the elements of V for the unique elements of the covariance matrix
  D <- unclass(lavInspect(fit, "delta"))
  U <- V - V %*% D %*% solve(t(D) %*% V %*% D) %*% t(D) %*% V
  near(lavInspect(fit, "UfromUGamma"), U, 1e-6)
  near(lavInspect(fit, "UGamma"), U %*% Gamma, 1e-5)
}
# no degrees of freedom
fit <- cfa("f =~ x1 + x2 + x3", HS, test = "none")
near(lavInspect(fit, "ugamma"), rep(0, 36), 1e-8)
# the standard errors are missing, and a vcov matrix does not exist
stopifnot(is.na(lavInspect(none2, "std.se")$lambda[2, 1]))
for (fit in list(none2, start)) {
  for (what in c("vcov", "vcov.std.all", "vcov.std.lv", "vcov.def",
                 "vcov.def.std.all", "vcov.def.joint")) {
    fails(lavInspect(fit, what), "vcov not available")
  }
}
stopifnot(identical(dim(lavTech(none2, "vcov")), c(0L, 0L)))

## FMG tests: the p value of a weighted sum of chi-squares (N128) -----------

wchisq <- lavaan:::lav_test_fmg_wchisq
# two weights: the angle and the length of a bivariate normal vector
two <- function(q, l) {
  angle <- (seq_len(5000) - 0.5) * pi / 5000
  mean(exp(-0.5 * q / (l[1] * cos(angle)^2 + l[2] * sin(angle)^2)))
}
# pairs of equal weights: a mixture of exponential distributions
pairs <- function(q, l) {
  sum(sapply(seq_along(l), function(j) {
    prod(l[j] / (l[j] - l[-j])) * exp(-0.5 * q / l[j])
  }))
}
# many weights: a mixture of chi-square distributions (Ruben, 1962)
ruben <- function(q, l, nterms = 800) {
  b <- min(l)
  r <- 1 - b / l
  g <- sapply(seq_len(nterms), function(k) 0.5 * sum(r^k))
  a <- c(prod(sqrt(b / l)), numeric(nterms))
  for (k in seq_len(nterms)) {
    a[k + 1L] <- sum(g[seq_len(k)] * a[k:1]) / k
  }
  stopifnot(abs(sum(a) - 1) < 1e-10)
  sum(a * pchisq(q / b, length(l) + 2 * (0:nterms), lower.tail = FALSE))
}
# the values, and (far in the tail) the ratios
same_p <- function(x, y) {
  near(x, y, 1e-9)
  if (y > 1e-250) near(x / y, 1, 1e-6)
}
set.seed(1)
ratio <- c(0, 1e-6, 0.01, 0.2, 0.9, 1.1, 2, 5, 20, 100)
for (r in c(1, 1 - 1e-12, 1 - 1e-6, 0.99, 0.5, 0.1, 0.01)) {
  for (l in list(c(1, r), 1e5 * c(r, 1), 1e-5 * c(1, r))) {
    for (q in sum(l) * ratio) same_p(wchisq(q, l), two(q, l))
  }
}
for (l in list(c(1, 0.5), c(0.2, 0.5, 1.5), c(0.3, 0.6, 1, 1.5, 2.5))) {
  for (q in 2 * sum(l) * ratio) same_p(wchisq(q, rep(l, 2)), pairs(q, l))
}
for (m in c(3, 7, 20, 50)) {
  for (l in list(runif(m, 0.2, 2), 1 + 1e-4 * rnorm(m))) {
    for (q in sum(l) * c(0.01, 0.5, 1, 1.5, 3)) {
      near(wchisq(q, l), ruben(q, l), 1e-9)
    }
  }
}
# one weight, equal weights, tiny weights, weights of zero
near(wchisq(3, 2), pchisq(1.5, 1, lower.tail = FALSE), 1e-12)
for (m in 1:50) {
  same_p(wchisq(60, rep(1.2, m)), pchisq(50, m, lower.tail = FALSE))
  same_p(wchisq(60, c(rep(1.2, m), 1e-9, 0)), pchisq(50, m, lower.tail = FALSE))
}
# negative weights: an F distribution, and the opposite sign
for (r in c(1e-3, 0.2, 1, 7)) {
  l <- c(rep(r, 4), rep(-1, 7))
  near(wchisq(0, l), pf(7 / 4 / r, 4, 7, lower.tail = FALSE), 1e-9)
  near(wchisq(0.8, l) + wchisq(-0.8, -l), 1, 1e-9)
}
stopifnot(wchisq(-1, c(1, 2)) == 1, wchisq(0, c(0, 0)) == 0,
          wchisq(1, c(-1, -2)) == 0, is.na(wchisq(NA, 1:2)))

# two degrees of freedom: these fits used to stop
for (seed in 1:12) {
  set.seed(seed)
  f <- rnorm(200)
  d <- as.data.frame(sapply(c(y1 = 1, y2 = 0.8, y3 = 0.9, y4 = 0.7),
                            function(l) l * f + rnorm(200)))
  fit <- cfa("f =~ y1 + y2 + y3 + y4", d, test = c("peba4", "all", "pall"))
  l <- Re(eigen(lavInspect(fit, "ugamma"))$values)[1:2]
  stat <- fit@test$standard$stat
  near(fit@test$all$pvalue, two(stat, l), 1e-8)
  near(fit@test$pall$pvalue, two(stat, (l + mean(l)) / 2), 1e-8)
  near(fit@test$peba4$pvalue, two(stat, (l + mean(l)) / 2), 1e-8)
}

## A.method = "exact" (N122) ------------------------------------------------

# the test of Satorra (2000), where the matrix A of the restrictions is given;
# K is a basis of the parameter space of H1 if this has equality constraints
hand <- function(fit1, fit0, A, K = diag(ncol(A))) {
  info <- lavInspect(fit1, "information")
  P <- K %*% solve(t(K) %*% info %*% K) %*% t(K)
  as_list <- function(x) if (is.list(x)) x else list(x)
  D <- as_list(lavInspect(fit1, "delta"))
  V <- as_list(lavInspect(fit1, "wls.v"))
  Gamma <- as_list(lavInspect(fit1, "gamma"))
  nobs <- fit1@SampleStats@nobs
  # two levels: per cluster
  if (lavInspect(fit1, "nlevels") > 1L) {
    nclusters <- lavInspect(fit1, "nclusters")
    Gamma <- lapply(Gamma, function(x) x * nclusters / nobs[[1]])
  }
  B <- 0
  for (g in seq_along(D)) {
    VD <- V[[g]] %*% D[[g]]
    B <- B + nobs[[g]] / sum(unlist(nobs)) * t(VD) %*% Gamma[[g]] %*% VD
  }
  AP <- A %*% P
  scaling <- sum(diag(solve(AP %*% t(A)) %*% AP %*% B %*% t(AP))) / nrow(A)
  (fit0@test[[1]]$stat - fit1@test[[1]]$stat) / scaling
}
exact <- function(fit1, fit0, a_method = "exact") {
  lavTestLRT(fit1, fit0, method = "satorra.2000", scaled_shifted = FALSE,
             A.method = a_method)[2, "Chisq diff"]
}
# rows of A: the names of two equal parameters, or of one fixed parameter; the
# parameters are those of a model without labels
restrict <- function(fit, ...) {
  par <- par_names(fit)
  t(sapply(list(...), function(x) {
    (par == x[1]) - (if (length(x) > 1L) (par == x[2]) else 0)
  }))
}
par_names <- function(fit) {
  pt <- parTable(fit)
  pt <- pt[pt$free > 0, ]
  level <- ifelse(pt$block > 1, paste0(".b", pt$block), "")
  paste0(pt$lhs, pt$op, pt$rhs, level)
}
basis <- function(A) qr.Q(qr(t(A)), complete = TRUE)[, -seq_len(nrow(A))]

mlm <- function(model, ...) cfa(model, HS, estimator = "MLM", ...)
v <- c("x1 + x2 + x3", "x1 + a*x2 + a*x3", "x1 + 0.5*x2 + 0.7*x3")
t_ <- c("x4 + x5 + x6", "x4 + b*x5 + b*x6")
s <- c("x7 + x8 + x9", "x7 + c*x8 + c*x9")
three <- function(i, j, k) {
  paste("v =~", v[i], "\n t =~", t_[j], "\n s =~", s[k])
}
h1 <- mlm(three(1, 1, 1))
# equal loadings, fixed loadings, no covariances
A <- restrict(h1, c("v=~x2", "v=~x3"))
near(exact(h1, mlm(three(2, 1, 1))), hand(h1, mlm(three(2, 1, 1)), A), 1e-4)
near(exact(h1, mlm(three(2, 1, 1), ceq.simple = TRUE)),
     hand(h1, mlm(three(2, 1, 1)), A), 1e-3)
h0 <- mlm(three(1, 1, 1), orthogonal = TRUE)
near(exact(h1, h0), hand(h1, h0, restrict(h1, "v~~t", "v~~s", "t~~s")), 1e-3)
# the factors and the variables in another order
h0 <- mlm("s =~ x7 + x9 + x8 \n t =~ x4 + x5 + x6 \n v =~ x1 + a*x3 + a*x2")
near(exact(h1, h0), hand(h1, h0, A), 1e-3)
# H1 has a constraint that also holds in H0
Ab <- restrict(h1, c("t=~x5", "t=~x6"))
Ac <- restrict(h1, c("s=~x8", "s=~x9"))
for (simple in c(FALSE, TRUE)) {
  h1b <- mlm(three(1, 2, 1), ceq.simple = simple)
  h0 <- mlm(three(2, 2, 1), ceq.simple = simple)
  near(exact(h1b, h0), hand(mlm(three(1, 2, 1)), h0, A, basis(Ab)), 1e-3)
  # two loadings of H1 are fixed: the numbers of the free parameters differ
  h0 <- mlm(three(3, 2, 2), ceq.simple = simple)
  near(exact(h1b, h0),
       hand(mlm(three(1, 2, 1)), h0,
            rbind(restrict(h1, "v=~x2", "v=~x3"), Ac), basis(Ab)), 1e-3)
}
# groups: with a constraint in H1; the intercepts and the latent means
g1 <- mlm(three(1, 1, 1), group = "school")
gl <- mlm(three(1, 1, 1), group = "school", group.equal = "loadings")
gp <- mlm(three(1, 1, 1), group = "school", group.equal = "loadings",
          group.partial = "v=~x2")
load <- paste0(rep(c("v", "t", "s"), each = 2), "=~x", c(2, 3, 5, 6, 8, 9))
Al <- do.call(restrict, c(list(g1), lapply(load, function(x) {
  c(x, paste0(x, ".b2"))
})))
near(exact(g1, gl), hand(g1, gl, Al), 1e-3)
near(exact(gp, gl), hand(gp, gl, Al[1, , drop = FALSE], basis(Al[-1, ])), 1e-3)
gi <- mlm(three(1, 1, 1), group = "school",
          group.equal = c("loadings", "intercepts"))
msg <- character(0L)
x <- withCallingHandlers(exact(gl, gi), warning = function(w) {
  msg <<- c(msg, conditionMessage(w))
  invokeRestart("muffleWarning")
})
stopifnot(length(msg) == 1L, grepl("is free in H0", msg))
near(x, exact(gl, gi, "delta"), 1e-8)

# two levels: a parameter with the same name in both levels
two <- function(w, b, extra = "") {
  paste("level: 1 \n f =~", w, "\n f ~ x1 \n",
        "level: 2 \n f =~", b, "\n f ~", extra, "w1 + w2")
}
mlr2 <- function(model) {
  sem(model, Demo.twolevel, cluster = "cluster", estimator = "MLR")
}
free <- "y1 + y2 + y3 + y4"
within <- "y1 + a*y2 + a*y3 + y4"
between <- "y1 + b*y2 + b*y3 + y4"
h1 <- mlr2(two(free, free))
Aw <- restrict(h1, c("f=~y2", "f=~y3"))
Ab <- restrict(h1, c("f=~y2.b2", "f=~y3.b2"))
h0 <- mlr2(two(within, free))
near(exact(h1, h0), hand(h1, h0, Aw), 1e-3)
h0 <- mlr2(two(free, between))
near(exact(h1, h0), hand(h1, h0, Ab), 1e-3)
h0 <- mlr2(two(free, free, "0*"))
near(exact(h1, h0), hand(h1, h0, restrict(h1, "f~w1.b2")), 1e-3)
h0 <- mlr2(two(within, between))
near(exact(h1, h0), hand(h1, h0, rbind(Aw, Ab)), 1e-3)
near(exact(mlr2(two(within, free)), h0),
     hand(mlr2(two(within, free)), h0, Ab, basis(Aw)), 1e-3)
# across the levels
h0 <- mlr2(two(within, within))
near(exact(h1, h0),
     hand(h1, h0, rbind(Aw, Ab, restrict(h1, c("f=~y2", "f=~y2.b2")))), 1e-3)

## the observed variables of the two models have another order (N134) -------

delta <- function(fit1, fit0) exact(fit1, fit0, "delta")
# the derivatives of the moments with names (the group, the two variables, and
# the level); one column for the parameters with the same label
named_delta <- function(fit) {
  D <- lavInspect(fit, "delta")
  if (!is.list(D)) D <- list(D)
  D <- do.call(rbind, lapply(seq_along(D), function(g) {
    x <- unclass(D[[g]])
    name <- sapply(strsplit(rownames(x), "~~"), function(y) {
      paste(sort(y), collapse = "~~")
    })
    rownames(x) <- paste(g, name, duplicated(name))
    x
  }))
  M <- sapply(unique(colnames(D)), function(x) as.numeric(colnames(D) == x))
  list(D = D %*% M, M = M)
}
# hand(), but the restrictions follow from these derivatives
hand2 <- function(fit1, fit0) {
  D1 <- named_delta(fit1)
  D0 <- named_delta(fit0)$D
  stopifnot(setequal(rownames(D1$D), rownames(D0)))
  D0 <- D0[rownames(D1$D), ]
  H <- solve(crossprod(D1$D), crossprod(D1$D, D0))
  A <- t(qr.Q(qr(H), complete = TRUE)[, -seq_len(ncol(H)), drop = FALSE])
  M <- D1$M
  hand(fit1, fit0, A %*% solve(crossprod(M), t(M)), M)
}
# (another order of the factors: also another order of the variables)
turned <- function(i, j, k) {
  paste("s =~", s[k], "\n t =~", t_[j], "\n v =~", v[i])
}
h1 <- mlm(turned(1, 1, 1))
h0 <- mlm(three(2, 1, 1))
near(delta(h1, h0), hand2(h1, h0), 1e-4)
near(delta(h1, h0), delta(mlm(three(1, 1, 1)), h0), 1e-3)
h1 <- mlm(turned(1, 2, 1))
h0 <- mlm(three(2, 2, 1))
near(delta(h1, h0), hand2(h1, h0), 1e-4)
h1 <- mlm(turned(1, 1, 1), group = "school")
near(delta(h1, gl), hand2(h1, gl), 1e-3)
# thresholds, and thresholds with means and variances
cats <- HS
for (x in paste0("x", 1:5)) {
  cats[[x]] <- findInterval(HS[[x]], quantile(HS[[x]], c(0.3, 0.7)))
}
for (ordered in list(paste0("x", 1:5), c("x1", "x4"))) {
  for (condx in c(FALSE, TRUE)) {
    dwls <- function(model) {
      sem(model, cats, ordered = ordered, estimator = "WLSM",
          conditional.x = condx)
    }
    h1 <- dwls("f =~ x1 + x5 + x4 + x3 + x2 \n f ~ agemo + ageyr")
    h0 <- dwls("f =~ x1 + a*x2 + a*x3 + x4 + x5 \n f ~ ageyr + agemo")
    near(delta(h1, h0), hand2(h1, h0), 1e-3)
  }
}
# two levels: another order in each level; the covariates also have another one
turn <- paste("level: 1 \n f =~ y1 + y4 + y3 + y2 \n f ~ x2 + x1 \n",
              "level: 2 \n f =~ y1 + y3 + y2 + y4 \n f ~ w2 + w1")
for (condx in c(FALSE, TRUE)) {
  mlrx <- function(model) {
    sem(model, Demo.twolevel, cluster = "cluster", estimator = "MLR",
        conditional.x = condx)
  }
  h1 <- mlrx(turn)
  h0 <- mlrx(sub("f ~ x1", "f ~ x1 + x2", two(within, between)))
  # (conditional.x = TRUE uses the same, unconditional, moments)
  if (!condx) expected <- hand2(h1, h0)
  near(delta(h1, h0), expected, 1e-3)
}
# the FMG tests: the same model, the variables in two orders
fmg <- function(fit1, fit0) {
  lavTestLRT(fit1, fit0, test = "pall_ug_ml")[2, "Chisq diff"]
}
h0 <- mlm(three(2, 1, 1))
near(fmg(mlm(turned(1, 1, 1)), h0), fmg(mlm(three(1, 1, 1)), h0), 1e-3)

## PML: the larger model is written in another way (N125) -------------------

# two data sets: with and without two equal loadings (of u1 and u2)
n <- 400
u <- paste0("u", 1:4)
pml_data <- function(loading) {
  set.seed(1)
  z <- rnorm(n)
  f <- 0.4 * z + rnorm(n)
  item <- function(l) l * f + rnorm(n)
  d <- as.data.frame(sapply(c(u1 = 0.9, u2 = loading, u3 = 0.9, u4 = 0.9),
                            function(l) findInterval(item(l), c(-0.5, 0.6))))
  data.frame(d + 1, y1 = 1 + item(0.9), y2 = 2 + item(loading), z = z,
             g = rep(1:2, n / 2))
}
pml <- function(model, d, ..., ordered = u) {
  # (no standard errors, and no baseline model: only to save time)
  sem(model, d, ordered = ordered, estimator = "PML", se = "none",
      baseline = FALSE, ...)
}
plrt <- function(fit1, fit0) {
  unlist(lavTestLRT(fit1, fit0, check_nested = FALSE)[2, c("Chisq diff",
                                                           "Df diff")])
}

# an own computation: the pairwise log-likelihood of every row of d, as a
# function of the 8 thresholds and the 6 correlations ("moments")
pair <- t(combn(4, 2))
loglik <- function(mom, d) {
  th <- rbind(-10, matrix(mom[1:8], 2), 10)
  out <- 0
  for (p in 1:6) {
    i <- pair[p, 1]
    j <- pair[p, 2]
    P <- function(a, b) {
      pbivnorm::pbivnorm(th[cbind(d[[i]] + a, i)], th[cbind(d[[j]] + b, j)],
                         rep(mom[8 + p], nrow(d)))
    }
    out <- out + log(P(1, 1) - P(0, 1) - P(1, 0) + P(0, 0))
  }
  out
}
rho <- function(l) l[pair[, 1]] * l[pair[, 2]]
# x1, x0: the estimates of the larger and the smaller model; mom1, mom0: the
# moments as a function of these parameters (for groups: a list, with one
# function per group); x1_h0: the larger model with the moments of the smaller.
# All the derivatives are numerical, and taken at x1_h0
own <- function(data, mom1, x1, x1_h0, mom0, x0) {
  as_list <- function(x) if (is.list(x)) x else list(x)
  data <- if (is.data.frame(data)) list(data) else data
  mom1 <- as_list(mom1)
  mom0 <- as_list(mom0)
  n <- sum(sapply(data, nrow))
  stat <- H <- J <- 0
  D1 <- D0 <- NULL
  for (g in seq_along(data)) {
    # the different answers, and the number of persons who gave them
    id <- do.call(paste, data[[g]][u])
    d <- data[[g]][!duplicated(id), ]
    w <- as.numeric(table(factor(id, unique(id))))
    ll <- function(m) loglik(m, d)
    m <- mom0[[g]](x0)
    near(mom1[[g]](x1_h0), m, 1e-6)
    D <- numDeriv::jacobian(mom1[[g]], x1_h0)
    D1 <- rbind(D1, D)
    D0 <- rbind(D0, numDeriv::jacobian(mom0[[g]], x0))
    # with respect to the moments
    H2 <- numDeriv::hessian(function(m) sum(w * ll(m)), m)
    H <- H - t(D) %*% H2 %*% D / n
    J <- J + crossprod(sqrt(w) * numDeriv::jacobian(ll, m) %*% D) / n
    stat <- stat + 2 * sum(w * (ll(mom1[[g]](x1)) - ll(m)))
  }
  # the restrictions: the directions of the smaller model, as parameters of the
  # larger one, and their orthogonal complement
  R <- qr.solve(D1, D0)
  A <- t(qr.Q(qr(R), complete = TRUE)[, -seq_len(ncol(R)), drop = FALSE])
  M <- A %*% solve(H) %*% J %*% solve(H) %*% t(A) %*%
    solve(A %*% solve(H) %*% t(A))
  s1 <- sum(diag(M))
  s2 <- sum(diag(M %*% M))
  c(s1 / s2 * stat, s1^2 / s2)
}
first <- function(fit) {
  x <- coef(fit)
  unname(x[!duplicated(names(x))])
}

smaller <- c("f =~ NA*u1 + a*u1 + a*u2 + u3 + u4 \n f ~~ 1*f",
             "f =~ 1*u1 + 1*u2 + u3 + u4", "f =~ u3 + a*u1 + a*u2 + u4")
larger <- c(
  std = "f =~ NA*u1 + u2 + u3 + u4 \n f ~~ 1*f",
  marker = "f =~ u1 + u2 + u3 + u4",
  marker3 = "f =~ NA*u1 + u2 + 1*u3 + u4",
  order = "f =~ u4 + u3 + u2 + u1",
  effect = paste("f =~ NA*u1 + a*u1 + b*u2 + c*u3 + d*u4",
                 "\n a + b + c + d == 4"),
  nonlinear = "f =~ NA*u1 + a*u1 + b*u2 + c*u3 + u4 \n a * b * c == 1",
  bounds = "f =~ u1 + lower(-3)*u2 + upper(9)*u3 + u4"
)
saturated <- c("u1 ~~ u2 + u3 + u4 \n u2 ~~ u3 + u4 \n u3 ~~ u4",
               "u4 ~~ u2 + u1 + u3 \n u3 ~~ u1 + u2 \n u1 ~~ u2")
mom_std <- function(x) c(x[5:12], rho(x[1:4]))
mom_equal <- function(x) c(x[4:11], rho(x[c(1, 1:3)]))
mom_saturated <- function(x) c(x[7:14], x[1:6])
tol <- 2e-5
for (loading in c(0.9, 1.5)) {
  d <- pml_data(loading)
  small <- lapply(smaller, pml, d)
  x0 <- first(small[[1]])
  # compared with the own computation: all the ways to write the two models
  fit1 <- pml(larger["std"], d)
  test <- own(d, mom_std, coef(fit1), x0[c(1, 1:11)], mom_equal, x0)
  for (fit in small) near(plrt(fit1, fit), test, tol)
  for (type in names(larger)[-1]) {
    near(plrt(pml(larger[type], d), small[[1]]), test, tol)
  }
  for (type in c("std", "marker")) {
    near(plrt(pml(larger[type], d, parameterization = "theta"), small[[1]]),
         test, tol)
    near(plrt(pml(larger[type], d, parameterization = "theta"),
              pml(smaller[2], d, parameterization = "theta")), test, tol)
  }
  # no factors
  fits <- lapply(saturated, pml, d)
  test <- own(d, mom_saturated, coef(fits[[1]]),
              c(rho(x0[c(1, 1:3)]), x0[4:11]), mom_equal, x0)
  for (fit in fits) near(plrt(fit, small[[1]]), test, tol)

  # a constraint that is in both models: with a fixed loading, as a constraint,
  # and as a single parameter (which can not be estimated: use the estimates)
  equal <- "f =~ NA*u1 + a*u1 + a*u2 + b*u3 + b*u4 \n f ~~ 1*f"
  fit0 <- pml(equal, d)
  text <- "f =~ NA*u1 + u2 + b*u3 + b*u4 \n f ~~ 1*f"
  fit1 <- pml(text, d)
  x0 <- first(fit0)
  test <- own(d, function(x) c(x[4:11], rho(x[c(1:3, 3)])), first(fit1),
              x0[c(1, 1:10)], function(x) c(x[3:10], rho(x[c(1, 1, 2, 2)])), x0)
  near(plrt(fit1, fit0), test, tol)
  near(plrt(pml("f =~ NA*u1 + u2 + 1*u3 + 1*u4", d), fit0), test, tol)
  near(plrt(pml("f =~ u1 + u2 + b*u3 + c*u4 \n b == c", d), fit0), test, tol)
  simple <- pml(text, d, ceq.simple = TRUE, start = parameterEstimates(fit1),
                optim.method = "none", optim.force.converged = TRUE)
  stopifnot(simple@Model@ceq.simple.only)
  near(plrt(simple, fit0), test, tol)

  # groups with equal loadings
  fit0 <- pml(larger["marker"], d, group = "g", group.equal = "loadings")
  fit1 <- pml(larger["std"], d, group = "g")
  x0 <- first(fit0) # 3 loadings, 8 thresholds, variance, thresholds, variance
  mom0 <- list(function(x) c(x[4:11], x[12] * rho(c(1, x[1:3]))),
               function(x) c(x[13:20], x[21] * rho(c(1, x[1:3]))))
  mom1 <- list(mom_std, function(x) mom_std(x[13:24]))
  l0 <- c(1, x0[1:3])
  test <- own(split(d, d$g), mom1, coef(fit1),
              c(l0 * sqrt(x0[12]), x0[4:11], l0 * sqrt(x0[21]), x0[13:20]),
              mom0, x0)
  near(plrt(fit1, fit0), test, 1e-4)
  for (type in c("marker", "order")) {
    near(plrt(pml(larger[type], d, group = "g"), fit0), test, 1e-4)
  }

  # covariates, and continuous items: the same test for every way to write it
  # (half of the persons: this is slow)
  d <- d[seq(1, n, 2), ]
  same <- function(change, ...) {
    fit0 <- pml(change(smaller[1]), d, ...)
    test <- plrt(pml(change(larger["std"]), d, ...), fit0)
    for (type in c("marker", "order")) {
      near(plrt(pml(change(larger[type]), d, ...), fit0), test, 1e-4)
    }
  }
  covariate <- function(x) paste(x, "\n f ~ z")
  same(covariate, conditional.x = TRUE)
  same(covariate, conditional.x = FALSE)
  same(function(x) gsub("u([12])", "y\\1", x), ordered = c("u3", "u4"))
}

## lavTestWald() without standard errors (N136) -----------------------------

model <- "f =~ x1 + a*x2 + b*x3 + x4"
fails(lavTestWald(cfa(model, HS, se = "none"), "a == b"), "vcov not available")
fails(lavTestWald(cfa(model, HS, do.fit = FALSE), "a == b"),
      "vcov not available")

## the names of the models (N166) -------------------------------------------

fit1 <- cfa("f =~ x1 + x2 + x3 + x4", HS)
fit0 <- cfa("f =~ x1 + a*x2 + a*x3 + x4", HS)
fits <- list(fit1, fit0)
model_names <- function(x) rownames(x)
stopifnot(
  identical(model_names(lavTestLRT(fit1, fit0)), c("fit1", "fit0")),
  identical(model_names(lavTestLRT(fits[[1]], fits[[2]])),
            c("fits[[1]]", "fits[[2]]")),
  identical(model_names(do.call(lavTestLRT, fits)), c("Model 1", "Model 2")),
  identical(model_names(do.call(anova, fits)), c("Model 1", "Model 2"))
)
# expressions with two lines, that start in the same way
long <- lavTestLRT(
  cfa(data = HS, estimator = "ML", meanstructure = TRUE, std.lv = FALSE,
      model = "f =~ x1 + x2 + x3 + x4"),
  cfa(data = HS, estimator = "ML", meanstructure = TRUE, std.lv = FALSE,
      model = "f =~ x1 + a*x2 + a*x3 + x4")
)
stopifnot(nrow(long) == 2L, all(nchar(model_names(long)) < 100L),
          !anyDuplicated(model_names(long)))
near(long[, "Chisq"], lavTestLRT(fit1, fit0)[, "Chisq"], 1e-3)
net <- do.call(lavTestNET, fits)
stopifnot(identical(colnames(net$nested), c("Model 1", "Model 2")))

## satorra.bentler.2010: the larger model is written in another way (N133) --

bdiag <- function(x) {
  Reduce(function(a, b) {
    rbind(cbind(a, matrix(0, nrow(a), ncol(b))),
          cbind(matrix(0, nrow(b), ncol(a)), b))
  }, x)
}
sb2010 <- function(fit1, fit0) {
  lavTestLRT(fit1, fit0, method = "satorra.bentler.2010")[2, "Chisq diff"]
}
# the formula of Satorra and Bentler (2010): both scaling factors are computed
# with the matrices of the smaller model. The columns of M are the derivatives
# of the moments of the larger model with respect to its parameters
sb_hand <- function(fit1, fit0, M1) {
  M0 <- named_delta(fit0)$D
  as_list <- function(x) if (is.list(x)) x else list(x)
  V <- as_list(lavInspect(fit0, "wls.v"))
  Gamma <- as_list(lavInspect(fit0, "gamma"))
  nobs <- unlist(fit0@SampleStats@nobs)
  W <- bdiag(Map("*", V, nobs / sum(nobs)))
  G <- bdiag(Map("/", Gamma, nobs / sum(nobs)))
  trace <- function(D) {
    WD <- W %*% D
    sum((W - WD %*% solve(t(D) %*% WD, t(WD))) * G)
  }
  m <- fitMeasures(fit0, "df") - fitMeasures(fit1, "df")
  scaling <- (trace(M0) - trace(M1)) / m
  (fit0@test[[1]]$stat - fit1@test[[1]]$stat) / scaling
}
# one factor with loadings l, variances e of the residuals (and means): the
# derivatives in the order (means,) vech(covariance matrix)
one_factor <- function(l, means = FALSE) {
  p <- length(l)
  ij <- which(lower.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  out <- cbind(sapply(1:p, function(k) {
    (ij[, 1] == k) * l[ij[, 2]] + (ij[, 2] == k) * l[ij[, 1]]
  }), sapply(1:p, function(k) as.numeric(ij[, 1] == k & ij[, 2] == k)))
  if (means) bdiag(list(diag(p), out)) else out
}
small <- "f =~ NA*x1 + a*x1 + a*x2 + x3 + x4 + x5 \n f ~~ 1*f"
large <- c("f =~ NA*x1 + x2 + x3 + x4 + x5 \n f ~~ 1*f",
           "f =~ x1 + x2 + x3 + x4 + x5",
           "f =~ x4 + x5 + x3 + x1 + x2",
           "f =~ NA*x1 + l1*x1 + l2*x2 + l3*x3 + x4 + x5 \n l1 + l2 + l3 == 3")
h0 <- mlm(small)
l <- coef(h0)[1:5]
expected <- sb_hand(mlm(large[1]), h0, one_factor(l))
for (model in large) near(sb2010(mlm(model), h0), expected, 1e-3)
# groups, with intercepts
h0 <- mlm(small, group = "school")
l2 <- lavInspect(h0, "est")[[2]]$lambda[, 1]
l1 <- lavInspect(h0, "est")[[1]]$lambda[, 1]
M1 <- bdiag(list(one_factor(l1, TRUE), one_factor(l2, TRUE)))
expected <- sb_hand(mlm(large[1], group = "school"), h0, M1)
for (model in large[1:3]) {
  near(sb2010(mlm(model, group = "school"), h0), expected, 1e-3)
}
# other units
units <- HS
units[paste0("x", 1:5)] <- t(t(HS[paste0("x", 1:5)]) * 10^c(4, 4, 0, -4, 2))
h0 <- cfa(small, units, estimator = "MLM")
expected <- sb2010(mlm(large[1]), mlm(small))
for (model in large[1:3]) {
  near(sb2010(cfa(model, units, estimator = "MLM"), h0), expected, 0.01)
}
# missing values, categorical data, covariates, two levels
same <- function(large, small, ...) {
  h0 <- sem(small, ...)
  test <- sapply(large, function(model) sb2010(sem(model, ...), h0))
  stopifnot(test > 0)
  near(test, rep(test[1], length(test)), 1e-3 * max(1, test))
}
miss <- HS
miss$x1[1:40] <- NA
miss$x4[30:60] <- NA
same(large[1:3], small, miss, missing = "ml", estimator = "MLR",
     information = "expected")
same(large[1:3], small, cats, ordered = paste0("x", 1:5), estimator = "WLSM")
x <- "\n f ~ ageyr + agemo"
same(paste(large[1:3], x), paste(small, x), HS, estimator = "MLM",
     conditional.x = TRUE)
# (the Hessian of MLR: if the parameters of H0 are not those of H1, it does not
# depend on the parameters of H1)
same(large[2:4], small, HS, estimator = "MLR")
same(large[2:3], small, HS, estimator = "MLR", group = "school")
same(large[2:3], small, miss, missing = "ml", estimator = "MLR")
h0 <- two("NA*y1 + a*y1 + a*y2 + y3 + y4 \n f ~~ 1*f", free)
x2 <- function(model) sub("f ~ x1", "f ~ x1 + x2", model)
same(c(x2(two(free, free)), turn), x2(h0), Demo.twolevel, cluster = "cluster",
     estimator = "MLR")
