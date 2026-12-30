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
