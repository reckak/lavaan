# tests for sam(): a covariate with a nonzero mean, equality constraints,
# two-level models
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

quiet_sam <- function(...) suppressWarnings(suppressMessages(sam(...)))

# estimates (what = "est"), or standard errors ("se"), of the regressions
slopes <- function(fit, what = "est") {
  pt <- parTable(fit)
  pt[[what]][pt$op == "~" & pt$free > 0]
}

set.seed(1)
n <- 400
x <- rnorm(n)
f <- 0.6 * x + rnorm(n)
m <- 0.4 * f + 0.3 * x + rnorm(n)
g <- 0.5 * f - 0.4 * x + 0.3 * m + rnorm(n)
item <- function(factor, loading) 1 + loading * factor + rnorm(n)
Data <- data.frame(x, m, x1 = item(f, 1), x2 = item(f, 0.8), x3 = item(f, 0.9),
                   x4 = item(g, 1), x5 = item(g, 0.8), x6 = item(g, 0.9),
                   grp = rep(c("a", "b"), n / 2), id = rep(1:20, each = 20),
                   w = exp(0.7 * rnorm(n)), k = sample(1:3, n, TRUE))
Data$z <- Data$x + 5
Data$mz <- Data$m - 10
y <- paste0("x", 1:6)
factors <- "f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n"
simple <- paste(factors, "f ~ x \n g ~ f + x \n")
model <- paste(factors, "f ~ x \n m ~ f + x \n g ~ f + x + m \n")
# the same model, with other means of the covariate and of the mediator
shifted <- function(model) {
  gsub("\\bm\\b", "mz", gsub("\\bx\\b", "z", model))
}

## sam_method = "global" with a mean structure -------------------------------

# own two-step estimates: the loadings and the residual variances of the
# separate measurement models are fixed, and the free intercepts reproduce the
# means, so that only the covariance matrix matters
step1 <- lapply(c("f =~ x1 + x2 + x3", "g =~ x4 + x5 + x6"), cfa, data = Data)
lambda <- rbind(diag(2)[c(1, 1, 1, 2, 2, 2), ], 0)
lambda[1:3, 1] <- lavInspect(step1[[1]], "est")$lambda
lambda[4:6, 2] <- lavInspect(step1[[2]], "est")$lambda
lambda <- cbind(lambda, c(numeric(6), 1))
theta <- diag(c(diag(lavInspect(step1[[1]], "est")$theta),
                diag(lavInspect(step1[[2]], "est")$theta), 0))
s <- cov(Data[c(y, "x")]) * (n - 1) / n
discrepancy <- function(par) {
  beta <- matrix(0, 3, 3)
  beta[1, 3] <- par[1]
  beta[2, c(1, 3)] <- par[2:3]
  path <- solve(diag(3) - beta)
  psi <- diag(c(exp(par[4:5]), s[7, 7]))
  sigma <- lambda %*% path %*% psi %*% t(path) %*% t(lambda) + theta
  c(determinant(sigma)$modulus) + sum(diag(solve(sigma, s)))
}
own <- nlminb(numeric(5), discrepancy, control = list(rel.tol = 1e-14))$par
for (extra in list(list(), list(conditional.x = TRUE))) {
  fit <- do.call(quiet_sam, c(list(shifted(simple), Data,
                                   sam.method = "global",
                                   meanstructure = TRUE), extra))
  near(slopes(fit), own[1:3], 1e-04)
}

# without a mean structure, the means do not matter: the same estimates,
# standard errors, and test statistics
for (se in c("twostep", "twostep.robust", "twostep.huber.white", "standard")) {
  fit <- quiet_sam(shifted(model), Data, sam.method = "global", se = se,
                   meanstructure = TRUE)
  other <- quiet_sam(model, Data, sam.method = "global", se = se,
                     meanstructure = FALSE)
  near(slopes(fit), slopes(other), 1e-04)
  near(slopes(fit, "se"), slopes(other, "se"), 5e-04)
  near(fitMeasures(fit, c("chisq", "df")), fitMeasures(other, c("chisq", "df")),
       1e-03)
  # the model reproduces the means
  near(fitted(fit)$mean, colMeans(Data[names(fitted(fit)$mean)]), 1e-03)
}
# the other parameters are those of sem(), with similar standard errors
other <- sem(shifted(model), Data, meanstructure = TRUE)
int <- function(fit, what) {
  pt <- parTable(fit)
  pt[[what]][pt$op == "~1" & pt$free > 0]
}
near(int(fit, "est"), int(other, "est"), 0.25)
fit <- quiet_sam(shifted(model), Data, sam.method = "global",
                 meanstructure = TRUE)
near(int(fit, "se") / int(other, "se"), rep(1, 7), 0.1)

# the origin of the covariate and of the mediator has no effect
shift_check <- function(model, data = Data, ...) {
  fit <- quiet_sam(model, data, sam.method = "global", ...)
  other <- quiet_sam(shifted(model), data, sam.method = "global", ...)
  near(slopes(other), slopes(fit), 1e-03)
  near(slopes(other, "se"), slopes(fit, "se"), 1e-03)
  near(sapply(other@test, `[[`, "stat"), sapply(fit@test, `[[`, "stat"), 0.02)
  near(slopes(fit), slopes(suppressWarnings(sem(model, data, ...))), 0.1)
  invisible(fit)
}
# (every factor has at least one observed item)
miss <- Data
for (v in y[-c(1, 4)]) miss[sample(n, 40), v] <- NA
shift_check(model, miss, missing = "ml")
shift_check(model, group = "grp")
# equal intercepts: group a has latent means of zero, group b has not
fit <- shift_check(simple, group = "grp",
                   group.equal = c("loadings", "intercepts"))
stopifnot(names(fit@test) == c("standard", "yuan.chan"))
# a second-order factor
shift_check("f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n h =~ f1 + 1*f2 \n
             h ~ x", meanstructure = TRUE)
# ordered items: the thresholds
ord <- Data
ord[y] <- lapply(Data[y], function(v) ordered(findInterval(v, c(-0.3, 1.8))))
for (cond in c(TRUE, FALSE)) shift_check(model, ord, conditional.x = cond)
# a latent predictor with a free mean
latent <- paste(factors, "x1 ~ 0*1 \n f ~ 1 \n g ~ f")
fit <- quiet_sam(latent, Data, sam.method = "global")
near(slopes(fit), slopes(quiet_sam(paste(factors, "g ~ f"), Data,
                                   sam.method = "global")), 1e-04)
# two levels: covariates at both levels
two <- "level: 1 \n fw =~ y1 + y2 + y3 \n fw ~ x1 + x2 \n
        level: 2 \n fb =~ y1 + y2 + y3 \n fb ~ w1 \n"
Two <- Demo.twolevel[Demo.twolevel$cluster <= 80, ]
fit <- quiet_sam(two, Two, cluster = "cluster", sam.method = "global")
other <- quiet_sam(two, transform(Two, x1 = x1 + 3, w1 = w1 - 4),
                   cluster = "cluster", sam.method = "global")
near(slopes(other), slopes(fit), 1e-03)
near(slopes(other, "se"), slopes(fit, "se"), 1e-03)
near(slopes(fit), slopes(sem(two, Two, cluster = "cluster")), 0.05)

## sam_method = "local": standard errors, and the origin of the covariates -----

two_step <- c("twostep", "twostep.robust", "twostep.huber.white", "standard")
# without a mean structure, the means do not matter
for (se in two_step) {
  fit <- quiet_sam(shifted(model), Data, se = se, meanstructure = TRUE)
  other <- quiet_sam(model, Data, se = se, meanstructure = FALSE)
  stopifnot(fit@Options$se == se)
  near(slopes(fit), slopes(other), 1e-04)
  near(slopes(fit, "se"), slopes(other, "se"), 5e-04)
}
# another origin of the covariate and of the mediator; standard errors that
# are similar to those of sem()
local_check <- function(model, data = Data, se = "twostep", ...,
                        estimator = "ML", mm_list = NULL) {
  fit <- quiet_sam(model, data, se = se, mm_list = mm_list,
                   meanstructure = TRUE, ...)
  other <- quiet_sam(shifted(model), data, se = se, mm_list = mm_list,
                     meanstructure = TRUE, ...)
  near(slopes(other), slopes(fit), 1e-04)
  near(slopes(other, "se"), slopes(fit, "se"), 1e-05)
  reference <- suppressWarnings(sem(shifted(model), data, meanstructure = TRUE,
                                    estimator = estimator, ...))
  near(slopes(other, "se") / slopes(reference, "se"),
       rep(1, length(slopes(fit))), 0.15)
}
local_check(simple, miss, "twostep.robust", missing = "ml")
local_check(simple, miss, "twostep.huber.white", missing = "ml")
# the default standard errors of sam() for this setting are robust; without
# constraints across the groups, they are those of a separate model per group
local_check(model, se = "default", group = "grp", conditional.x = TRUE,
            estimator = "MLR")
fit <- quiet_sam(model, Data, group = "grp", conditional.x = TRUE)
by_group <- lapply(split(Data, Data$grp), function(d) {
  quiet_sam(model, d, conditional.x = TRUE)
})
near(slopes(fit), unlist(lapply(by_group, slopes)), 1e-05)
near(slopes(fit, "se"), unlist(lapply(by_group, slopes, "se")), 1e-05)
local_check(simple, group = "grp", group.equal = c("loadings", "intercepts"))
local_check(simple, sampling.weights = "w", estimator = "MLR")
local_check(simple, cluster = "id", estimator = "MLR")
local_check(simple, ord, "twostep.robust", ordered = y, conditional.x = FALSE,
            estimator = "WLSMV")
# constraints in the structural part
local_check(paste(factors, "f ~ q*x \n m ~ r*f + s*x \n g ~ f + q*x \n
                            r == 2*s"))
# a composite
local_check(paste("f <~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n",
                  "g ~ f + x \n m ~ g"), mm_list = list(c("f", "g")))

## sam_method = "local": "f ~ 0*1" in the model ------------------------------

# the measurement models do not identify the latent means: fixing them has no
# effect, and the estimates are the own two-step estimates (see above)
zero <- "f ~ 0*1 \n g ~ 0*1 \n"
Sat <- paste(factors, "f ~ z \n g ~ f + z \n")
zero_check <- function(model, data = Data, line = zero, ...) {
  fit <- quiet_sam(paste(model, "\n", line), data, meanstructure = TRUE, ...)
  other <- quiet_sam(model, data, meanstructure = TRUE, ...)
  near(slopes(fit), slopes(other), 1e-06)
  near(slopes(fit, "se"), slopes(other, "se"), 1e-06)
  near(sapply(fit@test, `[[`, "df"), sapply(other@test, `[[`, "df"), 1e-10)
  invisible(fit)
}
near(slopes(zero_check(Sat)), own[1:3], 1e-04)
for (se in two_step) zero_check(Sat, se = se)
zero_check(Sat, sam.method = "fsr")
zero_check(Sat, conditional.x = TRUE)
zero_check(Sat, miss, missing = "ml", line = "g ~ 0*1")
zero_check(Sat, group = "grp")
for (cond in c(TRUE, FALSE)) {
  zero_check(Sat, ord, ordered = y, conditional.x = cond)
}
zero_check("f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n h =~ f1 + 1*f2 \n
            h ~ z", line = "h ~ 0*1")
zero_check(paste(factors, "f ~~ z \n g ~~ f + z \n x ~ f + g + f:g"))
zero_check(two, transform(Two, x1 = x1 + 3, w1 = w1 - 4),
           line = "fb ~ 0*1", cluster = "cluster")
zero_check(sub("level: 1", "level: 1 \n fw ~ 0*1", two), line = "fb ~ 0*1",
           transform(Two, x1 = x1 + 3, w1 = w1 - 4), cluster = "cluster")
# equal intercepts: the reference group has a mean that is fixed
equal <- list(group = "grp", group.equal = c("loadings", "intercepts"))
do.call(zero_check, c(list(Sat, line = "f ~ c(0, NA)*1 \n g ~ c(0, NA)*1"),
                      equal))
# a factor that does not depend on another variable (conditional.x = TRUE: it is
# an additional covariate of the structural part)
exo <- paste(factors, "g ~ f + z")
exo_1 <- "f =~ x1 + x2 + x3 \n mz ~ f + z"
for (cond in c(TRUE, FALSE)) {
  for (se in c("default", two_step[1:2])) {
    zero_check(exo, conditional.x = cond, se = se)
    zero_check(exo_1, line = "f ~ 0*1", conditional.x = cond, se = se)
  }
  zero_check(exo_1, line = "f ~ 0*1", conditional.x = cond, sam.method = "fsr")
  zero_check(exo_1, line = "f ~ 0*1", conditional.x = cond, group = "grp")
  zero_check(exo, ord, ordered = y, conditional.x = cond)
  zero_check(exo_1, line = "f ~ c(0, NA)*1", conditional.x = cond,
             group = "grp", group.equal = c("loadings", "intercepts"))
}
# but this is a restriction for the other group, and for an observed variable:
# as in the global approach, where the intercepts of the items are free
restricted_check <- function(model, tol, ...) {
  fit <- quiet_sam(model, Data, meanstructure = TRUE, ...)
  other <- quiet_sam(model, Data, sam.method = "global", meanstructure = TRUE,
                     ...)
  near(slopes(fit), slopes(other), tol)
  near(slopes(fit, "se") / slopes(other, "se"), 1 + 0 * slopes(fit), 0.15)
  fit
}
near_z <- paste(factors, "f ~ 0*1 + z \n g ~ 0*1 + f + z \n")
for (se in c("default", "twostep", "twostep.robust")) {
  do.call(restricted_check, c(list(near_z, 0.02, se = se), equal))
}
Data$m0 <- Data$m + 0.4 * 0.6 * 5 + 0.3 * 5
fit <- restricted_check(paste(factors, "f ~ 0*1 + z \n m0 ~ 0*1 + f + z \n
                                        g ~ m0"), 0.02)
stopifnot(fitMeasures(fit, "df") == 3)
# constraints on the intercepts of an observed variable that depends on a latent
# variable: these are the intercepts of the full model, not those of step 1
near_m <- paste(factors, "f ~ z \n m0 ~ f + z \n g ~ m0 \n")
do.call(restricted_check, c(list(near_m, 0.01, se = "twostep"), equal))
restricted_check(paste(near_m, "m0 ~ c(a, b)*1 \n a == b + 0.1"), 0.01,
                 se = "twostep", group = "grp")
# the mean of f does not depend on another variable: no shift
no_shift <- "f =~ x1 + x2 + x3 \n x9 ~ 0*1 + f + x7"
other <- quiet_sam(no_shift, HolzingerSwineford1939, sam.method = "global")
for (cond in c(TRUE, FALSE)) {
  fit <- quiet_sam(no_shift, HolzingerSwineford1939, conditional.x = cond)
  near(slopes(fit), slopes(other), 0.003)
}
# an indicator with a fixed intercept identifies the mean: a restriction of the
# structural part
marker <- "f =~ x1 + x2 + x3 \n x1 ~ 0*1 \n f ~ 0*1 + z"
fit <- quiet_sam(marker, Data, se = "none")
stopifnot(fitMeasures(fit, "df") == 1)
near(slopes(fit), mean(Data$x1) / mean(Data$z), 0.05)

## sam_method = "local": the intercepts of the items -------------------------

# elements of the parameter table: the free intercepts and thresholds
ints <- function(fit, what = "est") {
  pt <- parTable(fit)
  i <- which(pt$op %in% c("~1", "|") & pt$free > 0 & !pt$lhs %in% c("x", "z"))
  structure(pt[[what]][i], names = paste(pt$lhs, pt$op, pt$rhs, pt$block)[i])
}
# the same estimates (tol) and standard errors (their ratio) as in the global
# approach; the same correlations with the other parameters as in sem() (the
# global approach does not give the covariances with the loadings)
int_check <- function(model, data = Data, tol = 0.02, ratio = 0.1,
                      cor_tol = 0.2, se = "local", ...) {
  fit <- quiet_sam(model, data, meanstructure = TRUE, se = se, ...)
  other <- quiet_sam(model, data, meanstructure = TRUE, sam.method = "global",
                     ...)
  near(ints(fit), ints(other)[names(ints(fit))], tol)
  near(ints(fit, "se") / ints(other, "se")[names(ints(fit))],
       rep(1, length(ints(fit))), ratio)
  reference <- suppressWarnings(sem(model, data, meanstructure = TRUE, ...))
  int <- grep("^[xm][1-6z]*(~1|[|])", names(coef(reference)), value = TRUE)
  slope <- grep("=~|[^~]~[^~1]", names(coef(reference)), value = TRUE)
  near(cov2cor(vcov(fit))[int, slope], cov2cor(vcov(reference))[int, slope],
       cor_tol)
  stopifnot(fit@Options$se == se)
  invisible(fit)
}

# from the own two-step estimates (see above), and the means of the data
fit <- int_check(shifted(simple))
f_mean <- own[1] * mean(Data$z)
g_mean <- own[2] * f_mean + own[3] * mean(Data$z)
near(ints(fit)[paste(y, "~1  1")],
     colMeans(Data[y]) - lambda[1:6, 1] * f_mean - lambda[1:6, 2] * g_mean,
     1e-03)
# the model reproduces the sample means
means_check <- function(fit, data = Data) {
  near(fitted(fit)$mean, colMeans(data[names(fitted(fit)$mean)]), 1e-06)
}
means_check(fit)
for (se in two_step[1:3]) {
  means_check(int_check(shifted(model), se = se,
                        ratio = if (se == "twostep") 0.01 else 0.1))
}
# (an observed variable that depends on a latent variable: the same intercept as
#  in a regression with the same slopes)
fit <- quiet_sam(shifted(model), Data, meanstructure = TRUE)
near(ints(fit)["mz ~1  1"], mean(Data$mz) - slopes(fit)[2] * slopes(fit)[1] *
       mean(Data$z) - slopes(fit)[3] * mean(Data$z), 1e-06)
# (std.lv: sem() has other parameters)
int_check(shifted(simple), std.lv = TRUE, se = "twostep", ratio = 0.01,
          cor_tol = 1)
int_check(shifted(simple), miss, missing = "ml", ratio = 0.15)
int_check(shifted(simple), conditional.x = TRUE)
int_check(shifted(simple), sampling.weights = "w", ratio = 0.15)
int_check(shifted(simple), cluster = "id", ratio = 0.15)
means_check(quiet_sam(shifted(simple), Data, sam.method = "fsr",
                      meanstructure = TRUE))
int_check("f1 =~ x1 + x2 + x3 \n f2 =~ x4 + x5 + x6 \n h =~ f1 + 1*f2 \n
           h ~ z", ratio = 0.25, cor_tol = 1)
# equal intercepts in the groups: also the intercepts of the factors
int_check(shifted(simple), group = "grp", ratio = 0.2,
          group.equal = c("loadings", "intercepts"))
int_check(shifted(simple), group = "grp", ratio = 0.2)
# two levels: the total mean
Two2 <- transform(Two, x1 = x1 + 3, w1 = w1 - 4)
fit <- quiet_sam(two, Two2, cluster = "cluster", se = "twostep")
other <- quiet_sam(two, Two2, cluster = "cluster", sam.method = "global")
v <- paste0("y", 1:3)
near(fitted(fit)[[1]]$mean[v] + fitted(fit)[[2]]$mean[v],
     lavInspect(fit, "sampstat")[[2]]$mean[v], 0.01)
i <- grep("^y", names(ints(fit)))
near(ints(fit)[i], ints(other), 0.02)
near(ints(fit, "se")[i] / ints(other, "se"), rep(1, 3), 0.01)
# thresholds (conditional.x = TRUE: the residual thresholds do not depend on the
# mean of the covariate)
int_check(shifted(simple), ord, ordered = y, conditional.x = FALSE)
int_check(shifted(simple), ord, ordered = y, conditional.x = TRUE, cor_tol = 1)
# nothing changes if the measurement models identify the means
fit <- quiet_sam(paste(factors, "x1 ~ 0*1 \n f ~ 1 + z"), Data)
near(ints(fit)["f ~1  1"], mean(Data$x1) - slopes(fit)[1] * mean(Data$z), 1e-06)
# Monte Carlo samples of the parameters: a valid covariance matrix
Indirect <- paste(factors, "f ~ a*z \n g ~ b*f + z \n ab := a*b")
for (se in c("local", "twostep")) {
  stopifnot(message_of(fit <- sam(Indirect, Data, meanstructure = TRUE, se = se,
                                  se.def = "monte.carlo")) == "")
  pt <- parTable(fit)
  a <- pt[pt$label == "a", ]
  b <- pt[pt$label == "b", ]
  near(pt$se[pt$op == ":="], sqrt(a$est^2 * b$se^2 + b$est^2 * a$se^2), 0.02)
}
# skewed data: the robust standard errors
set.seed(2)
skew <- function(n) (rchisq(n, 1) - 1) / sqrt(2)
Skew <- data.frame(z = 2 + skew(n))
factor <- 0.7 * Skew$z + skew(n)
for (v in y[1:3]) Skew[[v]] <- factor + 0.6 * skew(n)
skewed <- "f =~ x1 + x2 + x3 \n f ~ z"
fit <- quiet_sam(skewed, Skew, meanstructure = TRUE)
other <- sem(skewed, Skew, meanstructure = TRUE, estimator = "MLR")
near(ints(fit, "se") / ints(other, "se"), rep(1, 3), 0.05)

## sam_method = "local": ordered and continuous items ------------------------

# ordered items: the intercept of a continuous variable
for (cond in c(TRUE, FALSE)) {
  fits <- lapply(list(quiet_sam, function(...) suppressWarnings(sem(...))),
                 function(fun) fun(model, ord, conditional.x = cond))
  se <- sapply(fits, function(fit) {
    pt <- parTable(fit)
    pt$se[pt$lhs == "m" & pt$op == "~1"]
  })
  near(se[1] / se[2], 1, 0.1)
}

## the Yuan-Chan test with equality constraints ------------------------------

# the same model: a constraint, or a fixed parameter
HS_model <- "visual =~ x1 + x2 + x3 \n textual =~ x4 + x5 + x6 \n
             speed =~ x7 + x8 + x9 \n textual ~ visual \n"
fits <- lapply(c("speed ~ textual + a*visual \n a == 0",
                 "speed ~ textual + 0*visual"), function(path) {
  quiet_sam(paste(HS_model, path), HolzingerSwineford1939,
            sam.method = "global", se = "none")
})
near(fits[[1]]@test$yuan.chan$stat, fits[[2]]@test$yuan.chan$stat, 1e-03)

## conditional.x = TRUE: factors that do not depend on the covariates --------

# the relations of these factors and the covariates are free in the structural
# part, as for conditional.x = FALSE: the same estimates, tests and degrees of
# freedom
Data$z2 <- rnorm(n) + 0.5 * f + 2
free_check <- function(model, df, data = Data, tol = 1e-04, ratio = 0.1, ...) {
  fits <- lapply(c(TRUE, FALSE), function(cond) {
    quiet_sam(model, data, meanstructure = TRUE, conditional.x = cond, ...)
  })
  test <- sapply(fits, fitMeasures, c("chisq", "df"))
  near(slopes(fits[[1]]), slopes(fits[[2]]), tol)
  near(test[1, 1], test[1, 2], 0.01)
  near(test[2, ], c(df, df), 1e-10)
  near(slopes(fits[[1]], "se") / slopes(fits[[2]], "se"),
       rep(1, length(slopes(fits[[1]]))), ratio)
}
free_check("f =~ x1 + x2 + x3 \n mz ~ f + z", 0)
free_check(paste(factors, "mz ~ f + g + z + z2"), 0)
# (g and z are related only by f)
free_check(paste(factors, "g ~ f + z2 \n mz ~ g + z"), 3, ratio = 0.15)
fits <- lapply(c(TRUE, FALSE), function(cond) {
  quiet_sam(paste(factors, "mz ~ f + g + z + z2"), Data, group = "grp",
            conditional.x = cond)
})
near(slopes(fits[[1]]), slopes(fits[[2]]), 1e-04)
near(sapply(fits, fitMeasures, "df"), c(0, 0), 1e-10)
ord$z2 <- Data$z2
fit <- quiet_sam(paste(factors, "mz ~ f + g + z + z2"), ord, ordered = y,
                 conditional.x = TRUE)
near(fitMeasures(fit, "df"), 0, 1e-10)

## sam_method = "local": equal latent means in the groups --------------------

# with equal intercepts of the indicators, group.equal = "means" (or fixed
# intercepts of the factors in all the groups) is a restriction of the
# structural part, with the same degrees of freedom as in sem()
Data$grp3 <- rep(1:3, length.out = n)
means_equal <- function(model, df, tol = 0.03, line = "", means = "means",
                        ...) {
  fits <- lapply(c(FALSE, TRUE), function(equal) {
    quiet_sam(if (equal) paste(model, line) else model, Data,
              meanstructure = TRUE,
              group.equal = c("loadings", "intercepts", if (equal) means), ...)
  })
  global <- quiet_sam(paste(model, line), Data, meanstructure = TRUE,
                      sam.method = "global",
                      group.equal = c("loadings", "intercepts", means), ...)
  near(fitMeasures(fits[[2]], "df") - fitMeasures(fits[[1]], "df"), df, 1e-10)
  stopifnot(fitMeasures(fits[[2]], "chisq") >
              fitMeasures(fits[[1]], "chisq") + 1e-04)
  near(slopes(fits[[2]]), slopes(global), tol)
  near(slopes(fits[[2]], "se") / slopes(global, "se"),
       rep(1, length(slopes(global))), 0.2)
  own <- ints(fits[[2]])
  own <- own[grep("^x", names(own))] # the indicators
  near(own, ints(global)[names(own)], 0.1)
  invisible(fits[[2]])
}
chisq <- vapply(c(TRUE, FALSE), function(cond) {
  means_equal(shifted(simple), 2, group = "grp", conditional.x = cond)
  means_equal(shifted(simple), 4, group = "grp3", conditional.x = cond)
  # f does not depend on z; the intercept of mz is equal in the groups
  fit <- means_equal("f =~ x1 + x2 + x3 \n mz ~ f + z", 1, group = "grp",
                     tol = 0.07, conditional.x = cond)
  fitMeasures(fit, "chisq")[[1]]
}, numeric(1))
near(chisq[1] / chisq[2], 1, 0.5)
fit <- means_equal(shifted(simple), 2, group = "grp")
other <- means_equal(shifted(simple), 2, group = "grp", means = NULL,
                     line = "\n f ~ c(0, 0)*1 \n g ~ c(0, 0)*1")
near(slopes(fit), slopes(other), 1e-06)
# the free means of a factor that does not depend on the covariate (they are
# means also for conditional.x = TRUE)
fits <- lapply(c(TRUE, FALSE), function(cond) {
  quiet_sam("f =~ x1 + x2 + x3 \n mz ~ f + z \n
             f ~ c(0, NA, NA)*1 + c(m1, m2, m2)*1", Data, group = "grp3",
            group.equal = c("loadings", "intercepts"), conditional.x = cond)
})
means <- lapply(fits, function(fit) {
  pt <- parTable(fit)
  pt[pt$lhs == "f" & pt$op == "~1", c("est", "se")]
})
near(means[[1]]$est, means[[2]]$est, 1e-02)
near(means[[1]]$est[2], means[[1]]$est[3], 1e-06)
near(means[[1]]$se[2:3] / means[[2]]$se[2:3], c(1, 1), 0.1)

# without covariates: the equal mean is not the one of the first group; the
# test is the one of the difference with sem()
shift2 <- Data
shift2[shift2$grp == "b", y] <- shift2[shift2$grp == "b", y] + 0.3
eq_int <- c("loadings", "intercepts")
latent <- paste(factors, "g ~ f")
fit <- quiet_sam(latent, shift2, group = "grp",
                 group.equal = c(eq_int, "means"))
fits <- lapply(list(eq_int, c(eq_int, "means")), function(equal) {
  sem(latent, shift2, group = "grp", group.equal = equal)
})
sem_diff <- fitMeasures(fits[[2]], c("chisq", "df")) -
  fitMeasures(fits[[1]], c("chisq", "df"))
near(fitMeasures(fit, "df"), sem_diff[2], 1e-10)
near(fitMeasures(fit, "chisq.scaled") / sem_diff[1], 1, 0.25)
struc <- quiet_sam(latent, shift2, group = "grp", output = "list",
                   group.equal = c(eq_int, "means"))$FIT.PA
means <- parTable(struc)
means <- means$est[means$lhs == "f" & means$op == "~1"]
near(means[1], means[2], 1e-06)

## two-level models with conditional.x = TRUE --------------------------------

for (method in c("local", "global")) {
  msg <- message_of(sam(two, Two, cluster = "cluster", conditional.x = TRUE,
                        sam.method = method, se = "none"))
  stopifnot(grepl("conditional_x = TRUE is not available", msg))
}
fit <- quiet_sam(two, Two, cluster = "cluster", conditional.x = TRUE)
other <- quiet_sam(two, Two, cluster = "cluster")
near(coef(fit), coef(other), 1e-06)
near(slopes(fit, "se"), slopes(other, "se"), 1e-06)
near(slopes(fit), slopes(sem(two, Two, cluster = "cluster",
                             conditional.x = TRUE)), 0.05)

## ordered outcomes in the structural part ----------------------------------

# the thresholds are those of the full model, also if the covariates have a
# mean that is not zero, and if they are equal in the groups. The structural
# part is almost saturated, so all the estimates are close to those of sem()
set.seed(5)
Ord <- Data[rep(seq_len(n), 2), ]
Ord$z <- Ord$z - 2 + rnorm(2 * n)
Ord$o <- cut(0.4 * Ord$z + 0.6 * rep(f, 2) + rnorm(2 * n),
             c(-Inf, 0.5, 2, Inf), labels = FALSE)
simple_o <- "f =~ x1 + x2 + x3 \n f ~ z \n o ~ f + z"
struc_par <- function(fit, what) {
  pt <- parTable(fit)
  pt <- pt[pt$free > 0 & (pt$op %in% c("~", "|", "~*~") |
                            pt$lhs == "f" & pt$op == "~1"), ]
  structure(pt[[what]], names = pt$op)
}
near_sem <- function(..., model = simple_o, method = "local", tol = 0.05,
                     se_tol = 0.12) {
  fit <- quiet_sam(model, Ord, ordered = "o", sam.method = method, ...)
  other <- suppressWarnings(sem(model, Ord, ordered = "o", ...))
  near(struc_par(fit, "est"), struc_par(other, "est"), tol)
  # (thresholds that are not a function of the structural part have no standard
  # errors)
  se <- struc_par(fit, "se")
  ok <- se > 0
  stopifnot(ok[names(se) != "|"])
  near(se[ok] / struc_par(other, "se")[ok], rep(1, sum(ok)), se_tol)
  invisible(fit)
}
eq_all <- c("loadings", "intercepts", "thresholds")
for (method in c("local", "global")) {
  for (cond in c(TRUE, FALSE)) {
    near_sem(method = method, conditional.x = cond)
    near_sem(method = method, conditional.x = cond, group = "grp")
    # equal thresholds: a function of the structural part
    fit <- near_sem(method = method, conditional.x = cond, group = "grp",
                    group.equal = eq_all, tol = 0.2, se_tol = 0.35)
    pt <- parTable(fit)
    stopifnot(pt$se[pt$op == "|"] > 0,
              pt$est[pt$lhs %in% c("f", "o") & pt$op == "~1" &
                       pt$free == 0L] == 0)
  }
}

## equal intercepts in the groups, not ML with complete data -----------------

# the free means of the factors are the differences between the groups. The
# expected values are the means of the Bartlett scores, for the sample means
means_of <- function(..., data = Data) {
  fit <- quiet_sam(paste(factors, "g ~ f"), data, group = "grp",
                   group.equal = eq_int, ...)
  # (missing values: the means of the saturated model for all the items)
  stat <- lavInspect(fit, "sampstat")
  diff_means <- vapply(strsplit(factors, "\n")[[1]][1:2], function(m) {
    mm <- cfa(m, data, group = "grp", group.equal = eq_int, ...)
    est <- lavInspect(mm, "est")
    diff(vapply(1:2, function(g) {
      w <- drop(est[[g]]$lambda) / diag(est[[g]]$theta)
      sum(w * (stat[[g]]$mean[names(w)] - drop(est[[g]]$nu))) /
        sum(w * est[[g]]$lambda)
    }, numeric(1)))
  }, numeric(1))
  means <- lavInspect(fit, "mean.lv")
  near(means[[1]], c(0, 0), 1e-10)
  near(means[[2]], diff_means, 1e-03)
}
means_of()
for (estimator in c("GLS", "ULS", "WLS")) means_of(estimator = estimator)
means_of(data = miss, missing = "ml")
