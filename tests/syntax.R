# tests for the arguments of the fitting functions: the order of the names in
# a covariance, the names and the order of the groups, update(), random numbers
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

HS <- HolzingerSwineford1939
HS$g <- ifelse(HS$school == "Pasteur", "P", "G")
n <- nrow(HS)
y <- paste0("x", 1:4)

## a ~~ b and b ~~ a are the same parameter ---------------------------------

# the residual covariance of two regressions: a saturated model, and the
# likelihood ratio test of a covariance of zero
res <- residuals(lm(cbind(x1, x2) ~ ageyr, HS))
own_cov <- crossprod(res)[1, 2] / n
own_chisq <- -n * log(1 - cor(res)[1, 2]^2)
for (path in c("x1 + x2 ~ ageyr \n", "x2 + x1 ~ ageyr \n")) {
  for (pair in c("", "x1 ~~ x2", "x2 ~~ x1", "x1 ~~ a*x2", "x2 ~~ a*x1")) {
    fit <- sem(paste(path, pair), HS)
    near(fitMeasures(fit, c("npar", "df")), c(5, 0), 1e-08)
    est <- parTable(fit)$est[parTable(fit)$op == "~~" &
                               parTable(fit)$lhs != parTable(fit)$rhs]
    near(est, own_cov, 1e-04)
  }
  for (pair in c("x1 ~~ 0*x2", "x2 ~~ 0*x1")) {
    fit <- sem(paste(path, pair), HS)
    near(fitMeasures(fit, c("chisq", "df")), c(own_chisq, 1), 1e-03)
  }
}
# no pair twice: latent and observed variables, covariates, groups, and levels
unique_pairs <- function(pt) {
  k <- pt$op == "~~"
  key <- paste(pmin(pt$lhs, pt$rhs), pmax(pt$lhs, pt$rhs), pt$block)[k]
  stopifnot(any(k), !anyDuplicated(key))
}
factors <- "f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n h =~ x7 + x8 + x9 \n"
pairs <- c("g ~~ f \n h ~~ f \n h ~~ g", "h + g ~ ageyr \n g ~~ h",
           "h + g ~ ageyr + sex \n sex ~~ ageyr")
two <- "group: 1 \n x1 + x2 ~ x3 \n x1 ~~ x2 \n
        group: 2 \n x2 + x1 ~ x3 \n x1 ~~ x2 \n"
for (model in c(paste(factors, pairs), two)) {
  unique_pairs(lavaanify(model, auto = TRUE, model.type = "sem",
                         fixed.x = FALSE, ngroups = 1 + (model == two)))
}
level <- "level: 1 \n y1 + y2 + y3 ~ x1 \n level: 2 \n"
between <- c("y1 + y2 + y3 ~ w1", "y3 + y2 + y1 ~ w1",
             "y3 + y2 + y1 ~ w1 \n y1 ~~ y2 \n y1 ~~ y3")
fits <- lapply(paste(level, between), sem, data = Demo.twolevel,
               cluster = "cluster", se = "none")
for (fit in fits) {
  unique_pairs(parTable(fit))
  near(fitMeasures(fit, c("npar", "df", "logl")),
       fitMeasures(fits[[1]], c("npar", "df", "logl")), 1e-03)
}
# both orders in the syntax: still a duplicate
msg <- message_of(sem("x1 + x2 ~ ageyr \n x1 ~~ x2 \n x2 ~~ x1", HS))
stopifnot(grepl("duplicate", msg))

## lavaanList(): the groups have the same order in all data sets ------------

model <- "f =~ x1 + x2 + x3"
first <- HS[order(HS$g), ]
other <- first[n:1, ]
direct <- function(data, label, ...) {
  coef(cfa(model, data, group = "g", group.label = label, ...))
}
quiet <- function(expr) suppressWarnings(suppressMessages(expr))
lists <- list(first, other[-(1:20), ], first[-(1:20), ])
for (label in list(NULL, c("P", "G"))) {
  fit <- quiet(do.call(cfaList, c(list(model, lists, group = "g"),
                                  if (!is.null(label)) {
                                    list(group.label = label)
                                  })))
  if (is.null(label)) label <- c("G", "P")
  near(coef(fit), sapply(lists, direct, label = label), 1e-04)
}
fit <- quiet(lavaanList(model, lists, cmd = "sem", group = "g",
                        group.equal = "loadings"))
near(coef(fit), sapply(lists, direct, label = c("G", "P"),
                       group.equal = "loadings"), 1e-04)
# different models for the groups
blocks <- "group: P \n f =~ x1 + x2 + x3 \n group: G \n f =~ x4 + x5 + x6 \n"
fit <- quiet(cfaList(blocks, lists, group = "g"))
near(coef(fit), sapply(lists, function(data) {
  coef(cfa(blocks, data, group = "g", group.label = c("G", "P")))
}), 1e-04)
# a data set with other groups is not used; missing values are no group
absent <- transform(other, g = "P")
extra <- other
extra$g[1:40] <- "X"
unknown <- other
unknown$g[1:3] <- NA
fit <- quiet(cfaList(model, list(first, absent, extra, unknown), group = "g"))
stopifnot(fit@meta$ok == c(TRUE, FALSE, FALSE, TRUE))
near(coef(fit)[, 4], direct(unknown[-(1:3), ], c("G", "P")), 1e-04)

## sample statistics for multiple groups are matched by name ----------------

split_data <- split(HS[y], HS$g)
stats <- list(sample.cov = lapply(split_data, cov),
              sample.mean = lapply(split_data, colMeans),
              sample.nobs = sapply(split_data, nrow))
model <- "f =~ x1 + x2 + x3 + x4"
label <- c("P", "G")
raw <- cfa(model, HS, group = "g", group.label = label)
stats_fit <- function(stats, ...) {
  do.call(cfa, c(list(model, group.label = label), stats, list(...)))
}
same_fit <- function(fit, raw) {
  stopifnot(lavInspect(fit, "group.label") == lavInspect(raw, "group.label"),
            unlist(lavInspect(fit, "nobs")) == unlist(lavInspect(raw, "nobs")))
  near(coef(fit), coef(raw), 1e-04)
  near(fit@test$standard$stat.group, raw@test$standard$stat.group, 1e-03)
}
same_fit(stats_fit(stats), raw)
same_fit(stats_fit(lapply(stats, `[`, label)), raw)
# every argument has its own order; no group.label: the order of sample.cov
same_fit(stats_fit(list(sample.cov = stats$sample.cov,
                        sample.mean = stats$sample.mean[label],
                        sample.nobs = as.list(stats$sample.nobs))), raw)
same_fit(cfa(model, sample.cov = stats$sample.cov,
             sample.mean = stats$sample.mean[label],
             sample.nobs = stats$sample.nobs[label]),
         cfa(model, HS, group = "g", group.label = c("G", "P")))
# the weight matrix
raw_wls <- cfa(model, HS, group = "g", group.label = label, estimator = "WLS")
gamma <- lavInspect(raw_wls, "gamma")
near(coef(stats_fit(stats, estimator = "WLS", NACOV = gamma[2:1],
                    WLS.V = lapply(gamma[2:1], solve),
                    sample.cov.rescale = FALSE)),
     coef(raw_wls), 1e-04)
# no names: by position; other names: also by position, with a warning
bare <- lapply(stats, function(x) unname(x[label]))
same_fit(stats_fit(bare), raw)
# only sample.cov has names, in another order than group.label: the other
# statistics are in the order of sample.cov (with a warning)
partly <- lapply(stats, unname)
names(partly$sample.cov) <- names(stats$sample.cov)
stopifnot(!identical(names(partly$sample.cov), label),
          grepl("same order as in", message_of(stats_fit(partly))))
same_fit(suppressWarnings(stats_fit(partly)), raw)
wrong <- lapply(bare, stats::setNames, c("a", "b"))
stopifnot(grepl("a.*b", message_of(stats_fit(wrong))))
same_fit(suppressWarnings(stats_fit(wrong)), raw)
# only some of the names match
wrong <- lapply(bare, stats::setNames, c("P", "b"))
stopifnot(inherits(try(suppressWarnings(stats_fit(wrong)), silent = TRUE),
                   "try-error"))

## update(): every form of the model argument --------------------------------

syntax <- "f =~ x1 + x2 + x3 + x4"
forms <- list(table = parTable(cfa(syntax, HS))[c("lhs", "op", "rhs", "free",
                                                  "ustart")],
              text = syntax)
robust <- cfa(syntax, HS, estimator = "MLR")
added <- cfa(paste(syntax, "\n x1 ~~ x2"), HS)
check_update <- function(fit) {
  new <- update(fit, estimator = "MLR")
  near(coef(new), coef(robust), 1e-05)
  near(diag(vcov(new)), diag(vcov(robust)), 1e-05)
  for (add in list("x1 ~~ x2", list(lhs = "x1", op = "~~", rhs = "x2",
                                    free = 1))) {
    new <- update(fit, add = add)
    near(fitMeasures(new, c("npar", "chisq")),
         fitMeasures(added, c("npar", "chisq")), 1e-03)
  }
  near(fitMeasures(update(fit, model = "f =~ x1 + x2 + x3"), "npar"), 6, 1e-08)
  stopifnot(is.call(update(fit, estimator = "MLR", evaluate = FALSE)))
}
check_update(cfa("f =~ x1 + x2 + x3 + x4", HS))
check_update(cfa(syntax, HS))
check_update(cfa(paste0("f =~ x1 + x2 ", "+ x3 + x4"), HS))
check_update(cfa(c("f =~ x1 + x2", "f =~ x3 + x4"), HS))
check_update(cfa(forms$text, HS))
check_update(cfa(forms[["table"]], HS))
check_update(cfa(cfa(syntax, HS), HS))
check_update(sem(if (n > 0) syntax else "", data = HS))
check_update(lavaan(paste(syntax), HS, auto.var = TRUE, auto.fix.first = TRUE))
# the arguments of a function that is no longer active
fit_model <- function(argument) cfa(argument, HS)
check_update(fit_model(syntax))
fit_model <- function(argument) cfa(paste(argument), HS)
check_update(fit_model(syntax))
# inside a function: the variables of the function are used
local_update <- function(own_syntax, own_data) {
  fit <- cfa(paste(own_syntax), own_data)
  update(fit, estimator = "MLR")
}
near(coef(local_update(syntax, HS[1:200, ])), coef(cfa(syntax, HS[1:200, ])),
     1e-05)
# lapply(), and sam()
new <- lapply(list(cfa(paste(syntax), HS)), update, data = HS[1:200, ])[[1]]
near(coef(new), coef(cfa(syntax, HS[1:200, ])), 1e-05)
two_step <- "f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n g ~ f"
fit <- sam(paste(two_step), HS, se = "none")
near(vcov(update(fit, se = "local")), vcov(sam(two_step, HS, se = "local")),
     1e-06)

# random numbers in the arguments -------------------------------------------

# every call must use a new sample, the same as if it was drawn before the call
draw <- function(data = HS) data[sample(nrow(data), replace = TRUE), ]
for (fun in list(cfa, sem, lavaan)) {
  model <- if (identical(fun, lavaan)) "x1 ~ x2 \n x1 ~~ x1" else
    "f =~ x1 + x2 + x3"
  set.seed(1)
  inside <- sapply(1:3, function(i) coef(fun(model, data = draw()))[1])
  set.seed(1)
  before <- sapply(1:3, function(i) {
    data <- draw()
    coef(fun(model, data = data))[1]
  })
  near(inside, before, 1e-06)
  stopifnot(length(unique(round(inside, 6))) == 3L)
}
# also in the model
set.seed(1)
model_names <- replicate(5, {
  names(coef(cfa(paste("f =~ x1 + x2 +", sample(paste0("x", 3:9), 1)), HS)))[2]
})
stopifnot(length(unique(model_names)) > 1L)

# and in the arguments that lavaan() uses later than the data
set.seed(1)
groups <- replicate(8, {
  lavInspect(cfa("f =~ x1 + x2 + x3", HS,
                 group = sample(c("school", "sex"), 1)), "group")
})
stopifnot(length(unique(groups)) == 2L)
set.seed(1)
fixed <- replicate(3, {
  coef(cfa("f =~ x1 + x2 + a*x3", HS,
           constraints = paste("a ==", runif(1))))[["a"]]
})
stopifnot(length(unique(round(fixed, 6))) == 3L)

# a fit does not change the random numbers of the user
set.seed(1)
want <- runif(1)
set.seed(1)
fit <- cfa(syntax, HS)
stopifnot(identical(runif(1), want))
rm(.Random.seed, envir = globalenv())
fit <- cfa(syntax, HS)
stopifnot(!exists(".Random.seed", envir = globalenv(), inherits = FALSE))
