# tests for sam(): defined parameters, constraints, and the covariances of the
# estimates of the measurement part and the structural part

library(lavaan)

near <- function(x, y, tol) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(as.numeric(x) - as.numeric(y)) < tol))
}
quiet_sam <- function(...) suppressWarnings(suppressMessages(sam(...)))
message_of <- function(expr) {
  msg <- tryCatch({
    expr
    ""
  }, error = conditionMessage)
  gsub("\\s+", " ", msg)
}

set.seed(5)
n <- 120
z <- rnorm(n) + 1
f <- 0.5 * z + rnorm(n)
g <- 0.6 * f - 0.3 * z + rnorm(n)
item <- function(factor, loading) 1 + loading * factor + rnorm(n, sd = 0.8)
Data <- data.frame(z, x1 = item(f, 1), x2 = item(f, 0.8), x3 = item(f, 0.9),
                   x4 = item(g, 1), x5 = item(g, 0.8), x6 = item(g, 0.9),
                   grp = rep(c("a", "b"), n / 2))
base <- "f =~ x1 + a*x2 + x3
         g =~ x4 + b*x5 + x6
         g ~ s*f + z
         f ~ z"
model <- paste(base, "
         both := a*s
         chain := 2*both
         meas := a*b
         struc := s^2
         struc1 := struc + 1")
def_names <- c("both", "chain", "meas", "struc", "struc1")
value_of <- function(x) {
  x <- x[c("a", "b", "s")]
  c(x[[1]] * x[[3]], 2 * x[[1]] * x[[3]], x[[1]] * x[[2]], x[[3]]^2,
    x[[3]]^2 + 1)
}

## defined parameters: the values of the final estimates ---------------------

for (method in c("local", "global")) {
  fit <- quiet_sam(model, Data, sam.method = method, se = "twostep")
  pt <- parTable(fit)
  near(pt$est[match(def_names, pt$lhs)], value_of(coef(fit)), 1e-08)
  # shown by default if they are (also) about the structural part
  pe <- parameterEstimates(fit)
  stopifnot(identical(pe$lhs[pe$op == ":="], setdiff(def_names, "meas")))
}

# in groups
two_groups <- "f =~ x1 + c(a1, a2)*x2 + x3
               g =~ x4 + x5 + x6
               g ~ c(s1, s2)*f
               d := a1*s1 - a2*s2"
fit <- quiet_sam(two_groups, Data, group = "grp")
x <- coef(fit)
pt <- parTable(fit)
near(pt$est[pt$op == ":="], x["a1"] * x["s1"] - x["a2"] * x["s2"], 1e-08)

# only about one measurement block (local standard errors: an error)
fit <- quiet_sam("f =~ x1 + a*x2 + b*x3
                  g =~ x4 + x5 + x6
                  g ~ f
                  ab := a*b", Data, se = "local")
pt <- parTable(fit)
near(pt$est[pt$op == ":="], coef(fit)[["a"]] * coef(fit)[["b"]], 1e-08)

## the covariance matrix of all the estimates --------------------------------

# compared with the jackknife
par_names <- c("a", "f=~x3", "b", "g=~x6", "s", "g~z", "f~z")
step <- c(1, 1, 2, 2, 0, 0, 0)
between <- outer(step, step, "<")
for (method in c("local", "global")) {
  jack <- t(vapply(seq_len(n), function(i) {
    coef(quiet_sam(base, Data[-i, ], sam.method = method,
                   se = "none"))[par_names]
  }, numeric(length(par_names))))
  for (se in c(if (method == "local") "local", "twostep.robust",
               "twostep.huber.white")) {
    fit <- quiet_sam(model, Data, sam.method = method, se = se)
    vcov_1 <- unclass(vcov(fit))[par_names, par_names]
    near(cov2cor(vcov_1)[between], cor(jack)[between], 0.15)
    # the defined parameter: the delta method
    jack_se <- sd(jack[, "a"] * jack[, "s"]) * (n - 1) / sqrt(n)
    pt <- parTable(fit)
    near(pt$se[pt$lhs == "both"] / jack_se, 1, 0.12)
  }
  # the classic correction: positive definite
  fit <- quiet_sam(model, Data, sam.method = method, se = "twostep")
  vcov_1 <- unclass(vcov(fit))
  stopifnot(min(eigen(cov2cor(vcov_1), symmetric = TRUE)$values) > 0)
  stopifnot(vcov_1["a", "s"] != 0)
}

# step 1 is treated as known
fit <- quiet_sam(base, Data, se = "standard")
stopifnot(vcov(fit)["a", "s"] == 0)

## constraints on parameters of both parts -----------------------------------

for (method in c("local", "global")) {
  for (con in c("a == s", "a*s == 0.1", "s > a", "both := a*s \n both == 0.1")) {
    msg <- message_of(quiet_sam(paste(base, "\n", con), Data,
                                sam.method = method))
    stopifnot(grepl("parameters of both parts are not available", msg))
  }
  msg <- message_of(quiet_sam(sub("s*f", "a*f", base, fixed = TRUE), Data,
                              sam.method = method))
  stopifnot(grepl("parameters of both parts are not available", msg))
  # no problem: an inequality constraint that is satisfied, and constraints on
  # the parameters of one part
  stopifnot(message_of(quiet_sam(paste(base, "\n s < 2*a"), Data,
                                 sam.method = method)) == "")
  fit <- quiet_sam(paste(base, "\n a == b \n s == 0.5"), Data,
                   sam.method = method)
  near(coef(fit)[c("a", "s")], c(coef(fit)[["b"]], 0.5), 1e-05)
}
