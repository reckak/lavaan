# tests for sam() with sampling weights and clusters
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
                   grp = rep(c("a", "b"), n / 2), id = rep(1:10, each = 40),
                   w = exp(0.7 * rnorm(n)), k = sample(1:3, n, TRUE))
y <- paste0("x", 1:6)
factors <- "f =~ x1 + x2 + x3 \n g =~ x4 + x5 + x6 \n"
simple <- paste(factors, "f ~ x \n g ~ f + x \n")
## sampling weights and clusters ---------------------------------------------

# frequency weights: the results are those of the replicated rows
# (continuous and ordered items)
ord <- Data
ord[y] <- lapply(Data[y], function(v) ordered(findInterval(v, c(-0.3, 1.8))))
stacked <- ord[rep(seq_len(n), Data$k), ]
stacked_num <- Data[rep(seq_len(n), Data$k), ]
cases <- list(list(data = Data, other = stacked_num),
              list(data = Data, other = stacked_num, conditional.x = TRUE),
              list(data = Data, other = stacked_num, group = "grp",
                   group.equal = "regressions"),
              list(data = ord, other = stacked))
for (args in cases) {
  for (method in c("local", "global")) {
    common <- c(list(model = simple, sam.method = method,
                     # (the default with sampling weights)
                     meanstructure = TRUE,
                     se = if (method == "local") "local" else "twostep.robust"),
                args[!names(args) %in% c("data", "other")])
    fit <- do.call(quiet_sam, c(common, list(
      data = args$data, sampling.weights = "k",
      sampling.weights.normalization = "none",
      sampling.weights.type = "frequency")))
    other <- do.call(quiet_sam, c(common, list(data = args$other)))
    near(coef(fit), coef(other), 1e-04)
    near(slopes(fit, "se"), slopes(other, "se"), 1e-05)
    near(sapply(fit@test, `[[`, "stat"), sapply(other@test, `[[`, "stat"),
         1e-03)
  }
}

# design weights: the sum of the squared influences of the clusters, as the
# derivatives of the estimates to the weights
influence_se <- function(data, weights, unit, ...) {
  estimate <- function(w) {
    data$w <- w
    slopes(quiet_sam(simple, data, sampling.weights = "w", se = "none",
                     sampling.weights.normalization = "none", ...))
  }
  units <- unique(unit)
  start <- estimate(weights)
  influence <- sapply(units, function(i) {
    (estimate(weights * (1 + 1e-03 * (unit == i))) - start) / 1e-03
  })
  sqrt(rowSums(influence^2) * length(units) / (length(units) - 1))
}
own <- influence_se(Data, Data$w, Data$id)
fit <- quiet_sam(simple, Data, sampling.weights = "w", cluster = "id")
near(slopes(fit, "se") / own, rep(1, 3), 1e-03)
fit <- quiet_sam(simple, Data, sampling.weights = "w", cluster = "id",
                 sam.method = "global")
near(slopes(fit, "se") / own, rep(1, 3), 0.05)
# clusters and missing values
# (every factor has at least one observed item)
miss <- Data
for (v in y[-c(1, 4)]) miss[sample(n, 40), v] <- NA
own <- influence_se(miss, rep(1, n), Data$id, missing = "ml")
fit <- quiet_sam(simple, miss, cluster = "id", missing = "ml")
near(slopes(fit, "se") / own, rep(1, 3), 0.05)
fit <- quiet_sam(simple, miss, cluster = "id", missing = "ml",
                 sam.method = "global")
near(slopes(fit, "se") / own, rep(1, 3), 0.05)
# without clusters: the influences of the cases (no correction n / (n - 1))
small <- Data[1:40, ]
own <- influence_se(small, small$w, 1:40)
for (norm in c("total", "none")) {
  fit <- quiet_sam(simple, small, sampling.weights = "w",
                   sampling.weights.normalization = norm)
  near(slopes(fit, "se") / own, rep(sqrt(39 / 40), 3), 1e-03)
}
# the scale of the weights has no effect, and the default is robust
other <- sem(simple, Data, sampling.weights = "w", group = "grp",
             estimator = "MLR")
for (method in c("local", "global")) {
  se <- sapply(c("total", if (method == "local") c("group", "none")),
               function(norm) {
    slopes(quiet_sam(simple, Data, sampling.weights = "w", group = "grp",
                     sampling.weights.normalization = norm,
                     sam.method = method), "se")
  })
  near(se / slopes(other, "se"), rep(1, length(se)), 0.1)
  near(se / se[, 1], rep(1, length(se)), 2e-03)
}
# sam() with a fitted object
fit <- quiet_sam(simple, Data, sampling.weights = "w", se = "none")
near(slopes(quiet_sam(fit, se = "twostep"), "se"),
     slopes(quiet_sam(simple, Data, sampling.weights = "w", se = "twostep"),
            "se"), 1e-03)

# not available: a warning or an error
for (se in c("naive", "standard", "local.nt")) {
  msg <- message_of(sam(simple, Data, sampling.weights = "w", se = se))
  stopifnot(grepl("not valid with sampling weights", msg))
}
msg <- message_of(sam(paste(factors, "m ~ f + g + f:g"), Data,
                      sampling.weights = "w"))
stopifnot(grepl("sampling weights are not supported", msg))
