# two-level models with ordered items: means that are implied by the structural
# part (a covariate with a mean; the mean of a between factor)

library(lavaan)

near <- function(x, y, tol) stopifnot(length(x) == length(y), !anyNA(c(x, y)),
                                      max(abs(x - y)) < tol)
fit_2l <- function(model, data, ...) {
  suppressWarnings(sem(model, data = data, cluster = "cluster",
                       ordered = c("o1", "o2"), estimator = "WLSMV", ...))
}

# simulated data: thresholds 0.5 (o1) and 0 (o2), intercept 1 (y3)
set.seed(1234)
n_cl <- 160
size <- 12
cluster <- rep(seq_len(n_cl), each = size)
g <- as.integer(cluster > n_cl / 2)
x <- rnorm(n_cl * size)
fw <- 0.5 * x + rnorm(n_cl * size, sd = 0.8)
fb <- (rnorm(n_cl, sd = 0.6))[cluster] + 0.7 * g
item <- function(lambda) {
  lambda * (fw + fb) + rnorm(n_cl, sd = 0.3)[cluster] + rnorm(n_cl * size)
}
Data <- data.frame(
  cluster, g, x, x_3 = x + 3,
  o1 = as.integer(item(1) > 0.5),
  o2 = as.integer(item(0.8) > 0),
  y3 = 1 + item(0.9)
)

## the origin of a covariate -------------------------------------------------

# only the thresholds and the intercepts depend on it: by the slope times the
# loading times the shift
model <- "level: 1
            fw =~ o1 + o2 + y3
            fw ~ %s
          level: 2
            fb =~ o1 + o2 + y3"
one <- Data[Data$g == 0, ]
fit <- lapply(c("x", "x_3"), function(cov) {
  fit_2l(sprintf(model, cov), one, conditional.x = FALSE, fixed.x = FALSE)
})
pt <- lapply(fit, parTable)
near(fitMeasures(fit[[1]], "chisq"), fitMeasures(fit[[2]], "chisq"), 1e-02)
same <- pt[[1]]$op %in% c("=~", "~", "~~") & pt[[1]]$free > 0
near(pt[[1]]$est[same], pt[[2]]$est[same], 1e-02)
near(pt[[1]]$se[same], pt[[2]]$se[same], 1e-02)
load <- pt[[1]]$est[pt[[1]]$lhs == "fw" & pt[[1]]$op == "=~"]
slope <- pt[[1]]$est[pt[[1]]$op == "~"]
for (i in 1:2) {
  th <- vapply(pt, function(p) {
    p$est[p$lhs == c("o1", "o2")[i] & p$op == "|" & p$free > 0]
  }, numeric(1))
  near(diff(th), 3 * slope * load[i], 2e-02)
}
int <- vapply(pt, function(p) {
  p$est[p$lhs == "y3" & p$op == "~1" & p$free > 0]
}, numeric(1))
near(diff(int), -3 * slope * load[3], 2e-02)

# the thresholds are free: the implied proportions are the observed ones
for (f in fit) {
  total <- function(what, el) {
    out <- lavInspect(f, what)
    out[[1]][[el]] + out[[2]][[el]][names(out[[1]][[el]])]
  }
  near(total("implied", "th"), total("sampstat", "th"), 1e-02)
}

## the mean of a between factor in the second group --------------------------

part <- "level: 1
           fw =~ o1 + a*o2 + b*y3
         level: 2
           fb =~ o1 + a*o2 + b*y3
           o1 | t1*t1
           o2 | t2*t1
           y3 ~ n*1
           fb ~ "
fit <- fit_2l(paste("group: 0\n", part, "0*1\n group: 1\n", part, "NA*1"),
              Data, group = "g")
stopifnot(lavInspect(fit, "converged"))
pt <- parTable(fit)
mean_fb <- pt[pt$lhs == "fb" & pt$op == "~1" & pt$free > 0, ]
stopifnot(nrow(mean_fb) == 1L, mean_fb$se < 0.2)
stopifnot(abs(mean_fb$est - 0.7) < 2.5 * mean_fb$se)
near(pt$est[pt$label %in% c("t1", "t2", "n") & pt$free > 0][1:3],
     c(0.5, 0, 1), 0.3)
