# Simulated data for the test series. Every function returns the same data in
# every run and for every version of lavaan (no function of lavaan is used).

# One level: 400 cases, two groups, three correlated factors.
#   y1-y9    numeric items (y1-y3: f1, y4-y6: f2, y7-y9: f3), means not 0
#   u1-u9    the same items with 2 to 5 categories
#   x, z     covariates with nonzero means; x is related to f1, f2, y9
#   o1, o2   observed outcomes: o1 ~ f1 + x, o2 ~ o1
#   t1-t4    repeated measures (linear growth)
#   w        sampling weights, k: frequency weights (1 to 3)
#   id       50 clusters of different sizes, with an effect
#   g        group "b" or "a" ("b" is first), with other means and variances
data_one <- function(seed = 1, n = 400) {
  set.seed(seed)
  g <- rep(c("b", "a"), length.out = n)
  id <- sample(rep(seq_len(50), times = sample(4:12, 50, TRUE)))[seq_len(n)]
  id[is.na(id)] <- 1L
  effect <- rnorm(50, 0, 0.4)[id]
  x <- rnorm(n, 2)
  z <- 0.3 * x + rnorm(n, 5)
  f1 <- 0.4 * (x - 2) + effect + rnorm(n, 0.3 * (g == "a"),
                                       ifelse(g == "a", 1.2, 1))
  f2 <- 0.5 * f1 + 0.2 * (x - 2) + rnorm(n, 0, 0.8)
  f3 <- 0.3 * f1 + 0.4 * f2 + rnorm(n, 0, 0.8)
  loading <- c(1, 0.8, 0.7, 1, 0.9, 0.6, 1, 1.1, 0.8)
  y <- cbind(outer(f1, loading[1:3]), outer(f2, loading[4:6]),
             outer(f3, loading[7:9])) +
    matrix(rnorm(9 * n, 0, 0.7), n)
  y[, 9] <- y[, 9] + 0.3 * (x - 2)
  y[, 5] <- y[, 5] + 0.4 * (common <- rnorm(n))
  y[, 8] <- y[, 8] + 0.4 * common
  u <- y
  for (j in 1:9) {
    categories <- c(3, 4, 5, 2, 3, 4, 3, 5, 4)[j]
    u[, j] <- findInterval(y[, j], quantile(y[, j], seq_len(categories - 1) /
                                              categories)) + 1L
  }
  y <- sweep(y, 2, c(5, 0, -3, 10, 1, 2, 0, 4, 1), "+")
  colnames(y) <- paste0("y", 1:9)
  colnames(u) <- paste0("u", 1:9)
  o1 <- 1 + 0.6 * f1 + 0.3 * x + rnorm(n, 0, 0.8)
  o2 <- 2 + 0.5 * o1 + rnorm(n, 0, 0.8)
  growth <- cbind(1, 0:3) %*% rbind(2 + rnorm(n) + 0.3 * x,
                                    0.5 + rnorm(n, 0, 0.4))
  times <- t(growth) + matrix(rnorm(4 * n, 0, 0.6), n)
  colnames(times) <- paste0("t", 1:4)
  data.frame(y, u, x, z, o1, o2, times, w = exp(0.5 * rnorm(n)),
             k = 1L + rbinom(n, 2, 0.4), id, g)
}

# the same with missing values: at random in the items, some cases without any
# item, and some missing covariates (only used with missing = "ml.x")
data_one_missing <- function(seed = 1) {
  d <- data_one(seed)
  set.seed(seed + 100)
  for (v in c(paste0("y", 1:9), paste0("t", 1:4), "o1")) {
    d[[v]][runif(nrow(d)) < 0.12] <- NA
  }
  for (v in paste0("u", 1:9)) d[[v]][runif(nrow(d)) < 0.08] <- NA
  d[3, paste0("y", 1:9)] <- NA
  d[4, paste0("u", 1:9)] <- NA
  d
}

data_one_missing_x <- function(seed = 1) {
  d <- data_one_missing(seed)
  d$x[sample(nrow(d), 40)] <- NA
  d
}

# frequency weights as replicated rows
data_one_replicated <- function(seed = 1) {
  d <- data_one(seed)
  d[rep(seq_len(nrow(d)), d$k), ]
}

# very different units: y1 in millions, y2 in millionths
data_one_units <- function(seed = 1) {
  d <- data_one(seed)
  d$y1 <- 1e5 * d$y1
  d$y2 <- 1e-4 * d$y2
  d$x <- 100 * d$x
  d
}

# a small sample
data_small <- function(seed = 1) data_one(seed, n = 40)

# ordered items: a rare category, a category that is empty in one group, and
# items that are nearly the same
data_ordered_edge <- function(seed = 1) {
  d <- data_one(seed)
  d$u1 <- findInterval(d$y1, quantile(d$y1, c(0.01, 0.5, 0.99))) + 1L
  d$u2[d$g == "a" & d$u2 == 1] <- 2L
  d$u3 <- findInterval(d$y3, quantile(d$y3, c(0.1, 0.2, 0.9))) + 1L
  d
}

# nearly singular: y3 is y1 + y2 with a small error
data_singular <- function(seed = 1) {
  d <- data_one(seed)
  set.seed(seed + 200)
  d$y3 <- d$y1 + d$y2 + rnorm(nrow(d), 0, 0.02)
  d
}

# Two levels: 100 clusters of 2 to 12 cases, two groups of clusters.
#   y1-y4  items at both levels, v1-v4: ordered versions
#   x      covariate at both levels, z: within only, w, a: between only
#   c1, c2 between-level items (for a composite), o: outcome at both levels
data_two <- function(seed = 1, nj = 100) {
  set.seed(seed + 300)
  size <- sample(c(2, 3, 5, 8, 12), nj, TRUE)
  id <- rep(seq_len(nj), size)
  n <- length(id)
  w <- rnorm(nj, 3)
  a <- 0.3 * w + rnorm(nj, -1)
  xb <- 0.3 * w + rnorm(nj, 1)
  z <- rnorm(n, -2)
  x <- xb[id] + 0.4 * z + rnorm(n)
  fb <- 0.4 * w + 0.3 * xb + 0.2 * a + rnorm(nj, 0, 0.7)
  fw <- 0.4 * (x - xb[id]) + 0.3 * z + rnorm(n)
  loading <- c(1, 0.8, 0.9, 0.7)
  y <- sapply(1:4, function(j) {
    j + loading[j] * fw + (loading[5 - j] + 0.2) * fb[id] +
      rnorm(nj, 0, 0.4)[id] + rnorm(n, 0, 0.7)
  })
  v <- apply(y, 2, function(t) findInterval(t, quantile(t, c(0.3, 0.7))) + 1L)
  colnames(y) <- paste0("y", 1:4)
  colnames(v) <- paste0("v", 1:4)
  c1 <- 0.5 * w + rnorm(nj)
  c2 <- 0.3 * c1 + rnorm(nj)
  o <- 0.5 * fw + 0.4 * fb[id] + 0.3 * x + rnorm(nj, 0, 0.3)[id] + rnorm(n)
  data.frame(y, v, x, z, w = w[id], a = a[id], c1 = c1[id], c2 = c2[id], o, id,
             g = ifelse(id %% 2 == 1, "b", "a"))
}

data_two_missing <- function(seed = 1) {
  d <- data_two(seed)
  set.seed(seed + 400)
  for (v in paste0("y", 1:4)) d[[v]][runif(nrow(d)) < 0.1] <- NA
  d
}

# the between-level covariance matrix of the items is nearly singular: they have
# the same cluster effect
data_two_singular <- function(seed = 1) {
  set.seed(seed + 500)
  id <- rep(1:40, 5)
  u <- rnorm(40, 0, 0.7)
  f <- rnorm(200)
  g <- rnorm(200)
  y <- sapply(1:4, function(i) {
    u[id] + c(1, 0.8, 0.9, 0.7)[i] * f + (i < 3) * 0.5 * g + rnorm(200, 0, 0.8)
  })
  colnames(y) <- paste0("y", 1:4)
  data.frame(y, id)
}

bench_data <- local({
  store <- list()
  function(name, seed = 1) {
    key <- paste(name, seed)
    if (is.null(store[[key]])) {
      store[[key]] <<- get(paste0("data_", name))(seed)
    }
    store[[key]]
  }
})
