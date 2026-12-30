# N158: sampling weights and clusters, complete data: the expected information is
# the default. With weights only, or clusters only, it is the observed one (as
# the manual says).

d <- HolzingerSwineford1939
set.seed(1)
d$w <- rexp(301) + 0.3
d$id <- rep(1:43, 7)
fit <- function(...) quiet(cfa("f =~ x1 + x2 + x3 + x4", d, ...))
fits <- list(weights = fit(sampling.weights = "w"),
             clusters = fit(cluster = "id"),
             both = fit(sampling.weights = "w", cluster = "id"))
information <- sapply(fits, function(x) lavInspect(x, "options")$information[1])
print(information)
print(sapply(fits, function(x) sqrt(vcov(x)["f=~x2", "f=~x2"])))
information[["both"]] != "observed"
