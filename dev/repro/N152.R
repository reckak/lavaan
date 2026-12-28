# N152: the same seed does not give the same importance sampling points
# when the session and the worker use different random number generators.
set.seed(13)
d <- as.data.frame(replicate(3, sample(rep(1:5, 20))))
names(d) <- paste0("y", 1:3)
model <- c("f =~ 0.7*y1 + 0.7*y2 + 0.7*y3", "f ~~ 1*f",
           paste0(names(d), " | -1.5*t1 + -0.5*t2 + 0.5*t3 + 1.5*t4"))
fit <- cfa(model, d, ordered = TRUE, do.fit = FALSE)
y <- data.frame(y1 = 1:2, y2 = 1:2, y3 = 1:2)
scores <- function(mode, cl = NULL) {
  got <- lavPredict(fit, newdata = y, method = "EAP", se = "standard",
                    eap_args = list(max_grid = 1L, draws = 2000L),
                    parallel = mode, ncpus = 2L, cl = cl)
  c(got, attr(got, "se")[[1]])
}
compare_scores <- function() {
  old <- RNGkind()
  on.exit(do.call(RNGkind, as.list(old)))
  set.seed(42, kind = "L'Ecuyer-CMRG")
  cl <- parallel::makePSOCKcluster(1L)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterCall(cl, "RNGkind", "Mersenne-Twister")
  differs(scores("snow", cl), scores("no"), tol = 1e-8)
}
compare_scores()
