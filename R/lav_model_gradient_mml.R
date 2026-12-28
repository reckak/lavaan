# the gradient of the objective function for estimator = "MML" (minus the
# total marginal loglikelihood) for a single group, with respect to the free
# parameters; NA if the parameter values are not admissible
lav_model_grad_mml <- function(lavmodel = NULL, glist = NULL, group = 1L,
                               lavdata = NULL, lavcache = NULL,
                               ceq_simple = FALSE) {
  loglik <- lav_model_mml_loglik(
    lavmodel = lavmodel, glist = glist, group = group, lavdata = lavdata,
    lavcache = lavcache, grad = TRUE
  )
  d_mlist <- attr(loglik, "gradient")

  dx <- -1 * lav_mml_free_gradient(
    lavmodel = lavmodel, glist = glist, group = group, d_mlist = d_mlist
  )
  if (is.null(d_mlist)) {
    dx[] <- as.numeric(NA)
  }

  if (lavmodel@ceq.simple.only && ceq_simple) {
    dx <- drop(crossprod(lavmodel@ceq.simple.K, dx))
  }

  dx
}
