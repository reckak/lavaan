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

  if (lavmodel@ceq.simple.only) {
    x_idx <- lavmodel@x.unco.idx
    dx <- numeric(lavmodel@nx.unco)
  } else {
    x_idx <- lavmodel@x.free.idx
    dx <- numeric(lavmodel@nx.free)
  }

  if (is.null(d_mlist)) {
    dx[] <- as.numeric(NA)
  }

  # sum over all elements with the same free parameter (this includes both
  # triangles of the symmetric matrices)
  for (mm in 1:lavmodel@nmat[group] + sum(lavmodel@nmat[seq_len(group - 1L)])) {
    d_mm <- d_mlist[[names(glist)[mm]]]
    m_idx <- lavmodel@m.free.idx[[mm]]
    if (is.null(d_mm) || length(m_idx) == 0L) next
    d_x <- tapply(d_mm[m_idx], x_idx[[mm]], sum)
    idx <- as.integer(names(d_x))
    dx[idx] <- dx[idx] - as.numeric(d_x)
  }

  if (lavmodel@ceq.simple.only && ceq_simple) {
    dx <- drop(crossprod(lavmodel@ceq.simple.K, dx))
  }

  dx
}
