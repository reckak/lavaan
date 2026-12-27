# casewise residuals

lav_residuals_casewise <- function(object, labels = labels) {

  # check object
  object <- lav_object_check_version(object)

  # check if we have full data
  if (object@Data@data.type != "full") {
    lav_msg_stop(gettext("casewise residuals not available if sample statistics
                         were used for fitting the model"))
  }
  # check if we have categorical data
  if (object@Model@categorical) {
    lav_msg_stop(gettext(
      "casewise residuals not available if data is categorical"))
  }

  g_1 <- object@Data@ngroups

  # the same values as lavPredict(object, type = "resid"): if
  # conditional.x = TRUE, without the covariates (not for two-level models)
  out_1 <- lav_predict_yhat(object, resid_flag = TRUE)
  if (labels) {
    lavdata <- lav_predict_2l_uncond(
      lavmodel = object@Model, lavdata = object@Data,
      lavimplied = object@implied, lavpta = object@pta
    )$lavdata
    out_1 <- unname(lav_predict_yhat_label(
      out = out_1, lavdata = lavdata, lavpta = object@pta
    ))
  }
  # Note: if M has already class lavaan.matrix, print goes crazy
  # with Error: C stack usage is too close to the limit
  out_1 <- lapply(out_1, "class<-", c("lavaan.matrix", "matrix"))

  if (g_1 == 1) {
    out_1 <- out_1[[1]]
  } else {
    names(out_1) <- unlist(object@Data@group.label)
  }

  out_1
}
