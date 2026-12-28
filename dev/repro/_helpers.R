# Helpers for the scripts in dev/repro.
#
# A script is plain lavaan code. Its last expression must be TRUE if the bug
# shows, and FALSE if it does not. The helpers print what they compare, so
# that the output of a run explains the result.

quiet <- function(expr) suppressWarnings(expr)

# TRUE if two results are not the same (NA, NaN and Inf count as values)
differs <- function(got, want, tol = 1e-4, label = "") {
  if (anyNA(names(got)) || anyNA(names(want))) {
    stop("an element with this name does not exist")
  }
  got <- as.numeric(unlist(got))
  want <- as.numeric(unlist(want))
  show <- function(x) {
    paste(c(signif(utils::head(x, 6), 5), if (length(x) > 6) "..."),
          collapse = " ")
  }
  cat(label, "got:", show(got), "| expected:", show(want), "\n")
  if (length(got) != length(want)) {
    cat("  lengths differ:", length(got), length(want), "\n")
    return(TRUE)
  }
  same <- (is.na(got) & is.na(want)) | (!is.na(got) & !is.na(want) &
    (got == want | (is.finite(got) & is.finite(want) &
                      abs(got - want) <= tol)))
  any(!same)
}

# TRUE if the expression stops with an error (whose message matches a pattern)
fails <- function(expr, pattern = "") {
  msg <- tryCatch({
    suppressWarnings(force(expr))
    NULL
  }, error = function(e) gsub("\\s+", " ", conditionMessage(e)))
  if (is.null(msg)) {
    cat("no error\n")
    return(FALSE)
  }
  cat("error:", substr(msg, 1, 200), "\n")
  grepl(pattern, msg)
}

# TRUE if the expression gives a warning (whose message matches a pattern)
warns <- function(expr, pattern = "") {
  found <- character(0)
  withCallingHandlers(force(expr), warning = function(w) {
    found <<- c(found, gsub("\\s+", " ", conditionMessage(w)))
    invokeRestart("muffleWarning")
  })
  cat("warnings:", if (length(found)) substr(found, 1, 200) else "none", "\n")
  any(grepl(pattern, found))
}
