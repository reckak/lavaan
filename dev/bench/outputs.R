# What is compared: the results of one fitted model as a list of named numeric
# vectors. An output that stops is stored as the text of the error.

flatten <- function(x, prefix = "") {
  if (!length(x)) return(NULL)
  if (is.list(x) && !is.data.frame(x)) {
    name <- if (is.null(names(x))) seq_along(x) else names(x)
    return(unlist(unname(Map(flatten, x, paste0(prefix, name, "/")))))
  }
  if (is.data.frame(x)) x <- as.matrix(x[vapply(x, is.numeric, NA)])
  x <- unclass(x)
  if (!length(x) || !is.numeric(x) && !is.logical(x)) return(NULL)
  if (is.matrix(x)) {
    row <- if (is.null(rownames(x))) seq_len(nrow(x)) else rownames(x)
    col <- if (is.null(colnames(x))) seq_len(ncol(x)) else colnames(x)
    if (isSymmetric(x)) { # the order of the two names does not matter
      a <- outer(row, col, function(i, j) paste(pmin(i, j), pmax(i, j)))
      keep <- upper.tri(x, TRUE)
      return(stats::setNames(as.numeric(x[keep]), paste0(prefix, a[keep])))
    }
    name <- as.vector(outer(row, col, paste))
  } else {
    name <- if (is.null(names(x))) seq_along(x) else names(x)
  }
  stats::setNames(as.numeric(x), paste0(prefix, name))
}

short <- function(message) substr(gsub("\\s+", " ", message), 1, 160)

# the value of an expression, or its error; the warnings go to 'log'
attempt <- function(expr, log = NULL) {
  tryCatch(withCallingHandlers(expr, warning = function(w) {
    if (!is.null(log)) log$warnings <- c(log$warnings,
                                         short(conditionMessage(w)))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage")),
  error = function(e) structure(short(conditionMessage(e)), class = "failed"))
}

parameter_names <- function(p) {
  if (!nrow(p)) return(character(0))
  # with "group: b" in the syntax, the column contains labels
  group <- if (is.null(p$group)) 1 else match(p$group, unique(p$group))
  level <- if (is.null(p$level)) 1 else p$level
  rhs <- p$rhs
  lhs <- p$lhs
  swap <- p$op == "~~" & lhs > rhs
  lhs[swap] <- p$rhs[swap]
  rhs[swap] <- p$lhs[swap]
  make.unique(paste0(lhs, p$op, rhs, "/", group, "/", level))
}

# what = "all", or "estimates" for large models
model_outputs <- function(fit, what = "all") {
  out <- list()
  add <- function(name, expr) {
    value <- attempt(expr)
    out[[name]] <<- if (inherits(value, "failed")) {
      structure(unclass(value), error = TRUE)
    } else {
      flatten(value)
    }
  }
  p <- parTable(fit)
  id <- parameter_names(p)
  add("converged", c(converged = lavInspect(fit, "converged") + 0))
  add("est", stats::setNames(p$est, id))
  if (!is.null(p$se)) add("se", stats::setNames(p$se, id))
  add("tests", lapply(lavInspect(fit, "test"), function(t) {
    unlist(t[c("stat", "df", "pvalue", "scaling.factor")])
  }))
  add("fit measures", fitMeasures(fit))
  add("implied", lavInspect(fit, "implied"))
  if (what == "estimates") return(out)

  std <- attempt(standardizedSolution(fit))
  if (is.data.frame(std)) {
    std_id <- parameter_names(std)
    add("standardized", stats::setNames(std$est.std, std_id))
    add("standardized se", stats::setNames(std$se, std_id))
  } else {
    add("standardized", stop(std))
  }
  for (type in c("raw", "cor.bollen")) {
    add(paste("residuals", type), {
      r <- lavResiduals(fit, type = type)
      r[setdiff(names(r), "type")]
    })
  }
  mi <- attempt(modindices(fit))
  if (is.data.frame(mi)) {
    add("modification indices", stats::setNames(mi$mi, parameter_names(mi)))
    add("expected change", stats::setNames(mi$epc, parameter_names(mi)))
  } else {
    add("modification indices", stop(mi))
  }
  levels <- lavInspect(fit, "nlevels")
  for (w in c("sampstat", "h1", "cov.lv", "mean.lv", "cov.ov", "cov.all",
              "rsquare", "th", "information", "information.expected",
              "information.first.order", "h1.information", "gamma", "wls.obs",
              "wls.v", "patterns", "coverage", if (levels > 1) "icc", "data")) {
    # the data themselves are large: means are enough to see a wrong column
    add(paste("inspect", w), {
      value <- lavInspect(fit, w)
      if (w == "data") {
        if (is.list(value)) lapply(value, colMeans, na.rm = TRUE) else
          colMeans(value, na.rm = TRUE)
      } else if (w == "patterns") {
        if (is.list(value)) lapply(value, colSums) else colSums(value)
      } else {
        value
      }
    })
  }
  for (level in seq_len(levels)) {
    lab <- if (levels > 1) paste(" level", level) else ""
    for (method in c("EBM", "ML")) {
      s <- attempt(lavPredict(fit, method = method, se = "standard",
                              level = level))
      if (inherits(s, "failed")) {
        add(paste0("scores ", method, lab), stop(s))
      } else {
        add(paste0("scores ", method, lab), s)
        add(paste0("scores se ", method, lab), attr(s, "se"))
      }
    }
    for (type in c("yhat", "resid")) {
      add(paste0("predicted ", type, lab),
          lavPredict(fit, type = type, level = level))
    }
    add(paste0("scores transformed", lab),
        lavPredict(fit, transform = TRUE, level = level))
    add(paste0("reliability", lab),
        attr(lavPredict(fit, rel = TRUE, level = level), "rel"))
    for (type in c("lv", "resid")) {
      add(paste0("distances ", type, lab), {
        set.seed(1)
        attr(lavPredict(fit, type = type, mdist = TRUE, level = level),
             "mdist")
      })
    }
  }
  out
}

fit_model <- function(case, log = NULL) {
  d <- bench_data(case$data)
  args <- c(list(model = case$model), case$options)
  if (identical(args$from, "moments")) {
    args$from <- NULL
    v <- intersect(names(d), all.vars(parse(text = gsub("=~", "~",
                                                        case$model))))
    parts <- if (is.null(args$group)) list(d[v]) else
      split(d[v], d[[args$group]])
    args$group <- NULL
    moments <- list(cov = lapply(parts, stats::cov),
                    mean = lapply(parts, colMeans), n = lapply(parts, nrow))
    if (length(parts) == 1) moments <- lapply(moments, `[[`, 1)
    args <- c(args, list(sample.cov = moments$cov, sample.mean = moments$mean,
                         sample.nobs = moments$n))
  } else {
    args$data <- d
  }
  if (!is.null(case$options$bootstrap)) set.seed(1)
  attempt(do.call(case$fun, args), log)
}

# the results of one case: outputs, warnings and time
run_fit_case <- function(case) {
  log <- new.env()
  log$warnings <- character(0)
  start <- proc.time()[["elapsed"]]
  fit <- fit_model(case, log)
  seconds <- proc.time()[["elapsed"]] - start
  if (inherits(fit, "failed")) {
    out <- list(fit = structure(unclass(fit), error = TRUE))
  } else {
    out <- model_outputs(fit)
  }
  list(outputs = out, warnings = unique(log$warnings), seconds = seconds)
}
