# Compares the stored results of two versions (see run.R).
#
#   Rscript dev/bench/compare.R worktree master
#   Rscript dev/bench/compare.R official master --set=full
#
# --set      "quick" or "full"; default: all the cases with two results
# --only     a regular expression: only the cases with these names
# --details  print the largest difference of every output of every case
#
# A version is a name as in dev/scripts/libs.R, or the folder of a library.
# The first version is the one that is tested. Differences that known.csv
# explains are only counted. The exit status is 1 if there are others.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(),
                                                  value = TRUE)[1])),
                 "../scripts/common.R"))
source(file.path(dev_root(), "dev/bench/run.R"))

# the largest difference that is not reported, relative to the largest of 1
# and the two values; the first pattern that fits decides
tolerances <- c(
  "^(se|vcov|tests|fit measures|modification|expected|distances)" = 1e-3,
  "^scores se" = 1e-3,
  "." = 1e-4
)
tolerance_of <- function(output) {
  tolerances[[which(vapply(names(tolerances), grepl, NA, output))[1]]]
}

# rounding errors decide whether a matrix is stored as symmetric (one triangle)
one_triangle <- function(x) {
  name <- names(x)
  prefix <- sub("[^/]*$", "", name)
  pair <- strsplit(substring(name, nchar(prefix) + 1), " ", fixed = TRUE)
  names(x) <- paste0(prefix, vapply(pair, function(p) {
    paste(sort(p), collapse = " ")
  }, ""))
  x[!duplicated(names(x))]
}

# residuals that are zero by definition have no useful z-value
without_zeros <- function(x) {
  z <- grepl("\\.z/", names(x))
  residual <- x[sub("\\.z/", "/", names(x))]
  x[!(z & !is.na(residual) & abs(residual) < 1e-8)]
}

# what differs between two values of one output (NULL: nothing)
difference <- function(a, b, tolerance) {
  is_error <- function(x) isTRUE(attr(x, "error"))
  # equal labels occur more than once in an information matrix
  if (!is_error(a) && !is_error(b) && length(a) && length(b) &&
        !setequal(names(a), names(b))) {
    a <- one_triangle(a)
    b <- one_triangle(b)
  }
  if (length(names(a))) names(a) <- make.unique(names(a))
  if (length(names(b))) names(b) <- make.unique(names(b))
  if (is_error(a) || is_error(b)) {
    if (is_error(a) && is_error(b)) {
      if (a == b) NULL else c("other error", paste(a, "|", b))
    } else if (is_error(a)) {
      c("new error", a)
    } else {
      c("no error any more", b)
    }
  } else if (!setequal(names(a), names(b))) {
    only <- function(x, y) {
      x <- setdiff(names(x), names(y))
      paste(length(x), if (length(x)) paste0("(", x[1], ")"))
    }
    c("other names", paste("only new:", only(a, b), "only old:", only(b, a)))
  } else if (length(a)) {
    b <- b[names(a)]
    if (any(is.na(a) != is.na(b))) {
      return(c("missing values", paste(sum(is.na(a)), "|", sum(is.na(b)))))
    }
    d <- abs(a - b) / pmax(1, abs(a), abs(b))
    d[is.na(a) | a == b] <- 0
    d[is.nan(d)] <- Inf
    if (max(d) > tolerance) {
      i <- which.max(d)
      c("other values", paste0(format(max(d), digits = 2), " (", names(a)[i],
                               ": ", format(a[[i]], digits = 5), " | ",
                               format(b[[i]], digits = 5), "), ",
                               sum(d > tolerance), " of ", length(d)))
    }
  }
}

compare_case <- function(id, a, b) {
  outputs <- union(names(a$outputs), names(b$outputs))
  outputs <- outputs[!grepl("^rule", outputs)]
  rows <- lapply(outputs, function(o) {
    if (!o %in% names(a$outputs)) return(c(o, "not computed", ""))
    if (!o %in% names(b$outputs)) return(c(o, "computed only now", ""))
    x <- list(a$outputs[[o]], b$outputs[[o]])
    if (startsWith(o, "residuals") && is.numeric(x[[1]]) && is.numeric(x[[2]])) {
      x <- lapply(lapply(x, one_triangle), without_zeros)
    }
    d <- difference(x[[1]], x[[2]], tolerance_of(o))
    if (!is.null(d)) c(o, d)
  })
  if (!setequal(a$warnings, b$warnings)) {
    new <- setdiff(a$warnings, b$warnings)
    old <- setdiff(b$warnings, a$warnings)
    rows <- c(rows, list(c("warnings", "other warnings",
                           paste("only new:", paste(new, collapse = "; "),
                                 "only old:", paste(old, collapse = "; ")))))
  }
  rows <- do.call(rbind, rows)
  if (!is.null(rows)) {
    data.frame(case = id, output = rows[, 1], what = rows[, 2],
               detail = rows[, 3])
  }
}

# known.csv: pattern of the case, pattern of the output (or rule), the versions
# in which it shows ("official", "master" or "both"), and the findings
explained <- function(x, version, known) {
  known <- known[known$version %in% c("both", version), ]
  vapply(seq_len(NROW(x)), function(i) {
    hit <- vapply(seq_len(nrow(known)), function(k) {
      grepl(known$case[k], x$case[i]) && grepl(known$output[k], x$output[i])
    }, NA)
    paste(unique(known$findings[hit]), collapse = " ")
  }, "")
}

show <- function(x) {
  for (id in unique(x$case)) {
    cat("  ", id, "\n", sep = "")
    y <- x[x$case == id, ]
    cat(paste0("      ", y$output, ": ", y$what, " ", y$detail, "\n"),
        sep = "")
  }
}

compare <- function(args) {
  versions <- grep("^--", args, value = TRUE, invert = TRUE)
  if (length(versions) != 2) stop("give the names of two versions")
  set <- dev_arg("set", "full", args)
  only <- dev_arg("only", ".", args)
  cases <- bench_cases(set)
  cases <- cases[grepl(only, names(cases))]
  results <- lapply(versions, function(v) {
    read_results(if (dir.exists(v)) v else version_lib(v), cases)
  })
  both <- !vapply(results[[1]], is.null, NA) &
    !vapply(results[[2]], is.null, NA)
  a <- results[[1]][both]
  b <- results[[2]][both]
  cat(sum(both), "of", length(cases), "cases have results of both versions\n")
  if (!any(both)) stop("run dev/bench/run.R first")

  known <- utils::read.csv(file.path(dev_root(), "dev/bench/known.csv"))
  found <- do.call(rbind, Map(compare_case, names(a), a, b))
  status <- 0
  if (is.null(found)) {
    cat("no differences\n")
  } else {
    found$known <- explained(found, versions[1], known)
    if (versions[2] != "master") found$known <- ""
    if ("--details" %in% args) {
      show(found)
    } else {
      show(found[found$known == "", ])
    }
    cat(nrow(found), "outputs of", length(unique(found$case)),
        "cases are different;", sum(found$known == ""), "of them (",
        length(unique(found$case[found$known == ""])),
        "cases ) are not explained by known.csv\n")
    if (any(found$known == "")) status <- 1
  }

  bad <- lapply(list(a, b), broken_rules)
  key <- function(x) if (is.null(x)) character(0) else paste(x$case, x$rule)
  new <- !key(bad[[1]]) %in% key(bad[[2]])
  old <- !key(bad[[2]]) %in% key(bad[[1]])
  cat("\nbroken rules:", NROW(bad[[1]]), "|", NROW(bad[[2]]), "\n")
  if (any(new)) {
    cat("broken only by", versions[1], "\n")
    show_rules(bad[[1]][new, ])
    x <- data.frame(case = bad[[1]]$case, output = bad[[1]]$rule)[new, ]
    if (versions[2] == "master") {
      x <- x[explained(x, versions[1], known) == "" &
               !startsWith(x$case, "example."), ]
      cat(nrow(x), "of them are not explained by known.csv",
          paste(x$case, collapse = " "), "\n")
    }
    if (nrow(x)) status <- 1
  }
  if (any(old)) {
    cat("broken only by", versions[2], "\n")
    show_rules(bad[[2]][old, ])
  }

  seconds <- function(r) vapply(r, function(x) x$seconds, 0)
  time <- data.frame(type = vapply(cases[both], `[[`, "", "type"),
                     new = seconds(a), old = seconds(b))
  cat("\nseconds\n")
  total <- stats::aggregate(cbind(new, old) ~ type, time, sum)
  print(format(total, digits = 3), row.names = FALSE)
  # single times are not accurate: only large changes are listed
  slow <- which(time$new > 1.5 * time$old & time$new - time$old > 1)
  fast <- which(time$old > 1.5 * time$new & time$old - time$new > 1)
  line <- function(i) {
    paste0(names(a)[i], " (", round(time$new[i], 1), " | ",
           round(time$old[i], 1), ")", collapse = ", ")
  }
  if (length(slow)) cat("slower:", line(slow), "\n")
  if (length(fast)) cat("faster:", line(fast), "\n")
  status
}

status <- compare(commandArgs(trailingOnly = TRUE))
if (!interactive()) quit(status = status)
