# Runs the test series for one version of lavaan, and stores the results.
#
#   Rscript dev/bench/run.R --version=worktree --set=quick
#   Rscript dev/bench/run.R --version=original --set=full
#
# --version  "original", "master", "worktree", or any commit
#            (see dev/scripts/libs.R)
# --lib      instead of --version: a library where lavaan is installed
# --set      "quick" (the default; about 2 minutes) or "full"
# --jobs     number of processes (default 3, not more than 3)
# --only     a regular expression: only the cases with these names
# --again    compute the cases again, also if there are stored results
#
# The results are stored next to the library, one file for each case. A case
# is computed only if there is no result for the same version and the same
# definition of the case, so an interrupted run can be repeated. At the end,
# the broken rules are listed; compare.R compares two versions.

if (!exists("dev_root")) {
  source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(),
                                                    value = TRUE)[1])),
                   "../scripts/common.R"))
}
source(file.path(dev_root(), "dev/scripts/libs.R"))

bench_files <- c("data.R", "cases.R", "outputs.R", "reference.R", "scores.R",
                 "rules.R")
for (f in bench_files) source(file.path(dev_root(), "dev/bench", f))

# the examples of the known bugs are a part of the full set
example_cases <- function() {
  files <- list.files(file.path(dev_root(), "dev/repro"), "^[LNE][0-9]+\\.R$",
                      full.names = TRUE)
  id <- paste0("example.", sub("\\.R$", "", basename(files)))
  stats::setNames(Map(function(id, file) {
    list(id = id, type = "example", quick = FALSE,
         code = paste(readLines(file), collapse = "\n"))
  }, id, files), id)
}

run_example_case <- function(case) {
  start <- proc.time()[["elapsed"]]
  env <- new.env(parent = globalenv())
  sys.source(file.path(bench_root, "dev/repro/_helpers.R"), envir = env)
  value <- NULL
  utils::capture.output(value <- attempt(eval(parse(text = case$code), env)))
  out <- if (inherits(value, "failed")) {
    list(example = structure(unclass(value), error = TRUE))
  } else {
    list(`rule: the bug does not show` =
           c(difference = as.numeric(!identical(value, FALSE)),
             tolerance = 0.5))
  }
  list(outputs = out, warnings = character(0),
       seconds = proc.time()[["elapsed"]] - start)
}

bench_cases <- function(set = "full") {
  out <- c(fit_cases(), rule_cases(), score_cases(), example_cases())
  if (anyDuplicated(names(out))) stop("two cases have the same name")
  if (set == "quick") Filter(function(x) x$quick, out) else out
}

# a result is valid for one definition of a case, and for the code that
# computes the outputs of its type
case_key <- function(case) {
  if (is.null(the_code <- code_cache[[case$type]])) {
    files <- switch(case$type, fit = c("data.R", "outputs.R"),
                    rule = c("data.R", "outputs.R", "rules.R"),
                    scores = c("outputs.R", "reference.R", "scores.R"),
                    example = "../repro/_helpers.R")
    the_code <- unlist(lapply(file.path(dev_root(), "dev/bench", files),
                              readLines))
    code_cache[[case$type]] <- the_code
  }
  case$quick <- NULL
  file <- tempfile()
  on.exit(unlink(file))
  writeLines(c(the_code, deparse(case)), file)
  substr(unname(tools::md5sum(file)), 1, 12)
}
code_cache <- new.env()

result_dir <- function(lib) file.path(lib, "bench")
result_file <- function(dir, case, key) {
  file.path(dir, paste0(gsub("[^A-Za-z0-9_.-]", "_", case$id), "-", key,
                        ".rds"))
}

run_case <- function(case, file) {
  setTimeLimit(elapsed = 300, transient = TRUE)
  on.exit(setTimeLimit(elapsed = Inf))
  result <- tryCatch(
    switch(case$type, fit = run_fit_case(case), rule = run_rule_case(case),
           scores = run_score_case(case), example = run_example_case(case)),
    error = function(e) {
      list(outputs = list(case = structure(short(conditionMessage(e)),
                                           error = TRUE)),
           warnings = character(0), seconds = NA)
    })
  setTimeLimit(elapsed = Inf)
  temporary <- paste0(file, ".part")
  saveRDS(result, temporary)
  file.rename(temporary, file)
  result$seconds
}

# the stored results of the cases (NULL if there is none)
read_results <- function(lib, cases) {
  dir <- result_dir(lib)
  lapply(cases, function(case) {
    file <- result_file(dir, case, case_key(case))
    if (file.exists(file)) readRDS(file)
  })
}

# the rules that a version breaks: names "case / rule"
broken_rules <- function(results) {
  out <- lapply(names(results), function(id) {
    r <- results[[id]]$outputs
    r <- r[grepl("^(rule|example$)", names(r))]
    bad <- vapply(r, function(x) {
      is.character(x) || !is.finite(x[["difference"]]) ||
        x[["difference"]] > x[["tolerance"]]
    }, NA)
    value <- vapply(r[bad], function(x) {
      if (is.character(x)) unclass(x)[1] else
        format(x[["difference"]], digits = 3)
    }, "")
    if (any(bad)) {
      data.frame(case = id, rule = sub("^rule: ", "", names(r)[bad]),
                 value = unname(value))
    }
  })
  do.call(rbind, out)
}

# the examples of known bugs on one line, the others in a table
show_rules <- function(bad) {
  example <- startsWith(as.character(bad$case), "example.")
  if (any(example)) {
    cat(strwrap(paste("bugs that show:", paste(sub("example.", "",
                                                    bad$case[example]),
                                               collapse = " ")),
                exdent = 2), sep = "\n")
  }
  if (any(!example)) print(bad[!example, ], row.names = FALSE, right = FALSE)
}

main <- function(args) {
  set <- match.arg(dev_arg("set", "quick", args), c("quick", "full"))
  lib <- dev_arg("lib", args = args)
  version <- dev_arg("version", args = args)
  if (is.null(lib)) {
    if (is.null(version)) stop("--version= is missing")
    lib <- version_lib(version)
  }
  lib <- normalizePath(lib, "/")
  dir <- result_dir(lib)
  dir.create(dir, showWarnings = FALSE)
  cases <- bench_cases(set)
  only <- dev_arg("only", args = args)
  if (!is.null(only)) cases <- cases[grepl(only, names(cases))]
  files <- vapply(cases, function(x) result_file(dir, x, case_key(x)), "")
  todo <- "--again" %in% args | !file.exists(files)
  cat(length(cases), "cases,", sum(todo), "to compute\n")
  start <- proc.time()[["elapsed"]]
  if (any(todo)) {
    # long cases first; a guess from the type and the results of any version
    guess <- vapply(cases[todo], function(x) {
      if (startsWith(x$id, "two") || grepl("two|boot", x$id)) 3 else
        if (x$type == "fit" && !is.null(x$options$ordered)) 2 else
          if (x$type == "rule") 1.5 else 1
    }, 0)
    order <- which(todo)[order(-guess)]
    jobs <- max(1L, min(3L, as.integer(dev_arg("jobs", "3", args)),
                        length(order)))
    cl <- parallel::makePSOCKcluster(jobs)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterCall(cl, function(lib, root, files) {
      Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")),
                                collapse = .Platform$path.sep))
      suppressMessages(library(lavaan, lib.loc = lib))
      assign("bench_root", root, globalenv())
      for (f in files) source(file.path(root, "dev/bench", f))
      NULL
    }, lib, dev_root(), bench_files)
    parallel::clusterExport(cl, c("run_case", "run_example_case"),
                            environment(run_case))
    parallel::clusterMap(cl, run_case, cases[order], files[order],
                         .scheduling = "dynamic")
  }
  results <- read_results(lib, cases)
  cat("time:", round(proc.time()[["elapsed"]] - start), "seconds\n")
  bad <- broken_rules(results)
  cat(NROW(bad), "broken rules\n")
  show_rules(bad)
  invisible(results)
}

if (!interactive() && any(grepl("bench/run\\.R$", commandArgs()))) {
  main(commandArgs(trailingOnly = TRUE))
}
