# Runs the scripts in dev/repro for one version of lavaan, and says for each
# one whether the bug shows.
#
#   Rscript dev/scripts/run_repro.R --version=original [ID ...]
#
# --version  "original", "master", "worktree", or any commit (see libs.R)
# --lib      instead of --version: a library where lavaan is installed
# --store    store the results in dev/repro/status-<version>.csv
# --jobs     number of processes (default 3, not more than 3)
# --verbose  print what the scripts compare
#
# Without IDs, all scripts are run. A script that needs more than 60 seconds,
# or that stops, has the result "error".

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(),
                                                  value = TRUE)[1])),
                 "common.R"))
source(file.path(dev_root(), "dev/scripts/libs.R"))

run_one <- function(file, helpers) {
  env <- new.env(parent = globalenv())
  sys.source(helpers, envir = env)
  start <- proc.time()[["elapsed"]]
  value <- NULL
  output <- utils::capture.output({
    value <- tryCatch({
      setTimeLimit(elapsed = 60, transient = TRUE)
      suppressMessages(source(file, local = env)$value)
    }, error = function(e) paste("script error:", conditionMessage(e)))
    setTimeLimit(elapsed = Inf)
  })
  result <- if (isTRUE(value)) "present" else
    if (identical(value, FALSE)) "absent" else "error"
  if (result == "error" && is.character(value)) output <- c(output, value)
  output <- gsub("\\s+", " ", output)
  output <- trimws(output[nzchar(trimws(output))])
  data.frame(ID = sub("\\.R$", "", basename(file)), Result = result,
             Seconds = round(proc.time()[["elapsed"]] - start, 1),
             Detail = substr(paste(output, collapse = " / "), 1, 400))
}

main <- function(args) {
  dir <- dev_root()
  version <- dev_arg("version", args = args)
  lib <- dev_arg("lib", args = args)
  if (is.null(lib)) {
    if (is.null(version)) stop("--version= is missing")
    lib <- version_lib(version)
  }
  ids <- grep("^--", args, value = TRUE, invert = TRUE)
  files <- list.files(file.path(dir, "dev/repro"), "^[LNE][0-9]+\\.R$",
                      full.names = TRUE)
  id <- sub("\\.R$", "", basename(files))
  files <- files[order(substr(id, 1, 1), as.integer(substring(id, 2)))]
  if (length(ids)) {
    files <- files[sub("\\.R$", "", basename(files)) %in% ids]
  }
  helpers <- file.path(dir, "dev/repro/_helpers.R")
  jobs <- min(3L, as.integer(dev_arg("jobs", "3", args)), length(files))
  cl <- parallel::makePSOCKcluster(jobs)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, function(lib) {
    # scripts that start processes of their own must use the same version
    Sys.setenv(R_LIBS = paste(c(lib, Sys.getenv("R_LIBS")),
                              collapse = .Platform$path.sep))
    suppressMessages(library(lavaan, lib.loc = lib))
    NULL
  }, normalizePath(lib, winslash = "/"))
  out <- do.call(rbind, parallel::clusterApplyLB(cl, files, run_one, helpers))
  if ("--verbose" %in% args) {
    for (i in seq_len(nrow(out))) {
      cat(out$ID[i], " ", out$Result[i], " (", out$Seconds[i], " s)\n    ",
          out$Detail[i], "\n", sep = "")
    }
  } else {
    for (r in unique(out$Result)) {
      cat(r, ": ", paste(out$ID[out$Result == r], collapse = " "), "\n",
          sep = "")
    }
  }
  print(table(out$Result))
  if ("--store" %in% args) {
    if (length(ids) || is.null(version) || version == "worktree") {
      stop("only the results of all the scripts, for a commit, are stored")
    }
    commit <- dev_git("rev-parse", "--short=8", dev_ref(version))
    out$Seconds <- NULL
    out <- cbind(out, Commit = commit, Date = format(Sys.Date()))
    con <- file(file.path(dir, "dev/repro", paste0("status-", version, ".csv")),
                "wb")
    utils::write.csv(out, con, row.names = FALSE, fileEncoding = "UTF-8")
    close(con)
  }
}

if (!interactive()) main(commandArgs(trailingOnly = TRUE))
