# Runs the files in tests/ for one version of lavaan, several at the same time.
#
#   Rscript dev/scripts/run_tests.R --version=worktree
#   Rscript dev/scripts/run_tests.R --version=master --only=sam
#
# --version  "official", "master", "worktree", or any commit
#            (see libs.R); the tests are always those of the working tree
# --lib      instead of --version: a library where lavaan is installed
# --jobs     number of processes (default 3, not more than 3)
# --only     a regular expression: only the files with these names
#
# "R CMD check" runs these files one after another. This script runs them in the
# same way (R CMD BATCH --vanilla, with the settings of --as-cran), each in an R
# process, a folder and with a port of its own. So
# "R CMD check --no-tests" and this script together check the same as
# "R CMD check". The exit status is 1 if a test fails.

if (!exists("dev_root")) {
  source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(),
                                                    value = TRUE)[1])),
                   "common.R"))
}
source(file.path(dev_root(), "dev/scripts/libs.R"))

# the settings of R CMD check --as-cran that change how R behaves in a test,
# and one thread for linear algebra, because several tests run at once
test_settings <- c(
  LANGUAGE = "C", R_TESTS = "startup.Rs",
  "_R_CHECK_LIMIT_CORES_" = "TRUE", "_R_CHECK_MATRIX_DATA_" = "TRUE",
  "_R_CHECK_SCREEN_DEVICE_" = "stop",
  "_R_CHECK_BROWSER_NONINTERACTIVE_" = "TRUE",
  "_R_CHECK_MBCS_CONVERSION_FAILURE_" = "TRUE",
  OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1"
)

# runs in a node of the cluster: one file, in a copy of the folder tests/
run_test <- function(file, port, tests, lib, settings) {
  dir <- tempfile("test")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  file.copy(list.files(tests, full.names = TRUE), dir, recursive = TRUE)
  file.copy(file.path(R.home("share"), "R", "tests-startup.R"),
            file.path(dir, "startup.Rs"))
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE, after = FALSE)
  do.call(Sys.setenv, as.list(settings))
  Sys.setenv(R_PARALLEL_PORT = port,
             R_LIBS = paste(c(lib, .libPaths()),
                            collapse = .Platform$path.sep))
  start <- proc.time()[["elapsed"]]
  status <- system2(file.path(R.home("bin"), "R"),
                    c("CMD", "BATCH", "--vanilla", shQuote(file), "test.Rout"))
  output <- if (file.exists("test.Rout")) {
    readLines("test.Rout", warn = FALSE)
  } else {
    "(no output)"
  }
  list(status = status, output = output,
       seconds = proc.time()[["elapsed"]] - start)
}

main_tests <- function(args) {
  lib <- dev_arg("lib", args = args)
  if (is.null(lib)) lib <- version_lib(dev_arg("version", "worktree", args))
  lib <- normalizePath(lib, "/", mustWork = TRUE)
  if (!file.exists(file.path(lib, "lavaan", "DESCRIPTION"))) {
    stop("lavaan is not installed in ", lib)
  }
  tests <- file.path(dev_root(), "tests")
  if (length(list.files(tests, "\\.(Rin|Rout\\.save)$"))) {
    stop("this script does not know files of the type .Rin or .Rout.save")
  }
  files <- list.files(tests, "\\.[Rr]$")
  only <- dev_arg("only", args = args)
  if (!is.null(only)) files <- grep(only, files, value = TRUE)
  if (!length(files)) stop("no tests found")
  # the longest first: the size of a file is a good guess
  files <- files[order(-file.size(file.path(tests, files)))]

  jobs <- max(1L, min(3L, as.integer(dev_arg("jobs", "3", args)),
                      length(files)))
  # the cluster uses the first port, the tests use the next ones
  port <- as.integer(Sys.getenv("R_PARALLEL_PORT",
                                20000L + Sys.getpid() %% 10000L))
  start <- proc.time()[["elapsed"]]
  cl <- parallel::makePSOCKcluster(jobs, port = port)
  on.exit(parallel::stopCluster(cl))
  results <- parallel::clusterMap(
    cl, run_test, files, port + seq_along(files),
    MoreArgs = list(tests = tests, lib = lib, settings = test_settings),
    .scheduling = "dynamic"
  )
  failed <- vapply(results, function(x) x$status != 0, NA)
  for (i in order(files)) {
    cat(sprintf("%-20s %4.0f s  %s\n", files[i], results[[i]]$seconds,
                if (failed[i]) "FAILED" else "OK"))
  }
  for (i in which(failed)) {
    cat("\n---- the end of the output of ", files[i], " ----\n", sep = "")
    cat(utils::tail(results[[i]]$output, 40), sep = "\n")
  }
  cat("\n", length(files), " files, ", sum(failed), " failed, ",
      round(proc.time()[["elapsed"]] - start), " seconds\n", sep = "")
  !any(failed)
}

if (!interactive() && any(grepl("run_tests\\.R$", commandArgs()))) {
  if (!main_tests(commandArgs(trailingOnly = TRUE))) quit(status = 1)
}
