# Installs versions of the package into libraries of their own, so that they
# can be compared.
#
#   Rscript dev/scripts/libs.R official master worktree
#
# prints the library of each version, and installs what is missing.
# "worktree" is the current state of the files, committed or not. Any other
# name is a branch, a tag or a commit.
#
# The libraries are in the folder LAVAAN_DEV_LIBS (an environment variable;
# default: a folder in the user's cache folder of R). The name of a library is
# the hash of the contents, so that a library never has to be updated.

if (!exists("dev_root")) {
  source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(),
                                                    value = TRUE)[1])),
                   "common.R"))
}

package_parts <- c("DESCRIPTION", "NAMESPACE", "R", "data", "inst", "man")

# a hash of the parts of the package, and a tree that git can archive
version_tree <- function(ref) {
  if (ref != "worktree") return(dev_git("rev-parse", paste0(ref, "^{tree}")))
  # a temporary index: the real one does not change
  index <- tempfile("index")
  Sys.setenv(GIT_INDEX_FILE = index)
  on.exit({
    Sys.unsetenv("GIT_INDEX_FILE")
    unlink(index)
  })
  dev_git("read-tree", "HEAD")
  dev_git("add", "-A", "--", package_parts)
  dev_git("write-tree")
}

version_lib <- function(ref, quiet = FALSE) {
  tree <- version_tree(dev_ref(ref))
  if (!length(tree)) stop("unknown version: ", ref)
  parts <- dev_git("ls-tree", tree, package_parts)
  hash <- tempfile()
  writeLines(parts, hash)
  id <- substr(unname(tools::md5sum(hash)), 1, 12)
  base <- Sys.getenv("LAVAAN_DEV_LIBS",
                     tools::R_user_dir("lavaan-dev", "cache"))
  lib <- file.path(normalizePath(base, "/", FALSE), id)
  if (file.exists(file.path(lib, "lavaan", "DESCRIPTION"))) return(lib)
  if (!quiet) message("installing ", ref, " in ", lib)
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  src <- tempfile("src")
  dir.create(src)
  on.exit(unlink(src, recursive = TRUE))
  tar <- file.path(src, "p.tar")
  dev_git("archive", "-o", shQuote(normalizePath(tar, "/", FALSE)), tree,
          package_parts)
  utils::untar(tar, exdir = file.path(src, "lavaan"))
  log <- file.path(lib, "install.log")
  status <- system2(file.path(R.home("bin"), "R"),
                    c("CMD", "INSTALL", "--no-docs", "--no-multiarch",
                      "--no-test-load", paste0("--library=", shQuote(lib)),
                      shQuote(file.path(src, "lavaan"))),
                    stdout = log, stderr = log)
  if (status != 0) stop("the installation failed, see ", log)
  writeLines(c(ref, dev_git("rev-parse", dev_ref(ref))),
             file.path(lib, "VERSION"))
  lib
}

if (!interactive() && any(grepl("libs\\.R$", commandArgs()))) {
  for (ref in commandArgs(trailingOnly = TRUE)) {
    cat(ref, version_lib(ref), "\n")
  }
}
