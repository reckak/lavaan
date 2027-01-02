# Functions that are shared by the scripts in this folder.

# the root of the repository
dev_root <- function() {
  file <- grep("^--file=", commandArgs(), value = TRUE)
  dir <- if (length(file)) dirname(sub("^--file=", "", file[1])) else getwd()
  while (!file.exists(file.path(dir, "DESCRIPTION"))) {
    if (dirname(dir) == dir) stop("the root of the repository is not found")
    dir <- dirname(dir)
  }
  normalizePath(dir, winslash = "/")
}

dev_git <- function(...) {
  out <- suppressWarnings(system2("git", c("-C", shQuote(dev_root()), ...),
                                  stdout = TRUE, stderr = FALSE))
  if (!is.null(attr(out, "status"))) character(0) else out
}

# "origin/master" and "origin/official" are up to date after a git fetch; the
# local branches with these names may be behind
dev_ref <- function(ref) {
  if (ref %in% c("master", "official")) paste0("origin/", ref) else ref
}

# the value of an option --name=value
dev_arg <- function(name, default = NULL,
                    args = commandArgs(trailingOnly = TRUE)) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[1]) else default
}

finding_fields <- c("ID", "Title", "Type", "Area", "Functions", "Impact",
                    "Trigger", "Test", "Repro", "Fork", "Fork-PR",
                    "Fork-Commit", "Upstream", "Upstream-Checked",
                    "Upstream-Fix", "Upstream-PR", "Note")

# allowed values, and the order (by severity) in the overview
finding_values <- list(
  Type = c("wrong result", "wrong inference", "crash", "unclear message",
           "inaccuracy", "slow"),
  Fork = c("open", "fixed"),
  Upstream = c("present", "absent", "fixed", "unverified")
)

read_findings <- function(file = file.path(dev_root(), "dev/findings.dcf")) {
  x <- as.data.frame(read.dcf(file), stringsAsFactors = FALSE)
  for (field in setdiff(finding_fields, names(x))) x[[field]] <- NA
  x[is.na(x)] <- ""
  x[] <- lapply(x, function(v) gsub("\\s+", " ", v))
  x
}

# the top-level functions in R/, with the file and the expression; ref = NULL:
# the files in the working tree
package_functions <- function(ref = NULL) {
  if (is.null(ref)) {
    files <- list.files(file.path(dev_root(), "R"), "\\.[Rr]$",
                        full.names = TRUE)
  } else {
    dir <- tempfile("ref")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE))
    tar <- file.path(dir, "r.tar")
    dev_git("archive", "-o", shQuote(normalizePath(tar, "/", FALSE)), ref, "R")
    if (!file.exists(tar)) return(NULL)
    utils::untar(tar, exdir = dir)
    files <- list.files(file.path(dir, "R"), "\\.[Rr]$", full.names = TRUE)
  }
  out <- list()
  for (file in files) {
    for (e in as.list(parse(file, keep.source = FALSE, encoding = "UTF-8"))) {
      if (is.call(e) && as.character(e[[1]])[1] %in% c("<-", "=") &&
            length(e) == 3 && (is.name(e[[2]]) || is.character(e[[2]]))) {
        out[[as.character(e[[2]])]] <- list(file = basename(file),
                                            value = e[[3]])
      }
    }
  }
  out
}

# writes text files with LF line ends on every system
write_text <- function(lines, file) {
  con <- file(file, "wb")
  on.exit(close(con))
  writeLines(enc2utf8(lines), con, useBytes = TRUE)
}
