# Checks the style of the changed lines in R/ (see coding_style_guide.md).
#
#   Rscript dev/scripts/lint.R [--base=origin/master]
#
# --base  compare with this branch; for a pull request for the official
#         version: origin/official
#
# Committed and other changes are checked, except files that git does not know.
# Needs the packages lintr and cyclocomp. The exit status is 1 if there are problems.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(),
                                                  value = TRUE)[1])),
                 "common.R"))

for (pkg in c("lintr", "cyclocomp")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("install this package first: ", pkg)
  }
}

# the settings of coding_style_guide.md
style <- lintr::linters_with_defaults(
  cyclocomp_linter = lintr::cyclocomp_linter(complexity_limit = 50L),
  line_length_linter = lintr::line_length_linter(80L),
  object_name_linter = lintr::object_name_linter(c("snake_case", "symbols")),
  commented_code_linter = NULL,
  indentation_linter = NULL,
  quotes_linter = NULL,
  # needs an installed version with the same functions
  object_usage_linter = NULL
)

base <- dev_git("merge-base", "HEAD", dev_arg("base", "origin/master"))
if (!length(base)) stop("unknown branch: ", dev_arg("base", "origin/master"))

# the numbers of the new lines of every changed file
diff <- dev_git("diff", "--unified=0", "--no-color", "--diff-filter=d",
                "--src-prefix=a/", "--dst-prefix=b/", base, "--", "R")
changed <- list()
file <- NULL
for (line in diff) {
  if (startsWith(line, "+++ b/")) {
    file <- sub("^\\+\\+\\+ b/", "", line)
  } else if (startsWith(line, "@@ ")) {
    new <- sub("^@@ [^+]*\\+([0-9,]+) @@.*", "\\1", line)
    new <- as.integer(strsplit(paste0(new, ",1"), ",")[[1]][1:2])
    changed[[file]] <- c(changed[[file]], seq_len(new[2]) + new[1] - 1L)
  }
}

found <- 0L
for (file in names(changed)) {
  lints <- lintr::lint(file.path(dev_root(), file), linters = style)
  for (x in lints) {
    if (x$line_number %in% changed[[file]]) {
      cat(file, ":", x$line_number, ": ", x$message, "\n", sep = "")
      found <- found + 1L
    }
  }
}
cat(length(changed), "changed files,", found, "problems\n")
if (found > 0L) quit(status = 1L)
