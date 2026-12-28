# Checks the documents in dev/ and CLAUDE.md.
#
#   Rscript dev/scripts/check_docs.R [--fast]
#
# - functions `name()` and files `R/name.R` that are mentioned exist
# - links between the documents work
# - findings.dcf: allowed values, unique numbers, functions and examples exist,
#   and the results of the examples fit
# - the generated files (findings.md, callgraph.csv) are up to date
#   (--fast: not callgraph.csv, which takes half a minute)
# - every fix that is missing in the official version is part of the plan
# - no local paths or e-mail addresses
# - the branch "original" is the official master (only a warning, and only if
#   there is a network connection)
#
# The exit status is 1 if there are problems.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(),
                                                  value = TRUE)[1])),
                 "common.R"))

problems <- character(0)
problem <- function(...) problems <<- c(problems, paste0(...))
note <- function(...) cat("note: ", ..., "\n", sep = "")

dir <- dev_root()
args <- commandArgs(trailingOnly = TRUE)
read_text <- function(file) {
  readLines(file.path(dir, file), encoding = "UTF-8", warn = FALSE)
}
matches <- function(pattern, x) {
  unique(unlist(regmatches(x, gregexpr(pattern, x, perl = TRUE))))
}

functions <- names(package_functions())
old_functions <- names(package_functions("origin/original"))
if (is.null(old_functions)) note("the branch origin/original is not available")
# R functions, and the functions of the scripts in dev/
known <- function(name) {
  name %in% functions || exists(name, mode = "function") ||
    name %in% c("impact", "xmu", script_functions)
}
scripts <- list.files(file.path(dir, "dev"), "\\.R$", recursive = TRUE,
                      full.names = TRUE)
script_functions <- unique(unlist(lapply(scripts, function(file) {
  x <- readLines(file, encoding = "UTF-8", warn = FALSE)
  sub(" <- function.*", "", grep("^[A-Za-z_.0-9]+ <- function", x,
                                 value = TRUE))
})))

## documents ----------------------------------------------------------------
documents <- c("CLAUDE.md", file.path("dev", list.files(
  file.path(dir, "dev"), "\\.md$", recursive = TRUE)))
for (file in documents) {
  x <- read_text(file)
  code <- grepl("^\\s*```", x)
  x_text <- x[cumsum(code) %% 2 == 0]
  # findings and the plan also contain functions of the official version
  also <- if (file == "CLAUDE.md" || file == "dev/architecture.md") {
    character(0)
  } else {
    old_functions
  }
  for (name in sub("^`(.*)\\(\\)`$", "\\1",
                   matches("`[A-Za-z_.][A-Za-z_.0-9]*\\(\\)`", x_text))) {
    if (!known(name) && !name %in% also) {
      problem(file, ": the function ", name, "() does not exist")
    }
  }
  for (name in matches("\\bR/[A-Za-z_0-9.]+\\.R\\b", x)) {
    if (!file.exists(file.path(dir, name))) {
      problem(file, ": the file ", name, " does not exist")
    }
  }
  links <- sub("^\\]\\((.*)\\)$", "\\1",
               matches("\\]\\((?!http|#)[^)]+\\)", x_text))
  for (link in sub("#.*", "", links)) {
    if (!file.exists(file.path(dir, dirname(file), link))) {
      problem(file, ": the link to ", link, " does not work")
    }
  }
}
if (length(read_text("CLAUDE.md")) > 150) {
  problem("CLAUDE.md has more than 150 lines")
}

## findings -----------------------------------------------------------------
x <- read_findings()
for (id in unique(x$ID[duplicated(x$ID)])) problem(id, " is used twice")
for (id in x$ID[!grepl("^[LNE][0-9]+$", x$ID)]) problem("wrong ID: ", id)
for (field in setdiff(names(x), finding_fields)) {
  problem("findings.dcf: unknown field ", field)
}
for (field in names(finding_values)) {
  bad <- !x[[field]] %in% finding_values[[field]]
  for (i in which(bad)) {
    problem(x$ID[i], ": ", field, " is \"", x[[field]][i], "\"")
  }
}
for (field in c("Title", "Area", "Functions", "Impact", "Trigger",
                "Upstream-Checked")) {
  for (id in x$ID[!nzchar(x[[field]])]) problem(id, ": ", field, " is empty")
}
for (i in seq_len(nrow(x))) {
  for (name in strsplit(x$Functions[i], ", *")[[1]]) {
    if (!known(name) && !name %in% old_functions) {
      problem(x$ID[i], ": the function ", name, "() does not exist")
    }
  }
  if (x$Fork[i] == "open" && nzchar(x$`Fork-Commit`[i])) {
    problem(x$ID[i], " is open, but it has a commit")
  }
  if (x$Fork[i] == "fixed" &&
        !(nzchar(x$`Fork-PR`[i]) && nzchar(x$`Fork-Commit`[i]))) {
    problem(x$ID[i], " is fixed, but the pull request or commit is missing")
  }
  for (h in strsplit(x$`Fork-Commit`[i], ", *")[[1]]) {
    if (!length(dev_git("rev-parse", "--verify", "--quiet",
                        paste0(h, "^{commit}")))) {
      problem(x$ID[i], ": the commit ", h, " does not exist")
    }
  }
  if (x$Upstream[i] == "fixed" && !nzchar(x$`Upstream-Fix`[i])) {
    problem(x$ID[i], ": the official fix is not compared")
  }
}

# examples
examples <- sub("\\.R$", "", list.files(file.path(dir, "dev/repro"),
                                        "^[LNE][0-9]+\\.R$"))
for (id in setdiff(examples, x$ID)) problem("dev/repro/", id, ".R: no finding")
for (id in setdiff(x$ID[nzchar(x$Repro)], examples)) {
  problem(id, ": the example does not exist")
}
for (id in x$ID[!nzchar(x$Repro) & x$Type != "slow" & !nzchar(x$Note)]) {
  problem(id, ": no example, and no reason in the field Note")
}
for (ref in c("original", "master")) {
  file <- file.path(dir, "dev/repro", paste0("status-", ref, ".csv"))
  if (!file.exists(file)) {
    problem("dev/repro/status-", ref, ".csv is missing")
    next
  }
  status <- utils::read.csv(file)
  for (id in setdiff(examples, status$ID)) {
    problem(id, ": not in dev/repro/status-", ref, ".csv")
  }
  k <- match(status$ID, x$ID)
  want <- if (ref == "original") x$Upstream[k] == "present" else
    x$Fork[k] == "open"
  for (i in which(!is.na(want) &
                    status$Result != ifelse(want, "present", "absent"))) {
    problem(status$ID[i], ": the example says \"", status$Result[i],
            "\" for ", ref, ", but findings.dcf does not")
  }
  commit <- dev_git("rev-parse", "--short=8", dev_ref(ref))
  if (length(commit) && !status$Commit[1] %in% commit) {
    changed <- dev_git("diff", "--name-only", status$Commit[1], dev_ref(ref),
                       "--", "R")
    if (length(changed)) {
      note("dev/repro/status-", ref, ".csv is for ", status$Commit[1], ", ",
           ref, " is now ", commit)
    }
  }
}

## generated files ----------------------------------------------------------
run <- function(script) {
  system2(file.path(R.home("bin"), "Rscript"),
          shQuote(file.path(dir, "dev/scripts", script)),
          stdout = FALSE, stderr = FALSE)
}
generated <- c("dev/findings.md" = "findings.R")
if (!"--fast" %in% args) {
  generated <- c(generated, "dev/callgraph.csv" = "callgraph.R")
}
for (file in names(generated)) {
  if (!file.exists(file.path(dir, "dev/scripts", generated[file]))) next
  before <- if (file.exists(file.path(dir, file))) read_text(file)
  run(generated[file])
  if (!identical(before, read_text(file))) {
    problem(file, " was not up to date (it is now)")
  }
}

## plan ---------------------------------------------------------------------
units <- strsplit(x$`Upstream-PR`, ", *")
for (id in x$ID[x$Fork == "fixed" & x$Upstream == "present" &
                  !nzchar(x$`Upstream-PR`)]) {
  problem(id, ": fixed in the fork only, but not part of the plan")
}
if (file.exists(file.path(dir, "dev/upstream-plan.md"))) {
  plan <- read_text("dev/upstream-plan.md")
  start <- grep("^### U[0-9]+", plan)
  heading <- sub("^### (U[0-9]+).*", "\\1", plan[start])
  for (u in unique(heading[duplicated(heading)])) {
    problem("dev/upstream-plan.md: ", u, " is used twice")
  }
  section <- split(plan[start[1]:length(plan)],
                   rep(heading, diff(c(start, length(plan) + 1L))))
  for (u in setdiff(unlist(units), heading)) {
    problem("dev/upstream-plan.md: ", u, " is missing")
  }
  for (u in heading) {
    row <- grep("^- \\*\\*Findings:\\*\\*", section[[u]], value = TRUE)
    listed <- matches("\\b[LNE][0-9]+\\b", sub("\\(.*", "", row))
    want <- x$ID[vapply(units, function(z) u %in% z, NA)]
    for (id in setdiff(want, listed)) {
      problem("dev/upstream-plan.md: ", u, " does not list ", id)
    }
    for (id in setdiff(listed, want)) {
      problem("dev/upstream-plan.md: ", u, " lists ", id,
              ", findings.dcf does not")
    }
  }
}

## privacy ------------------------------------------------------------------
for (file in c("CLAUDE.md", file.path("dev", list.files(
  file.path(dir, "dev"), recursive = TRUE)))) {
  text <- read_text(file)
  bad <- grep(paste0("[A-Z]:[/\\\\]+[A-Za-z]|/Users/|/home/|",
                     "[A-Za-z0-9._]+@[a-z0-9.-]+\\.(com|org|net|edu|eu|be|cz)\\b"), text)
  if (file != "dev/scripts/check_docs.R" && length(bad)) {
    problem(file, ":", bad[1], ": a local path or an e-mail address")
  }
  bad <- grep(paste0("yrosseel/lavaan(/(issues|pull|commit)/|#)[0-9a-f]"),
              text)
  if (file != "dev/scripts/check_docs.R" && length(bad)) {
    problem(file, ":", bad[1], ": a reference to the official repository")
  }
}

## the branch "original" ----------------------------------------------------
heads <- dev_git("ls-remote", "https://github.com/yrosseel/lavaan",
                 "refs/heads/master")
own <- dev_git("ls-remote", "origin", "refs/heads/original")
if (length(heads) && length(own)) {
  if (substr(heads, 1, 40) != substr(own, 1, 40)) {
    note("the official version has moved to ", substr(heads, 1, 8),
         "; original is ", substr(own, 1, 8), " (see CLAUDE.md)")
  }
} else {
  note("the official repository can not be reached")
}

if (length(problems)) {
  cat(paste("-", problems), sep = "\n")
  cat(length(problems), "problems\n")
  quit(status = 1)
}
cat("no problems:", nrow(x), "findings,", length(examples), "examples,",
    length(documents), "documents\n")
