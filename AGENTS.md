# Instructions for work on this fork

This repository, `reckak/lavaan`, is an unofficial fork of the R package
lavaan (the official repository is `yrosseel/lavaan`). The changes are made
with the help of an AI tool.

**Goal:** find and fix bugs and inaccuracies, and make existing functions
faster. No new features and no changes of style unless the user asks for them.
Faster code must give the same results (within the tolerances of `dev/bench/`).

| Read | For |
|---|---|
| [dev/architecture.md](dev/architecture.md) | how lavaan works: steps, slots, which function computes what, common traps |
| [dev/findings.md](dev/findings.md) | all known bugs and slow code (generated; edit `dev/findings.dcf`) |
| [dev/bench/README.md](dev/bench/README.md) | the test series: run it for every change; [how to look for bugs](dev/bench/README.md#how-to-look-for-bugs) |
| [dev/upstream-plan.md](dev/upstream-plan.md) | the planned pull requests for the official version |
| [coding_style_guide.md](coding_style_guide.md) | the style of the code and of messages: binding, see [Style](#style) |
| [dev/branches.md](dev/branches.md) | how to create, choose and clean up branches, with the commands |

This file is for every AI tool. `CLAUDE.md` only imports it (`@AGENTS.md`), so
change the rules here. Local paths, and other notes about one computer, are in
`CLAUDE.local.md` (not in git).

## What is allowed

| Repository | Without asking | Only if the user explicitly asks |
|---|---|---|
| `reckak/lavaan` (remote `origin`) | commit, push, open a pull request, merge it after all the checks | force push, deleting other people's work |
| `yrosseel/lavaan` (remote `upstream`) | read, fetch | **everything else**: issues, pull requests, comments, pushes |

- `gh` may use the parent of a fork by default: always add
  `--repo reckak/lavaan` to `gh pr ...`, `gh issue ...`.
- Never write links or references in commits, pull requests or comments that
  GitHub would show in `yrosseel/lavaan` (its name with `#` and a number, URLs of its
  issues, pull requests or commits). Plain hashes and "the official version"
  are fine.
- For the official version, [recommend an issue or a pull request](dev/upstream-plan.md#issue-or-pull-request); for an issue, [look for related ones, and mention them](dev/upstream-plan.md#issues).
- The fork is public: no local paths, names or e-mail addresses in files.
- **Do ask** if the right definition of a result is debatable, if results
  outside the described problem would change, or if a check fails and the
  reason is not clear.

## Branches

- `master`: the fork. Changes come in through pull requests, merged with a
  merge commit (not squashed).
- `original`: always exactly the official `master`. Never commit to it, and
  never merge own changes into it. It is only moved forward, never forced.
- Compare the two at any time: `git diff origin/original origin/master -- R/`.
- **Never commit directly to `master` or `original`.** The main folder stays on
  `master`, and is only for reading: several sessions share it.
- **Every task that changes files gets its own branch and its own worktree**, from
  the remote branch after a `git fetch`: `fix-`, `faster-`, `test-` and `dev-`
  from `origin/master`; `upstream-` (a pull request for the official version) from
  `origin/original`.
- One topic per branch. After the merge of its pull request, never use it again.
- **Clean up right after the merge:** the worktree, the local and the remote branch.
  Ask first if something is not merged or not committed. Commands and
  exceptions: [dev/branches.md](dev/branches.md).

When the official version has moved, follow the steps in
[dev/branches.md](dev/branches.md#when-the-official-version-has-moved).

## Style

New and changed code, and all messages, follow
[coding_style_guide.md](coding_style_guide.md): internal functions `lav_...` and
all names in snake_case, 80 columns, messages only with `lav_msg_stop()`,
`lav_msg_warn()` or `lav_msg_note()` and `gettext()` or `gettextf()`. Before a
commit, run `Rscript dev/scripts/lint.R`: it checks the changed lines. Do not
change old code only because of its style.

## How to fix a bug

1. **Example:** find the smallest one, and write `dev/repro/<ID>.R`. It returns
   `TRUE` if the bug shows. The expected value comes from an independent
   computation or a rule, not from saved output.
2. **Both versions:** run it for the fork and for the official version.
3. **Record it** in `dev/findings.dcf` (copy the fields of another entry), also if
   you do not fix it, and tell the user. The ID is the next free number;
   numbers are never used twice.
4. **Impact:** `Rscript dev/scripts/callgraph.R impact <function>` lists the
   callers and the exported functions that can change. Also read the notes about
   slots and traps in `dev/architecture.md`.
5. **Test:** add a test to `tests/` that fails with the old code.
6. **Fix** the cause, not the symptom, and [finish it](dev/upstream-plan.md#issue-or-pull-request): also the related cases. Update `man/` if the behaviour changes.
7. **Check** (see below).
8. **Pull request** to `reckak/lavaan`, and merge it when all the checks pass.
9. **After the merge:** set `Fork`, `Fork-PR` and `Fork-Commit` in
   `dev/findings.dcf`, assign a unit (a planned pull request, U01, U02, ...) of
   `dev/upstream-plan.md`, and regenerate `dev/findings.md`. This goes into
   `master` with the next pull request; if only `dev/` changes, `check_docs.R` is
   enough (GitHub runs it too).

Keep commits narrow: one problem per commit, with its test in a separate
commit if possible, so that they can be moved to the official version later
(which has no folder `tests/`).

## Checks

For every change, even a small one:

1. **Test series** (`dev/bench/`): different types of models and data, with edge
   cases. The quick set after every change, the full set before the merge.
   Every difference from `master` must be explained. If the change concerns a
   combination that is not covered, add it to the series first. Add every new
   bug to it too.
2. **Independent computation** of the changed result: an own formula, a
   simulation, or another estimator.
3. **The tests detect an error:** break the new code on purpose; the tests must
   fail.
4. **`R CMD check --as-cran --no-tests`** locally, without new errors, warnings or
   notes, and **all tests** with `dev/scripts/run_tests.R`. GitHub runs both for
   every pull request that changes the package. Never leave out a test to save time.
5. **Speed:** the series also compares the time with `master`; explain every case
   that is listed as slower. Never measure it while the tests or a check run.
6. `Rscript dev/scripts/check_docs.R`, if anything in `dev/` or this file
   changed, or if functions were renamed or removed.

The description of the pull request says what was wrong, what changes for
users, and the results of these checks, including what was not checked.

## Commands

```sh
# install versions side by side (in the folder of the
# environment variable LAVAAN_DEV_LIBS), print the libraries
Rscript dev/scripts/libs.R original master worktree
# examples: which bugs show?
Rscript dev/scripts/run_repro.R --version=worktree [--verbose] [N61 N70 ...]
# findings.md from findings.dcf, call graph, checks of the documents
Rscript dev/scripts/findings.R
Rscript dev/scripts/callgraph.R
Rscript dev/scripts/check_docs.R
# the style of the changed lines (needs lintr and cyclocomp)
Rscript dev/scripts/lint.R
# all files in tests/, three at the same time (about 3 minutes)
Rscript dev/scripts/run_tests.R --version=worktree [--only=sam]
# test series: --set=quick (2 minutes) or --set=full (in the background)
Rscript dev/bench/run.R --version=worktree --set=quick
Rscript dev/bench/run.R --version=master --set=quick
Rscript dev/bench/compare.R worktree master --set=quick
```

- "worktree" is the current state of the files, committed or not.
- At most 3 R processes at once. If several sessions run tests at the same time,
  give each one its own `R_PARALLEL_PORT` (at least 50 apart).
- Do not change `.gitignore`: it ignores folders with the name `tools/`.
  Its entry `CLAUDE.md` does not matter: the file is already in git.
- `dev/`, this file and `CLAUDE.md` are not part of the package (`.Rbuildignore`).
