# Branches

The rules are in [AGENTS.md](../AGENTS.md); this file has the details and the
commands. They are the same for people and for every AI tool.

## Which branch

| Task | Starts from | Name | Pull request to |
|---|---|---|---|
| fix a bug | `origin/master` | `fix-<topic>` | `master` |
| faster code | `origin/master` | `faster-<topic>` | `master` |
| tests, documents, `dev/`, instructions | `origin/master` | `test-<topic>`, `dev-<topic>` | `master` |
| take over the official version | `origin/master` | `merge-upstream-<version>` | `master` |
| a pull request for the official version | `origin/official` | `upstream-uNN-<topic>` (NN: the unit in [upstream-plan.md](upstream-plan.md)) | `official`, as a draft: never merged |

- **Use an existing branch** only if the change belongs to its topic and its pull
  request is still open: for example corrections after a review.
- **Create a new one** in all other cases, also for a correction of something that
  was merged a minute ago.
- **Not yours:** do not commit to a branch that another session works on. See
  `git worktree list`, and the dates of the last commits.
- If a task needs a change that is not merged yet, merge that one first. If this
  is not possible, start from its branch and say so in the pull request.

## Create

```sh
git fetch origin
git worktree add --no-track -b fix-topic .claude/worktrees/fix-topic origin/master
```

- Start from `origin/master`, not from the local `master`, which may be behind.
- `--no-track`: otherwise the new branch is linked to `origin/master`, and a push
  could go there.
- `.claude/` is ignored by git, so the worktree does not show up in the main folder.
- Before the first commit, `git status -sb` must show the new branch.

## While working

- Push early (`git push -u origin fix-topic`): it is also the backup. A `wip-`
  branch is only a backup, and is deleted when the work has its real branch.
- If the branch is behind, merge `origin/master` (for `upstream-` branches:
  `origin/official`) into it. No rebase after a push: it needs a force push.

## Checks of a pull request with base `master`

[CI.yml](../.github/workflows/CI.yml) has these jobs. No test is left out; they only run
at the same time, and not twice for the same files.

| Job | What | When |
|---|---|---|
| `changes` | decides about the other jobs: [ci_changes.sh](scripts/ci_changes.sh) | always |
| `ubuntu-latest (release)` | `R CMD check --as-cran --no-tests` | the package or its checks changed |
| `tests` | all files in `tests/`: [run_tests.R](scripts/run_tests.R) | the same |
| `documents` | [check_docs.R](scripts/check_docs.R) | `dev/`, `AGENTS.md` or `CLAUDE.md` changed |

After the merge (a push to `master`), nothing runs if the branch contained all of
`master` and its pull request was checked successfully: the files are the same.
Otherwise, for example if the branch was behind, the jobs run again. So merge only
when all jobs are finished. This file differs from the official version.

## Checks of a pull request with base `official`

`CI.yml` only reacts to `master`. For the drafts for the official version there is
[check-official.yml](../.github/workflows/check-official.yml): one job with the whole
`R CMD check`, including the tests, for the head commit of the pull request. It is
read from `master`, so neither `official` nor the `upstream-` branch needs it. **It
belongs only to the fork: never add it to an `upstream-` branch.**

```sh
# Ubuntu; with -F all_systems=true also Windows and macOS
gh workflow run check-official.yml --repo reckak/lavaan -F pr=<number>
gh run list --repo reckak/lavaan --workflow check-official.yml
```

- Only for branches of this repository, not of forks. It has no secrets, and does
  not write to the package cache.
- It also starts by itself (Ubuntu) when such a pull request is opened, reopened or
  gets new commits. GitHub blocks the event for this (`pull_request_target`) by
  default in public repositories. The fork allows it for this file only: a policy in
  the settings of the repository, Actions, Policies.
- The result of an automatic start is shown in the pull request; the result of a
  start by hand is only in the list of runs.

## Clean up

Right after the merge of the pull request:

```sh
gh pr merge <number> --repo reckak/lavaan --merge
git fetch origin --prune
git worktree remove .claude/worktrees/fix-topic   # refuses if files changed
git branch -d fix-topic                           # never -D
git push origin --delete fix-topic
git worktree prune
```

`git branch -d` compares with the branch of the current folder: if it refuses, look
at `git log origin/master..fix-topic`. If this is empty, the local `master` is
only behind; if not, the branch is **not merged**, so stop and ask.

**Never delete**

- `master` and `official`. `official` is always listed by
  `git branch --merged origin/master`: exclude it from every list;
- `upstream-` branches before the official version has decided about them;
- branches that are linked from outside: `faster-lavpredict-newton-split`,
  `faster-fiml-information`, `fiml-robust-fit-once`;
- branches that are checked out in a worktree of another session;
- anything that is not merged, without asking.

**Look for leftovers** (a list only):

```sh
git fetch origin --prune
git branch -r --merged origin/master
git worktree list
```

The commits of a merged branch stay in `master`, and GitHub can restore the branch
from its pull request.

## When the official version has moved

1. move `official` forward (never with force; if it is rejected, stop and ask):

   ```sh
   git fetch upstream
   git push origin upstream/master:official
   ```

2. run the examples and the test series for it
   (`dev/scripts/run_repro.R --version=official --store`,
   `dev/bench/run.R --version=official --set=full`);
3. update the fields `Upstream*` in `dev/findings.dcf` and the plan;
4. merge `official` into `master` through a pull request, with all the checks;
5. merge `official` into the open `upstream-` branches.
