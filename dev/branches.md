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
| a pull request for the official version | `origin/original` | `upstream-uNN-<topic>` (NN: the unit in [upstream-plan.md](upstream-plan.md)) | `original`, as a draft: never merged |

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
  `origin/original`) into it. No rebase after a push: it needs a force push.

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

- `master` and `original`. `original` is always listed by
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

1. move `original` forward (never with force; if it is rejected, stop and ask):

   ```sh
   git fetch upstream
   git push origin upstream/master:original
   ```

2. run the examples and the test series for it
   (`dev/scripts/run_repro.R --version=original --store`,
   `dev/bench/run.R --version=original --set=full`);
3. update the fields `Upstream*` in `dev/findings.dcf` and the plan;
4. merge `original` into `master` through a pull request, with all the checks;
5. merge `original` into the open `upstream-` branches.
