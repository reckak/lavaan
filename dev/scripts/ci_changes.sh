#!/usr/bin/env bash
# Finds what CI.yml has to check, for the commit that is checked out.
#
#   package=true     the package or its checks changed: all jobs for the package
#   documents=true   dev/ or AGENTS.md changed: check_docs.R
#
# Nothing has to be checked after a merge if the pull request was checked
# successfully with exactly the same files. In every case of doubt everything is
# checked. Needs EVENT, BEFORE (the commit before a push), GH_TOKEN,
# GITHUB_REPOSITORY and GITHUB_OUTPUT.
set -euo pipefail

result() {
  echo "$3"
  echo "package=$1" >> "$GITHUB_OUTPUT"
  echo "documents=$2" >> "$GITHUB_OUTPUT"
  echo "$3" >> "${GITHUB_STEP_SUMMARY:-/dev/null}"
  exit 0
}

# a pull request is checked out as the merge commit with its base
if [[ "$EVENT" == pull_request ]]; then
  base=$(git rev-parse HEAD^1)
else
  base="${BEFORE:-}"
  if ! git merge-base --is-ancestor "$base" HEAD 2> /dev/null; then
    result true true "The previous commit is not known: everything is checked."
  fi
fi

# a push that is one merge commit, of a branch that contained all of master:
# then the check of the pull request had the same files
if [[ "$EVENT" == push ]] &&
  head=$(git rev-parse --verify --quiet HEAD^2) &&
  [[ "$(git rev-parse HEAD^1)" == "$base" ]] &&
  git merge-base --is-ancestor "$base" "$head" &&
  [[ "$(git rev-parse 'HEAD^{tree}')" == "$(git rev-parse "$head^{tree}")" ]]
then
  url="repos/$GITHUB_REPOSITORY/actions/workflows/CI.yml/runs"
  url="$url?event=pull_request&status=success&head_sha=$head"
  runs=$(gh api "$url" --jq .total_count || echo 0)
  if [[ "$runs" =~ ^[1-9][0-9]*$ ]]; then
    result false false "Checked in the pull request, with the same files: $head"
  fi
fi

# --no-renames: a file that moves out of the package counts for both places
files=$(git diff --no-renames --name-only "$base" HEAD)
if [[ -z "$files" ]]; then
  result true true "No changed files found: everything is checked."
fi

# these files are not part of the package, except for the scripts of the checks
package=false
documents=false
while IFS= read -r file; do
  case "$file" in
    dev/scripts/run_tests.R | dev/scripts/libs.R | dev/scripts/common.R | \
      dev/scripts/ci_changes.sh)
      package=true
      documents=true
      ;;
    dev/* | AGENTS.md | CLAUDE.md) documents=true ;;
    *) package=true ;;
  esac
done <<< "$files"
result "$package" "$documents" "Package: $package, documents: $documents."
