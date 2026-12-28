# Test series

Many types of models, settings and data, to see whether a change of the package
changes a result, and whether the results are right. Run it for **every** change.

```sh
Rscript dev/bench/run.R --version=worktree --set=quick   # 2 minutes
Rscript dev/bench/run.R --version=master --set=quick     # only new cases
Rscript dev/bench/compare.R worktree master --set=quick
```

Before a merge, the same with `--set=full` (about 15 minutes for each version;
run it in the background). Set `LAVAAN_DEV_LIBS` to a folder outside the
repository first: the installed versions and the results are stored there. The
results of a version are only computed again if the code of the version or the
definition of a case changes, so an interrupted run can be continued, and
`original` is computed once until the official version moves.

## What it contains

| File | Cases | Quick | What is checked |
|---|---|---|---|
| [cases.R](cases.R) | @fit@ fitted models: 22 one-level and 10 two-level models with 50 settings (estimators, missing values, weights, clusters, covariates, groups) | @fitq@ | all outputs are the same in two versions |
| [scores.R](scores.R) | @scores@ models with known parameters for `lavPredict()`: a grid of structures and types of items, awkward parameters, random models | @scoresq@ | the scores (EBM, ML, EAP) are the same; the EBM scores of eight cases are those of [reference.R](reference.R) |
| [rules.R](rules.R) | @rules@ checks with an independent computation or a rule | @rulesq@ | the result is right |
| `../repro/` | @examples@ examples of known bugs | 0 | the bug does not show |

[data.R](data.R) simulates the data, and [outputs.R](outputs.R) collects the
results of a model: estimates, standard errors, tests, fit measures, implied and
sample moments, R-square, residuals, modification indices, factor scores with
standard errors, predictions, reliabilities, distances, warnings and errors.

### The rules

| Rule | Checks |
|---|---|
| `likelihood.*` | the log-likelihood from the model matrices and the raw data (one level, missing values, groups, clusters as one normal vector), and the standard errors from its numerical derivatives |
| `scores.*` | the factor scores as conditional expectations, one and two levels |
| `weights.*` | integer weights = replicated rows |
| `condx.*` | ML: `conditional.x = TRUE` = `FALSE` |
| `units.*` | other units of the variables: the same chi-square and standardized solution |
| `order.*` | another order of rows and columns changes nothing |
| `groups.*` | several groups = separate models |
| `newdata.*` | the scores of a case do not depend on the other cases |
| `integration.*` | MML, EAP scores and polychoric correlations by numerical integration |

## Reading the comparison

- Differences larger than the tolerance are listed: 1e-4 for estimates, moments
  and scores, 1e-3 for standard errors, tests, fit measures and modification
  indices, relative to the largest of 1 and the two values.
- [known.csv](known.csv) explains the differences between `original` and
  `master`, and the rules that both break, by the numbers in
  [findings.md](../findings.md). For another version everything is listed.
- `broken only by worktree` is always a problem.
- Times are only comparable if both versions were run on the same, otherwise
  idle, computer. Repeat a slower case with `--only=<case> --again`.

**Every difference must be explained**, in the pull request, before the merge.

## Adding cases

- A combination of a model, a setting and data: one row in `case_table` in
  `cases.R` (a star marks the quick set).
- A new kind of check: a function in `rules.R` that returns differences and
  tolerances, and a line in `rule_cases()`.
- A new bug: an example in `dev/repro/`; it is a case of the full set
  automatically. If no other case detects the bug, add one that does.
- Keep the quick set below two minutes.

@state@
