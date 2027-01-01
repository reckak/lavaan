# Test series

Many types of models, settings and data, to see whether a change of the package
changes a result, and whether the results are right. Run it for **every** change.

```sh
Rscript dev/bench/run.R --version=worktree --set=quick   # 2 minutes
Rscript dev/bench/run.R --version=master --set=quick     # only new cases
Rscript dev/bench/compare.R worktree master --set=quick
```

Before a merge, the same with `--set=full` (about 7 minutes for `master`, 20 for
`original`; run it in the background, and do not edit the scripts meanwhile).
Set `LAVAAN_DEV_LIBS` to a folder outside the repository first: the installed
versions and the results are stored there. The results of a version are only
computed again if the code of the version or the definition of a case changes, so
an interrupted run can be continued, and `original` is computed once until the
official version moves.

## What it contains

| File | Cases | Quick | What is checked |
|---|---|---|---|
| [cases.R](cases.R) | 225 fitted models: 23 one-level and 10 two-level models with 52 settings (estimators, missing values, weights, clusters, covariates, groups) | 99 | all outputs are the same in two versions |
| [scores.R](scores.R) | 372 models with known parameters for `lavPredict()`: a grid of structures and types of items, awkward parameters, random models | 25 | the scores (EBM, ML, EAP) are the same; the EBM scores of eight cases are those of [reference.R](reference.R) |
| [rules.R](rules.R) | 251 checks with an independent computation or a rule | 70 | the result is right |
| `../repro/` | 220 examples of known bugs | 0 | the bug does not show |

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
| `frequency.*` | tests with frequency weights = tests with replicated rows |
| `empty.*` | cases without any observed item = the data without these cases |
| `zero.*` | cases with a sampling weight of zero = the data without these cases (missing patterns without any weight) |
| `clusters.*` | clusters of two identical rows: the standard errors of the single rows, also for the residuals |
| `se.none.*` | `se = "none"` does not change the test statistics |
| `robust.default.*` | weights or clusters with `estimator = "ML"`: the standard errors and the scaled test of `estimator = "MLR"` |
| `se.standard.*` | clusters do not change the standard errors of `se = "standard"` |
| `ceq.simple.*` | `ceq.simple = TRUE` = explicit equality constraints |
| `casewise.*` | `lavScores()`: the columns add up to zero, some of the groups = separate models |
| `std.ov.*` | `std.ov = TRUE` = the items standardized by hand |
| `coverage.*` | two items that are never observed together: the saturated model by an own EM algorithm |
| `condx.*` | ML: `conditional.x = TRUE` = `FALSE` |
| `difference.*` | a difference test does not depend on the way in which the two models are written |
| `origin.*` | another mean of the covariates changes nothing |
| `scaled.*` | the scaled difference tests are the same for `conditional.x = TRUE` and `FALSE` |
| `fmg.*` | two degrees of freedom: the p values of the FMG tests by an own integral |
| `no_test.*` | the U and UGamma matrices are the same with `test = "none"` |
| `units.*` | other units of the variables: the same chi-square, baseline model and standardized solution |
| `wishart.*` | `likelihood = "wishart"` = the normal likelihood for data with a variance that is n / (n - 1) times larger |
| `order.*` | another order of rows and columns changes nothing |
| `groups.*` | several groups = separate models, also with different models |
| `labels.*` | the order of `group:` blocks and of the data changes nothing |
| `levels.*` | the chi-square of one level = a likelihood ratio test, with the other level saturated |
| `h1.*` | two levels: the log-likelihood of the saturated model = that of a model with LL' as covariance matrices |
| `cov_all.*` | the covariances of the items with a factor agree with those of the items |
| `newdata.*` | the scores of a case do not depend on the other cases |
| `sam.*` | `sam()`: the means of the covariates do not matter, integer weights = replicated rows, standard errors with weights and clusters close to those of `sem()`, two levels with `conditional.x`, the intercepts of the items as in the global approach, fixed intercepts of the factors, equal latent means, factors that do not depend on the covariates, defined parameters with labels of both steps, two levels with several groups and with missing values, several groups = separate models (also with `std.lv` and PML), ordered outcomes close to `sem()` |
| `implied.*` | two levels, ordered items: the implied moments of a saturated model = the sample moments; the mean of a covariate does not matter |
| `covariance.*` | `a ~~ b` = `b ~~ a` |
| `list.*` | `cfaList()` = separate fits, also with another order of the groups |
| `names.*` | sample statistics are matched with the groups by name |
| `update.*` | `update()` = a new fit |
| `random.*` | data that are drawn in the call of `cfa()`: every call has a new sample |
| `integration.*` | MML, EAP scores and polychoric correlations by numerical integration |

## How to look for bugs

1. **Vary** the type of model, the data (also missing values), the way the same
   model is written or parameterized, and the arguments.
2. **Compare** calls that must give the same result (see [the rules](#the-rules)),
   or the result with an independent computation.
3. **Standard errors and tests:** if there is no exact rule, use a simulation or a
   bootstrap, with enough replications to tell an error from chance.
4. A difference is not yet a bug: first rule out convergence, tolerances and
   different definitions. Then follow
   [How to fix a bug](../../AGENTS.md#how-to-fix-a-bug).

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

## State (2026-12-31)

`original` (7c16d80c) against the fork after pull request 71: 2750 outputs of
581 cases are different, and `known.csv` explains all of them. `original`
breaks 450 rules (the fork: 26, of which 24 are the examples of the bugs that
are still open). Without the examples, the fork breaks two: N109 and N110.
Eleven rules of `sam.means` and `sam.zero` are still broken in `original`,
although the examples of N126, N127 and N132 do not show there any more.
After a merge of the official version, remove the rows of `known.csv` for bugs
that are fixed there: they could hide other differences.

All bugs that were fixed in the fork are detected in `original` by their
examples. These are detected only by their example, so a similar bug in another
model would not be noticed by the other cases: L6, L21, L22, N6, N8, N9, N11,
N15, N21, N26, N33, N35, N40 to N43, N48, N51, N55, N67, N69, N101 to N103,
N136, N156, N166, N170, N174, N189, N196.
The series can not detect slow code (E4, E5, E9, E10) by a rule; look
at the times in the comparison.

Sensitivity: with N - 1 instead of N in the standard errors (0.13%), four rules
of the quick set are broken, and the comparison lists the standard errors of
several models.

**Not covered:** `efa()`, `sam()` with latent interactions, composites or higher-order
factors, bootstrap tests, random slopes, nonlinear constraints (only in tests/units.R), plots and printed output, and two-level categorical models
with several groups. `R CMD check` and the examples cover a part of this.
