# Plan of pull requests for the official version

A plan only. **Nothing here is sent without an explicit order of the user**.
Only U28 (it is merged there), U74 and U82 were sent. The units are ordered: small and
undisputed fixes first, then larger ones, and at the end faster code and changes of
a definition.

State of the official version: fe03fa06 (2027-01-01). All findings with a unit
were checked there with the examples in `dev/repro/`
(`Rscript dev/scripts/run_repro.R --version=official`).

## Rules for a unit

1. The branch starts from `official`, never from `master`. The commits of the
   fork are a source, not something to merge: most of them touch other units.
2. One commit for each part in the list below. Tests are a separate, last
   commit, because the official version has no folder `tests/`; ask whether they
   are wanted. The example goes into the description.
3. The description consists of the draft, the example (from `dev/repro/`,
   without the helper functions) with the results before and after, and the
   checks that were made. The change was made with the help of an AI tool: say so.
4. Before it is sent: run the test series for the branch against `official`,
   `R CMD check` (on GitHub: see
   [branches.md](branches.md#checks-of-a-pull-request-with-base-official)), and
   the examples of the unit. All differences must belong to the unit.
5. Then write the number of the pull request (without a link) into the state here.

Sizes are the added lines in `R/` and `man/` in the fork, rounded. The files are
those that the fork changed.

## Issue or pull request

For every finding that could go to the official version, recommend one of the two
to the user, with a short reason. The user decides, and nothing is sent without an
explicit order.

- **Pull request:** the fix is small or undisputed.
- **Issue first:** the change is large, or the right definition of the result is
  debatable, so that the maintainer can decide.

If the maintainer says what they prefer, that comes first.

**Finish the fix first, for an issue as well as for a pull request.** No doubts may
remain in the text:

- Solve and check the related cases too: all the types of models, data and settings
  that the problem or its fix can affect.
- No sentences that leave a part open, such as "this is not enough for some models,
  so they need something more".
- If a case really can not be solved, tell the user before the text is
  recommended for sending. Never hide a known limit: the user decides what to do.

## Issues

An issue for the official version is prepared as a draft, and only sent if the user
explicitly asks.

1. **Look for related issues and pull requests first**, open and closed, and at the
   newest commits: `gh issue list --repo yrosseel/lavaan --state all --search "..."`,
   and the same with `gh pr list`. If the problem is already reported or fixed, tell
   the user instead of writing a new issue.
2. **Mention them in the new issue if there is a clear connection**: for example the
   same cause, a part that an earlier fix left open, or the opposite case. Give the
   number, and say in one sentence what the connection is. Leave out issues that only
   have a similar topic.
3. Such a reference belongs only in the text for the official version, not in
   commits, pull requests or comments of the fork.

## Overview

| Unit | Title | Findings | Needs | State |
|---|---|---|---|---|
| [U01](#u01-probability-of-a-pair-with-a-strong-residual-correlation) | probability of a pair with a strong residual correlation | L11 | none | ready to be prepared |
| [U02](#u02-fiml-with-sampling-weights-and-fixed-covariates) | FIML with sampling weights and fixed covariates | N11 | none | done: in the official version |
| [U03](#u03-messages-from-functions-that-are-called-as-getname) | messages from functions that are called as get("name")(...) | N67 | none | ready to be prepared |
| [U04](#u04-lavpredict-clear-messages-for-wrong-input) | lavPredict(): clear messages for wrong input | L20, L21, L22, N6 | none | ready to be prepared, partly done |
| [U05](#u05-lavpredict-two-levels-the-right-block-and-the-means) | lavPredict(), two levels: the right block, and the means | L10, L13, L14, L15, N17, N26 | none | ready to be prepared, partly done |
| [U06](#u06-lavpredict-ordered-data-mixed-items-in-several-groups-and-direct-effects) | lavPredict(), ordered data: mixed items in several groups, and direct effects | L7, L8 | none | ready to be prepared |
| [U07](#u07-labels-of-group-blocks) | labels of "group:" blocks | N61 | none | done: in the official version |
| [U08](#u08-two-levels-several-groups-fixedx--false-degrees-of-freedom) | two levels, several groups, fixed.x = FALSE: degrees of freedom | N62 | none | done: in the official version |
| [U09](#u09-conditionalx--true-sampling-weights-and-clusters) | conditional.x = TRUE: sampling weights and clusters | N70 | none | done: in the official version |
| [U10](#u10-two-levels-conditionalx--true-covariates-of-both-levels) | two levels, conditional.x = TRUE: covariates of both levels | N25, N46, N47, N48, N51, N52 | none | ready to be prepared, partly done |
| [U11](#u11-two-levels-fixedx--true-a-covariate-that-is-dependent-at-the-other-level) | two levels, fixed.x = TRUE: a covariate that is dependent at the other level | N57 | U10 (same functions) | done: in the official version |
| [U12](#u12-lavinspect-with-conditionalx--true-and-two-levels) | lavInspect() with conditional.x = TRUE and two levels | N59, N64, N65, N66 | none | ready to be prepared, partly done |
| [U13](#u13-lavpredict-observed-dependent-variables) | lavPredict(): observed dependent variables | L23, L24, L25, L26, L27 | U06 | done: in the official version |
| [U14](#u14-lavpredict-type--yhat-resid-and-fy) | lavPredict(): type = "yhat", "resid" and "fy" | N1, N2, N9, N12, N14, N15, N21, N32, N33, N42 | U05, U13 | ready to be prepared, partly done |
| [U15](#u15-lavpredictmethod--ml-scores-that-are-not-determined) | lavPredict(method = "ML"): scores that are not determined | L9, L17, L18, N5, N24, N50 | U13 | ready to be prepared, partly done |
| [U16](#u16-lavpredict-two-levels-ml-scores-and-standard-errors) | lavPredict(), two levels: ML scores and standard errors | L16, N3, N4, N16, N60 | U05, U15 | ready to be prepared, partly done |
| [U17](#u17-lavpredictmdist--true) | lavPredict(mdist = TRUE) | L19, N8, N13, N20, N23, N36, N37, N38, N39, N49 | U13, U15 | ready to be prepared, partly done |
| [U18](#u18-lavpredict-fsm-rel-and-standard-errors) | lavPredict(): fsm, rel and standard errors | N34, N35, N40, N41, N43 | U13 | ready to be prepared |
| [U19](#u19-composites-estimation-and-implied-moments) | composites: estimation and implied moments | N29, N31, N44, N45, N101, N102 | none | ready to be prepared |
| [U20](#u20-lavpredict-composites) | lavPredict(): composites | N19, N30 | U14, U19 | ready to be prepared |
| [U21](#u21-estimator--mml-the-likelihood) | estimator = "MML": the likelihood | N10, N18, N27, N28, N53 | U06 | ready to be prepared |
| [U22](#u22-estimator--mml-weights-options-score-tests-convergence) | estimator = "MML": weights, options, score tests, convergence | N54, N55, N56, N68, N69, N103 | U21 | ready to be prepared |
| [U23](#u23-fit-per-level-the-chi-square-of-a-single-level) | fit per level: the chi-square of a single level | N63 | U08 | ready to be prepared |
| [U24](#u24-lavpredictmethod--eap-accuracy) | lavPredict(method = "EAP"): accuracy | N7 | U28 | ready to be prepared |
| [U25](#u25-lavpredictmethod--ml-ordered-data-infinite-scores) | lavPredict(method = "ML"), ordered data: infinite scores | L4, L5, N22 | an answer to the question; U28 | waits for the user (question first) |
| [U26](#u26-lavpredicttransform--true) | lavPredict(transform = TRUE) | N58 | an answer to the question; U13, U16 | waits for the user (question first) |
| [U27](#u27-speed-missing--ml) | speed: missing = "ml" | E4, E5 | U02 | ready to be prepared |
| [U28](#u28-speed-factor-scores-for-ordered-data) | speed: factor scores for ordered data | E6, E7, L1, L3, L6, N111, N120, N121, N150 | none | done: in the official version |
| [U29](#u29-speed-modindices) | speed: modindices() | E9, E10 | none | ready to be prepared |
| [U30](#u30-sampling-weights-and-clusters-gamma-and-the-robust-tests) | sampling weights and clusters: Gamma and the robust tests | N75, N76, N77, N78 | U09 | ready to be prepared, partly done |
| [U31](#u31-two-level-ml-u-and-gamma-on-the-same-scale) | two-level ML: U and Gamma on the same scale | N71, N116 | U10, U12 | ready to be prepared, partly done |
| [U32](#u32-lavtestlrtmethod--satorrabentler2010-with-conditionalx--true) | lavTestLRT(method = "satorra.bentler.2010") with conditional.x = TRUE | N79 | none | done: in the official version |
| [U33](#u33-estimator--pml-weights-missing-values-covariates-in-the-test) | estimator = "PML": weights, missing values, covariates in the test | N80, N90, N117, N118 | U09 | ready to be prepared, partly done |
| [U34](#u34-sam-covariates-with-a-nonzero-mean-two-levels-yuan-chan-test) | sam(): covariates with a nonzero mean, two levels, Yuan-Chan test | N74, N82, N113, N114 | none | ready to be prepared, partly done |
| [U35](#u35-sam-standard-errors-with-sampling-weights-and-clusters) | sam(): standard errors with sampling weights and clusters | N81 | U30, U34 | ready to be prepared |
| [U36](#u36-a--b-and-b--a-are-the-same-parameter) | a ~~ b and b ~~ a are the same parameter | N84 | none | ready to be prepared |
| [U37](#u37-the-order-of-the-groups-in-lists-of-data-sets-and-in-sample-statistics) | the order of the groups in lists of data sets and in sample statistics | N85, N86 | U07 | ready to be prepared |
| [U38](#u38-update-any-expression-as-the-model-argument) | update(): any expression as the model argument | N87 | none | ready to be prepared |
| [U39](#u39-two-level-ml-the-maximum-of-the-likelihood) | two-level ML: the maximum of the likelihood | N88, N89 | U23 | ready to be prepared |
| [U40](#u40-lavinspect-ordered-items) | lavInspect(): ordered items | N72, N73, N83 | U12 | ready to be prepared, partly done |
| [U41](#u41-missing--ml-sampling-weights-and-cases-without-any-observed-value) | missing = "ml": sampling weights and cases without any observed value | N115 | U02, U30 | done: in the official version |
| [U42](#u42-missing--ml-items-that-are-never-observed-together) | missing = "ml": items that are never observed together | N105, N106, N140 | none | ready to be prepared |
| [U43](#u43-several-groups-with-fixed-covariates-a-group-without-covariates) | several groups with fixed covariates: a group without covariates | N104 | U09 | ready to be prepared |
| [U44](#u44-h1missingmethod--fiml-with-several-groups) | h1.missing.method = "fiml" with several groups | N107 | none | ready to be prepared |
| [U45](#u45-messages-with-a-missing-number) | messages with a missing number | N108 | none | ready to be prepared |
| [U46](#u46-lavtestlrtamethod--exact-two-levels-and-constraints) | lavTestLRT(A.method = "exact"): two levels and constraints | N122 | none | ready to be prepared |
| [U47](#u47-lavinspect-ugamma-u-and-vcov-without-a-test-or-standard-errors) | lavInspect(): UGamma, U and vcov without a test or standard errors | N124 | none | done: in the official version |
| [U48](#u48-pml-the-difference-test-does-not-depend-on-the-parameterization) | PML: the difference test does not depend on the parameterization | N125 | none | ready to be prepared |
| [U49](#u49-fmg-tests-p-values) | FMG tests: p values | N128 | none | ready to be prepared |
| [U50](#u50-two-stage-missing-data-clusters-and-zero-coverage) | two-stage missing data: clusters and zero coverage | N123, N145 | none | ready to be prepared |
| [U51](#u51-stdov--true-and-fixed-covariates) | std.ov = TRUE and fixed covariates | N141 | none | ready to be prepared |
| [U52](#u52-lavscores-several-groups) | lavScores(): several groups | N142, N143 | none | ready to be prepared |
| [U53](#u53-missing--ml-sampling-weights-of-zero) | missing = "ml": sampling weights of zero | N144 | U41 | ready to be prepared |
| [U54](#u54-missing--ml-sampling-weights-and-clusters-the-observed-information) | missing = "ml", sampling weights and clusters: the observed information | N148 | none | ready to be prepared |
| [U55](#u55-local-sam-latent-means-and-intercepts) | local sam(): latent means and intercepts | N126, N127, N132 | U34 | done: in the official version |
| [U56](#u56-two-levels-with-ordered-items-implied-between-moments) | two levels with ordered items: implied between moments | N147 | U40 | done: in the official version |
| [U57](#u57-manlavoptionsrd-non_pd_action) | man/lavOptions.Rd: non_pd_action | N149 | none | ready to be prepared |
| [U58](#u58-satorrabentler2010-the-larger-model-at-the-moments-of-the-smaller-one) | satorra.bentler.2010: the larger model at the moments of the smaller one | N133 | U48 | done: in the official version |
| [U59](#u59-satorra2000-another-order-of-the-variables) | satorra.2000: another order of the variables | N134 | U48 | done: in the official version |
| [U60](#u60-lavtestlrt-and-lavtestwald-names-of-the-models-se--none) | lavTestLRT() and lavTestWald(): names of the models, se = "none" | N136, N166 | none | ready to be prepared |
| [U61](#u61-lavresiduals-the-units-of-the-variables) | lavResiduals(): the units of the variables | N138, N139, N165 | U54 | ready to be prepared |
| [U62](#u62-lavresiduals-two-stage-missing-data) | lavResiduals(): two-stage missing data | N155 | none | ready to be prepared |
| [U63](#u63-lavscores-ordered-data-and-estimator--wls) | lavScores(): ordered data and estimator = "WLS" | N137, N156 | U52 | ready to be prepared |
| [U64](#u64-lavpredictassemble--true-some-of-the-groups) | lavPredict(assemble = TRUE): some of the groups | N153 | none | ready to be prepared |
| [U65](#u65-iv-js-and-mgm-clusters) | IV, JS and MGM: clusters | N154 | none | ready to be prepared |
| [U66](#u66-se--none-the-same-test-statistics) | se = "none": the same test statistics | N157 | none | ready to be prepared |
| [U67](#u67-estimator--pml-with-ceqsimple--true) | estimator = "PML" with ceq.simple = TRUE | N135 | none | done: in the official version |
| [U68](#u68-local-sam-conditionalx--true-and-equal-latent-means) | local sam(): conditional.x = TRUE and equal latent means | N159, N160 | U55 | ready to be prepared |
| [U69](#u69-two-levels-with-ordered-items-means-in-the-structural-part) | two levels with ordered items: means in the structural part | N161 | U56 | done: in the official version |
| [U70](#u70-parallel--snow-the-version-of-lavaan-in-the-processes) | parallel = "snow": the version of lavaan in the processes | L12 | none | ready to be prepared |
| [U71](#u71-two-levels-a-covariate-that-is-dependent-at-the-other-level) | two levels: a covariate that is dependent at the other level | N181 | none | done: in the official version |
| [U72](#u72-sam-two-levels-with-several-groups-or-missing-data) | sam(): two levels with several groups or missing data | N163, N164, N167 | U34 | ready to be prepared |
| [U73](#u73-sam-parameters-of-both-steps) | sam(): parameters of both steps | N162, N169, N170 | U68 | ready to be prepared, partly done |
| [U74](#u74-random-numbers-in-the-arguments-of-lavaan) | random numbers in the arguments of lavaan() | N168 | none | sent: pull request 688 |
| [U75](#u75-local-sam-equal-intercepts-and-another-estimator-than-ml) | local sam(): equal intercepts and another estimator than ML | N189 | none | ready to be prepared |
| [U76](#u76-pml-test-statistic-with-numeric-items) | PML: test statistic with numeric items | N190 | U33 | ready to be prepared |
| [U77](#u77-local-sam-ordered-outcomes-with-equal-thresholds) | local sam(): ordered outcomes with equal thresholds | N191 | U75 | ready to be prepared |
| [U78](#u78-two-stage-missing-data-the-first-order-information) | two-stage missing data: the first-order information | N193 | none | ready to be prepared |
| [U79](#u79-two-levels-the-variance-of-a-covariate-with-small-units) | two levels: the variance of a covariate with small units | N195 | none | ready to be prepared |
| [U80](#u80-two-levels-the-limits-for-small-variances-of-the-saturated-model) | two levels: the limits for small variances of the saturated model | N196 | none | ready to be prepared |
| [U81](#u81-estimation-wrong-solutions-with-large-or-small-units) | estimation: wrong solutions with large or small units | N172, N173, N174 | none | ready to be prepared: ask first |
| [U82](#u82-sampling-weights-and-clusters-the-observed-information) | sampling weights and clusters: the observed information | N158 | none | sent: pull request 687 |
| [U83](#u83-rescaling-bounds-of-the-parameters) | rescaling: bounds of the parameters | N194 | none | ready to be prepared |

The findings N109, N110, N112, N119, N129, N131, N146, N151, N152, N171,
N175 to N179, N184 to N188, N192, N197, N198 and N199 are still open in the fork and
have no unit yet.

## Units

### U01 probability of a pair with a strong residual correlation

`pbinorm2()` returns NaN if the correlation is below -0.925 and a bound is
infinite; the factor scores of such cases are wrong by up to 0.7 SD.

- **Findings:** L11
- **Example:** `dev/repro/L11.R`
- **Commits:** 1. `pbinorm2()`: replace infinite bounds by 40 instead of
  exp(10)
- **Files:** R/lav_bvreg.R
- **Size:** about 10 lines
- **Needs:** none
- **Source in the fork:** pull request 13
- **State:** ready to be prepared

Draft:

> For two ordered items with a residual correlation below -0.925, the
> probability of a pair of categories was NaN if a bound is infinite (the
> lowest or the highest category), because pbivnorm() does not accept the
> value exp(10) that replaced it. The factor scores of these cases were
> wrong. The bound is now 40, where the normal distribution function is 1 in
> double precision.

### U02 FIML with sampling weights and fixed covariates

A missing pattern with a single case and a weight above 1 stops with
"incorrect number of dimensions"; with a sum of weights of at most 1, the
log-likelihood is wrong without a warning.

- **Findings:** N11
- **Example:** `dev/repro/N11.R`
- **Commits:** 1. `lav_mvn_mi_loglik_samp()`: decide with the matrix SY, not
  with the sum of the weights, whether a pattern has a single case
- **Files:** R/lav_mvnorm_missing.R
- **Size:** 3 lines
- **Needs:** none
- **Source in the fork:** pull request 19
- **State:** done: the official version has an own fix (commit d0d63eae)

Draft:

> With missing = "ml", sampling weights and fixed.x = TRUE, the size of a
> missing pattern was taken from the sum of its weights. For a pattern with
> one case this gave an error, or a wrong log-likelihood. This is corrected;
> integer weights give the same log-likelihood as replicated rows.

### U03 messages from functions that are called as get("name")(...)

The header of a warning is built from the call; if the call has no simple
name, the warning becomes the error "the condition has length > 1".

- **Findings:** N67
- **Example:** `dev/repro/N67.R`
- **Commits:** 1. `lav_msg()`: a name for every form of a call
- **Files:** R/lav_msg.R
- **Size:** 30 lines
- **Needs:** none
- **Source in the fork:** pull request 29
- **State:** ready to be prepared

Draft:

> A warning inside a function that is called through get("name")(...), an
> anonymous function or pkg::name() became an error, because the first
> element of the call is not always a single name. The name is now found for
> every form of a call.

### U04 lavPredict(): clear messages for wrong input

Empty `newdata`, a wrong `eta`, or scores that are
not available stop with technical errors.

- **Findings:** L20, L21, L22, N6
- **Example:** `dev/repro/L20.R`
- **Commits:** 1. `newdata` with empty rows (NA) or without rows; 2. `eta`
  with a wrong number of columns; 3. ordered two-level models
- **Files:** R/lav_predict.R, R/lav_data.R
- **Size:** 30 lines
- **Needs:** none
- **Source in the fork:** pull requests 10, 15, 19
- **State:** ready to be prepared
- **Done:** the official version (7c16d80c) has own fixes for L20. Leave
  them out, and write the unit for its new code

Draft:

> lavPredict() now checks its input. Rows of newdata without any observed
> value get NA (as in the data of the model) instead of the error "missing
> value where TRUE/FALSE needed". The other situations stop with a message
> that says what is wrong.

### U05 lavPredict(), two levels: the right block, and the means

The matrices of a block are taken with the number of the group; the scores of
level 2 are shifted by a constant.

- **Findings:** L10, L13, L14, L15, N17, N26
- **Example:** `dev/repro/L10.R`
- **Commits:** 1. the means of the between level; 2. the block of a group and
  a level, in the scores, `rel` and `mdist`; 3. a level without factors; 4.
  `assemble = TRUE` with `level = 2`
- **Files:** R/lav_predict.R
- **Size:** 60 lines
- **Needs:** none
- **Source in the fork:** pull requests 13, 14, 20, 22
- **State:** ready to be prepared
- **Done:** the official version (7c16d80c) has own fixes for L10, L13, L14, L15. Leave
  them out, and write the unit for its new code

Draft:

> For two-level models, lavPredict() used the model matrices of block g for
> group g. With two groups it stopped, and rel = TRUE and mdist = TRUE used
> the wrong level. The scores were also shifted by a constant if the means
> are not zero. The scores now agree with the conditional expectation given
> all the values of a cluster.

### U06 lavPredict(), ordered data: mixed items in several groups, and direct effects

The type of an item (ordered or numeric) is looked up by its position in the
first group. With `conditional.x = TRUE`, the direct effect of a covariate on
an item is ignored.

- **Findings:** L7, L8
- **Example:** `dev/repro/L7.R`
- **Commits:** 1. the type of an item by name; 2. direct effects in
  `lav_lisrel_eyetax()`
- **Files:** R/lav_predict.R, R/lav_representation_lisrel.R,
  R/lav_model_compute.R
- **Size:** 40 lines
- **Needs:** none
- **Source in the fork:** pull request 13
- **State:** ready to be prepared

Draft:

> Two problems with factor scores for ordered data: in several groups with
> different items, an ordered item could be treated as numeric (or the other
> way round), and direct effects of covariates on items were not used. The
> errors were up to 0.9 standard deviations of the factor.

### U07 labels of "group:" blocks

The labels are not matched with the values of the grouping variable: the
blocks are used in the order of the syntax, so the parameters can go to the
wrong group without a warning.

- **Findings:** N61
- **Example:** `dev/repro/N61.R`
- **Commits:** 1. match the labels with the groups, with messages for unknown
  labels; 2. numeric labels in the other functions
- **Files:** R/lav_lavaan_step01_ovnames.R, R/lav_partable.R,
  R/lav_partable_labels.R, R/lav_partable_utils.R, R/lav_test_alignment.R,
  R/lav_sam_step1.R and 14 others, man/model.syntax.Rd
- **Size:** about 260 lines
- **Needs:** none
- **Source in the fork:** pull request 32
- **State:** done: the official version has an own fix (commit c3e724c6)
- **Note:** A change of behaviour: models with blocks in another order than
  the groups in the data get other results. This has to be said clearly in the
  description.

Draft:

> If the model has blocks with "group: label", the labels were ignored, and
> the first block was used for the first group in the data. The blocks are
> now matched with the groups by their labels. If no label is a group in the
> data, the blocks are used by position, with a warning; if only some are,
> there is an error.

### U08 two levels, several groups, fixed.x = FALSE: degrees of freedom

The covariates of the groups are not all counted, so df, the p-value and RMSEA
are wrong; sometimes the chi-square too (5.20 instead of 4.05).

- **Findings:** N62
- **Example:** `dev/repro/N62.R`
- **Commits:** 1. the levels of a variable depend on its own group only
- **Files:** R/lav_partable.R, R/lav_partable_utils.R
- **Size:** about 20 lines
- **Needs:** none
- **Source in the fork:** pull request 32
- **State:** done: the official version has an own fix (commit 9d04ee18)

Draft:

> For two-level models with several groups and fixed.x = FALSE, the number
> of sample statistics was too small (6 degrees of freedom instead of 8 in
> the example). The degrees of freedom are now the sum of those of separate
> models for the groups.

### U09 conditional.x = TRUE: sampling weights and clusters

ML and MLR ignore `sampling.weights=` and `cluster=` if `conditional.x =
TRUE`, without a warning.

- **Findings:** N70
- **Example:** `dev/repro/N70.R`
- **Commits:** 1. weighted sample moments; 2. standard errors and tests with
  weights and clusters; 3. PML and the correlation structure
- **Files:** R/lav_samplestats.R, R/lav_samplestats_gamma.R, R/lav_mvreg.R,
  R/lav_model_h1_information.R, R/lav_data.R, R/lav_objective.R,
  R/lav_model_gradient_pml.R, R/lav_test_fmg.R
- **Size:** about 200 lines
- **Needs:** none
- **Source in the fork:** pull request 29
- **State:** done: the official version has an own fix (commit 5904ee09)
- **Note:** The largest of the first units; can be split in the three parts.

Draft:

> With conditional.x = TRUE, the sampling weights and the clusters were
> silently ignored for continuous data. With ML, the results are now the
> same as with conditional.x = FALSE, and integer weights are the same as
> replicated rows.

### U10 two levels, conditional.x = TRUE: covariates of both levels

Means and variances of the covariates are swapped or shifted, several groups
stop, `estimator = "MLR"` stops, and SRMR depends on the order of the
covariates.

- **Findings:** N25, N46, N47, N48, N51, N52
- **Example:** `dev/repro/N25.R`
- **Commits:** 1. one order of the covariates; 2. start values and model
  matrices by name; 3. a message for a covariate that is dependent at the
  other level; 4. robust standard errors; 5. covariates with a variance in the
  syntax
- **Files:** R/lav_start.R, R/lav_model.R, R/lav_partable.R,
  R/lav_mvreg_cluster.R, R/lav_model_h1_information.R, R/lav_model_implied.R,
  R/lav_representation_lisrel.R, R/lav_test_browne.R,
  R/lav_lavaan_step01_ovnames.R, R/xxx_lavaan.R
- **Size:** about 200 lines
- **Needs:** none
- **Source in the fork:** pull requests 24, 26
- **State:** ready to be prepared
- **Done:** the official version (0bfaa717) has own fixes for N25, N46, N47, N48, N52. Leave
  them out, and write the unit for its new code

Draft:

> In two-level models with conditional.x = TRUE and a covariate that is part
> of both levels, the sample means and variances were given to the wrong
> covariates. The estimates were wrong without a warning. The results now
> agree with conditional.x = FALSE. Robust standard errors are available
> too.

### U11 two levels, fixed.x = TRUE: a covariate that is dependent at the other level

x is a covariate at one level and a dependent variable at the other: it is
fixed at both levels, which gives wrong estimates (0.34 instead of 0.58).

- **Findings:** N57
- **Example:** `dev/repro/N57.R`
- **Commits:** 1. decide for each level whether a covariate is fixed
- **Files:** R/lav_partable.R, R/lav_partable_flat.R, R/lav_partable_vnames.R,
  R/lav_partable_utils.R, R/lav_lavaan_step01_ovnames.R, R/lav_fit_by_level.R
- **Size:** about 85 lines
- **Needs:** U10 (same functions)
- **Source in the fork:** pull request 27
- **State:** done: the official version has an own fix (commit 74a29a15)

Draft:

> A variable that is a covariate at level 2 but has a regression at level 1
> was fixed at both levels. The regression coefficient and the chi-square
> were wrong. A covariate is now fixed only at the levels where it is
> exogenous.

### U12 lavInspect() with conditional.x = TRUE and two levels

Several options stop with obscure errors; `"cov.all"` mixes residual and total
covariances.

- **Findings:** N59, N64, N65, N66
- **Example:** `dev/repro/N59.R`
- **Commits:** 1. `"data"`; 2. `"cov.all"`; 3. names per group; 4. `"gamma"`
  and `"wls.obs"`
- **Files:** R/lav_object_inspect.R, R/lav_object_inspect_sampstat.R,
  R/lav_model_compute.R, R/lav_representation_lisrel.R,
  R/lav_model_h1_information.R, R/lav_test_diff.R,
  R/lav_test_satorra_bentler.R
- **Size:** about 300 lines
- **Needs:** none
- **Source in the fork:** pull requests 27, 29
- **State:** ready to be prepared
- **Done:** the official version (7c16d80c) has own fixes for N64, and for a part of N59 and N66. Leave
  them out, and write the unit for its new code
- **Note:** The definition of "cov.all" can be questioned: make it a commit of
  its own.

Draft:

> lavInspect() now works for two-level models with conditional.x = TRUE.
> "cov.all" returns the covariance matrix of the observed and latent
> variables without conditioning on the covariates; before, the block of the
> items was conditional and the block of the factors was not.

### U13 lavPredict(): observed dependent variables

Relations between observed dependent variables and factors are ignored or
counted twice.

- **Findings:** L23, L24, L25, L26, L27
- **Example:** `dev/repro/L23.R`
- **Commits:** 1. regressions among factors are counted once; 2. numeric data:
  use the covariances and regressions of the observed dependent variables; 3.
  ordered data; 4. models without a mean structure
- **Files:** R/lav_predict.R, R/lav_predict_mdist.R,
  R/lav_representation_lisrel.R
- **Size:** about 190 lines
- **Needs:** U06
- **Source in the fork:** pull requests 16, 17
- **State:** done: the official version has own fixes (commits d0d63eae and 44b20783)

Draft:

> In models where an observed variable is regressed on a factor, or a factor
> on an observed dependent variable, lavPredict() did not use these
> relations. The scores had a larger error (RMSE of 0.85 instead of 0.40 in
> a simulation), and the standard errors were NA. For numeric data the
> scores are now the conditional expectation given all the observed
> variables.

### U14 lavPredict(): type = "yhat", "resid" and "fy"

Predictions ignore direct effects, the second level, and chains of observed
variables.

- **Findings:** N1, N2, N9, N12, N14, N15, N21, N32, N33, N42
- **Example:** `dev/repro/N1.R`
- **Commits:** 1. direct effects of covariates; 2. both levels; 3. chains of
  observed variables; 4. missing and infinite scores; 5. models without latent
  variables; 6. small probabilities; 7. casewise residuals
- **Files:** R/lav_predict.R, R/lav_representation_lisrel.R,
  R/lav_model_compute.R, R/lav_residuals_casewise.R
- **Size:** about 450 lines
- **Needs:** U05, U13
- **Source in the fork:** pull requests 18, 19, 22, 23, 24
- **State:** ready to be prepared
- **Done:** the official version (0bfaa717) has own fixes for N1, N12, N33. Leave
  them out, and write the unit for its new code
- **Note:** Two pull requests if it is too large: 1 to 3, and 4 to 7. The
  official version defines the prediction in a chain (y ~ f + w; w ~ x) with
  the observed value of w; the fork uses this definition too since the merge of
  0bfaa717. What remains of commit 3 (N15): the variance for type = "fy" if w is
  missing or ordered, and both levels.

Draft:

> The predicted values of the observed variables, given the factor scores,
> ignored a part of the model: direct effects of covariates on observed
> dependent variables, the scores of the second level, and the factors
> behind a chain of observed variables. They now follow from all the
> equations of the model.

### U15 lavPredict(method = "ML"): scores that are not determined

Factors without observed indicators get 0 instead of NA, higher-order factors
get 0, and a vague prior is informative for factors with a large variance.

- **Findings:** L9, L17, L18, N5, N24, N50
- **Example:** `dev/repro/L9.R`
- **Commits:** 1. which factors are determined; 2. higher-order factors; 3.
  the scale of the prior; 4. effects of observed variables; 5. missing
  covariates
- **Files:** R/lav_predict.R, R/lav_predict_2l.R
- **Size:** about 400 lines
- **Needs:** U13
- **Source in the fork:** pull requests 13, 15, 19, 22, 26
- **State:** ready to be prepared
- **Done:** the official version (0bfaa717) has own fixes for N24. Leave
  them out, and write the unit for its new code

Draft:

> Maximum likelihood scores do not use the distribution of the factors. A
> factor without any observed indicator now has NA instead of 0, and a
> higher-order factor gets the maximum of the likelihood given its
> lower-order factors. The scores no longer depend on the units of a factor.

### U16 lavPredict(), two levels: ML scores and standard errors

Standard errors, reliabilities and distances do not depend on the size of the
cluster; ML scores are shrunken.

- **Findings:** L16, N3, N4, N16, N60
- **Example:** `dev/repro/L16.R`
- **Commits:** 1. standard errors per cluster; 2. ML scores; 3. `rel` and
  `mdist` per cluster; 4. `conditional.x = TRUE`; 5. missing covariates
- **Files:** R/lav_predict.R, a new file R/lav_predict_2l.R,
  R/lav_object_inspect.R
- **Size:** about 1100 lines
- **Needs:** U05, U15
- **Source in the fork:** pull requests 15, 20, 27
- **State:** ready to be prepared
- **Done:** the official version (0bfaa717) has own fixes for N16. Leave
  them out, and write the unit for its new code
- **Note:** Large: discuss the new file with the maintainer first.

Draft:

> For two-level models, the precision of a score depends on the size of the
> cluster and on the missing values. The standard errors, reliabilities and
> distances now use this. The ML scores were a mixture of ML and EBM scores;
> they are now the maximum of the likelihood.

### U17 lavPredict(mdist = TRUE)

Distances are wrong or stop with missing values, ordered data, a structural
part, or models without factors; they depend on the units.

- **Findings:** L19, N8, N13, N20, N23, N36, N37, N38, N39, N49
- **Example:** `dev/repro/L19.R`
- **Commits:** 1. the covariance matrix of the scores in models with a
  structural part; 2. missing values; 3. independent of the units; 4. models
  without factors; 5. ordered data: improbable patterns, the same definition
  as for numeric data
- **Files:** R/lav_predict.R, R/lav_predict_mdist.R
- **Size:** about 600 lines
- **Needs:** U13, U15
- **Source in the fork:** pull requests 15, 19, 20, 22, 23, 24, 26
- **State:** ready to be prepared
- **Done:** the official version (7c16d80c) has own fixes for L19, N13, N20, N23, N38. Leave
  them out, and write the unit for its new code

Draft:

> The squared Mahalanobis distances now have the mean that a chi-square
> distribution predicts (the number of dimensions) also for cases with
> missing values and for ordered data, and they do not change if a variable
> is multiplied by a constant.

### U18 lavPredict(): fsm, rel and standard errors

The factor score matrix has no columns for some variables; `rel` is
conditional on the covariates; standard errors are NA for items with a small
variance.

- **Findings:** N34, N35, N40, N41, N43
- **Example:** `dev/repro/N34.R`
- **Commits:** 1. a column for every observed variable; 2. marginal
  reliabilities; 3. small variances; 4. needless warnings
- **Files:** R/lav_predict.R
- **Size:** about 90 lines
- **Needs:** U13
- **Source in the fork:** pull requests 23, 24
- **State:** ready to be prepared

Draft:

> With fsm = TRUE, the scores can now be computed from the returned matrix
> for every model. rel = TRUE with conditional.x = TRUE returns the same
> reliabilities as with conditional.x = FALSE.

### U19 composites: estimation and implied moments

Composites with very different units do not converge or converge to a wrong
solution; composites at level 2 stop; the mean of a composite in a chain is
shifted.

- **Findings:** N29, N31, N44, N45, N101, N102
- **Example:** `dev/repro/N29.R`
- **Commits:** 1. loadings and implied moments that do not depend on the
  units; 2. chains; 3. level 2; 4. the rescaled metric; 5. fixed covariances
  after rescaling; 6. a single ordered indicator
- **Files:** R/lav_representation_lisrel.R, R/lav_rescale.R, R/lav_start.R,
  R/lav_lavaan_step08_start.R, R/lav_lavaan_step11_optim.R, R/xxx_lavaan.R
- **Size:** about 220 lines
- **Needs:** none
- **Source in the fork:** pull requests 23, 24
- **State:** ready to be prepared

Draft:

> Models with composites (<~) now give the same fit if an indicator is
> measured in other units. Before, the model did not converge, or it
> converged to a solution with a larger chi-square (39.5 instead of 6.6 in
> the example). Composites at level 2 are possible.

### U20 lavPredict(): composites

Scores of a composite with ordered indicators ignore its own indicators; the
prediction of its indicators is their mean.

- **Findings:** N19, N30
- **Example:** `dev/repro/N19.R`
- **Commits:** 1. ordered indicators; 2. predicted values of the indicators
- **Files:** R/lav_predict.R, a new file R/lav_predict_comp.R,
  R/lav_representation_lisrel.R
- **Size:** about 1400 lines
- **Needs:** U14, U19
- **Source in the fork:** pull requests 22, 23
- **State:** ready to be prepared
- **Note:** Large for a rare model: ask first whether it is wanted.

Draft:

> For a composite with ordered indicators, the score was computed from the
> other variables only. It is now the expected value of the composite given
> all the ordered variables. The correlation with the true value increases
> from 0.78 to 0.97 in the example.

### U21 estimator = "MML": the likelihood

Direct effects of covariates are exactly 0, observed dependent variables keep
their start values, `logLik()` is the normal likelihood of the category codes,
and models that converged are reported as not converged.

- **Findings:** N10, N18, N27, N28, N53
- **Example:** `dev/repro/N10.R`
- **Commits:** 1. `logLik()`, `AIC()`, `BIC()`; 2. the scale of the objective
  function; 3. direct effects; 4. observed dependent variables; 5. numeric
  indicators without quadrature
- **Files:** R/lav_model_lik.R, R/lav_model_gradient_mml.R,
  R/lav_model_gradient.R, R/lav_model_loglik.R, R/lav_model_estimate.R,
  R/lav_objective.R, R/lav_model_objective.R, R/lav_lavaan_step10_cache.R,
  R/lav_object_methods.R, R/lav_representation_lisrel.R
- **Size:** about 700 lines
- **Needs:** U06
- **Source in the fork:** pull request 25
- **State:** ready to be prepared
- **Note:** Commits 1 and 2 are small and can go first.

Draft:

> estimator = "MML" ignored a part of the model. The marginal likelihood is
> now computed for all the relations between the observed variables, the
> covariates and the factors. With numeric indicators only, the results are
> those of ML; with ordered indicators, the log-likelihood agrees with
> numerical integration.

### U22 estimator = "MML": weights, options, score tests, convergence

`sampling.weights`, `se = "first.order"` and `information=` are silently
ignored; `modindices()` stops; models with correlated factors often do not
converge.

- **Findings:** N54, N55, N56, N68, N69, N103
- **Example:** `dev/repro/N54.R`
- **Commits:** 1. sampling weights; 2. the options for the information; 3.
  score tests and `modindices()`; 4. convergence; 5. `N` in the standard
  errors
- **Files:** R/lav_model_lik.R, R/lav_model_gradient_mml.R, R/lav_options.R,
  R/lav_options_estimator.R, R/lav_options_se.R, R/lav_test_score.R,
  R/lav_modification.R, R/lav_model_estimate.R, R/lav_model_vcov.R and others
- **Size:** about 750 lines
- **Needs:** U21
- **Source in the fork:** pull requests 28, 29
- **State:** ready to be prepared

Draft:

> Options that estimator = "MML" ignored without a message are now used:
> sampling weights, the type of information, and first-order standard
> errors. lavTestScore() and modindices() work, and models with correlated
> factors converge.

### U23 fit per level: the chi-square of a single level

The chi-square of one level depends on the way the model is written (7.1 or
10.3 for the same model).

- **Findings:** N63
- **Example:** `dev/repro/N63.R`
- **Commits:** 1. a likelihood ratio test for the level: both models are
  fitted with the other level saturated
- **Files:** R/lav_fit_by_level.R, R/lav_partable_vnames.R, man/fitMeasures.Rd
- **Size:** about 270 lines
- **Needs:** U08
- **Source in the fork:** pull request 32
- **State:** ready to be prepared
- **Note:** The chi-square of a level can change a little also for other
  models (for example from 1.363 to 1.211).

Draft:

> The fit measures per level compare the model with one where the other
> level is saturated. The statistic depended on the way the covariates are
> written. It is now a likelihood ratio statistic: the difference between
> the model with the other level saturated and the model with both levels
> saturated.

### U24 lavPredict(method = "EAP"): accuracy

With the default number of nodes, the error is 0.04 SD for four or more
factors, and 0.24 SD with loadings above 0.99.

- **Findings:** N7
- **Example:** `dev/repro/N7.R`
- **Commits:** 1. choose the nodes for each response pattern
- **Files:** R/lav_predict.R, man/lavPredict.Rd
- **Size:** about 430 lines
- **Needs:** U28
- **Source in the fork:** pull request 21
- **State:** ready to be prepared
- **Note:** The code uses the functions of U28. Without U28 it has to be
  written again for the old functions.

Draft:

> The nodes for the EAP scores were centred at the mode with a fixed number
> of points. The number and the position are now chosen for each response
> pattern, so that the errors in these examples are 0.001 to 0.003 standard
> deviations.

### U25 lavPredict(method = "ML"), ordered data: infinite scores

For extreme response patterns (all items in the highest category), the maximum
of the likelihood is at infinity. The official version returns an arbitrary
finite number.

- **Findings:** L4, L5, N22
- **Example:** `dev/repro/L4.R`
- **Commits:** 1. find the directions without a maximum; 2. predictions for
  infinite scores
- **Files:** R/lav_predict.R, man/lavPredict.Rd
- **Size:** about 450 lines
- **Needs:** an answer to the question; U28
- **Source in the fork:** pull requests 10, 22
- **State:** waits for the user (question first)
- **Note:** A change of a definition: issue first, a pull request only after
  an answer.

Draft:

> **Question for an issue.** For a response pattern where all the items are
> in the highest (or lowest) category, the ML score is not finite.
> lavPredict(method = "ML") returns the point where the optimizer stops, for
> example 6.4, which depends on the start values and on the tolerance. Would
> you prefer Inf and -Inf (and NA if the direction is not determined), a
> finite value with a warning, or the current behaviour?

### U26 lavPredict(transform = TRUE)

The transformed scores depend on the way the same model is written, for
example a covariate as a regression or as a factor with one indicator
(differences of up to 1.4).

- **Findings:** N58
- **Example:** `dev/repro/N58.R`
- **Commits:** 1. transform the scores given the covariates
- **Files:** R/lav_predict.R, R/lav_predict_2l.R, man/lavPredict.Rd
- **Size:** about 270 lines
- **Needs:** an answer to the question; U13, U16
- **Source in the fork:** pull request 27
- **State:** waits for the user (question first)
- **Done:** the official version (7c16d80c) has a fix for the variance of a covariate in the
  syntax. The scores still depend on conditional.x
- **Note:** A change of a definition: issue first, a pull request only after
  an answer.

Draft:

> **Question for an issue.** transform = TRUE gives scores with the
> model-implied covariance matrix of the factors. In a model with
> covariates, the result depends on the way the model is written. Should the
> transformation be conditional on the covariates, so that the mean and the
> covariance matrix of the scores given x are those of the model?

### U27 speed: missing = "ml"

The objective function, its gradient and the EM algorithm loop over the
missing patterns separately.

- **Findings:** E4, E5
- **Example:** `dev/repro/E4.R`
- **Commits:** 1. one pass over the patterns for the function and the
  gradient; 2. the E-step for all patterns
- **Files:** R/lav_model_estimate.R, R/lav_model_gradient.R,
  R/lav_model_objective.R, R/lav_mvnorm_missing.R, R/lav_mvnorm_missing_h1.R,
  R/lav_objective.R
- **Size:** about 250 lines
- **Needs:** U02
- **Source in the fork:** pull request 4
- **State:** ready to be prepared

Draft:

> The quantities that the objective function and the gradient share are
> computed once for each missing pattern. The number of iterations can
> change a little, because the rounding errors are different; the largest
> relative difference of the results was 6e-6 in 30 models. A factor model
> with 30 items and 10% missing values needs 1.4 s instead of 4.9 s.

### U28 speed: factor scores for ordered data

`lavPredict()` calls `optim()` for every response pattern, and evaluates all
the items in every node for EAP scores.

- **Findings:** E6, E7, L1, L3, L6, N111, N120, N121, N150
- **Example:** `dev/repro/E6.R`
- **Commits:** 1. `optim_method = "newton"` for all patterns at once, and a clear
  message for an unknown method; 2. EAP scores; 3. residual covariances, pairs;
  4. residual covariances, three or more ordered items; 5. `parallel=`
- **Files:** R/lav_predict.R, the new file `lav_predict_newton.R` in `R/`,
  man/lavPredict.Rd
- **Size:** about 1000 lines, and a script with tests
- **Needs:** none
- **Source in the fork:** pull requests 5, 7, 10, 13, 52
- **State:** done: merged into the official version (commit 17543b91), with the
  default "bfgs". The branch `upstream-u28-newton` is settled. N111 still shows
  there with "bfgs"
- **Note:** The maintainer has seen the first version of the five commits and wants
  a pull request. It addresses the remarks: five commits, and one
  with tests. The default stays "bfgs"; the accuracy of the EAP scores (U24) and
  infinite ML scores (U25) are not a part of it.

The description is in the pull request.

### U29 speed: modindices()

Full matrix products with a Jacobian that is mostly zero; the DESCRIPTION file
is read for every call.

- **Findings:** E9, E10
- **Example:** `dev/repro/E9.R`
- **Commits:** 1. products with the nonzero columns only; 2. loadings block by
  block; 3. the version is read once
- **Files:** R/lav_matrix.R, R/lav_model_information.R, R/lav_model_vcov.R,
  R/lav_modification.R, R/lav_samplestats_igamma.R,
  R/lav_object_check_version.R
- **Size:** about 140 lines
- **Needs:** none
- **Source in the fork:** pull requests 8, 9
- **State:** ready to be prepared

Draft:

> modindices() multiplies matrices that are mostly zero. The products now
> use only the nonzero elements. The results agree with the current ones
> (tolerance 1e-8, 36 types of models). For 60 items with estimator = "MLR",
> it needs 2.2 s instead of 6.0 s.

### U30 sampling weights and clusters: Gamma and the robust tests

Several robust tests ignore the sampling weights or the clusters, or use them
only in a part of the computation.

- **Findings:** N75, N76, N77, N78
- **Example:** `dev/repro/N76.R`
- **Commits:** 1. tests based on Gamma do not depend on the default `se=`; 2.
  `likelihood = "wishart"`; 3. FIML with clusters; 4. `correlation = TRUE`
- **Files:** R/lav_options.R, R/lav_samplestats_gamma.R, R/lav_test.R,
  R/lav_test_fmg.R, R/lav_test_utils.R, R/lav_mvnorm_h1.R,
  R/lav_model_h1_information.R, R/lav_samplestats.R, R/lav_data.R
- **Size:** about 200 lines
- **Needs:** U09
- **Source in the fork:** pull request 39
- **State:** ready to be prepared
- **Done:** the official version (0bfaa717) has own fixes for N77. Leave
  them out, and write the unit for its new code

Draft:

> With integer sampling weights (sampling.weights.type = "frequency"), the
> robust tests are now the same as with replicated rows. The clusters are
> used in Gamma with missing = "ml" too.

### U31 two-level ML: U and Gamma on the same scale

For two-level models, U is expressed per cluster and Gamma per observation, so
that everything that is based on U Gamma is wrong.

- **Findings:** N71, N116
- **Example:** `dev/repro/N71.R`
- **Commits:** 1. the units of U and Gamma; 2. `start =` a fitted model matches
  the levels
- **Files:** R/lav_test_satorra_bentler.R, R/lav_test_diff.R, R/lav_test_fmg.R,
  R/lav_test_utils.R, R/lav_samplestats_gamma.R, R/lav_model_h1_information.R,
  R/lav_start.R
- **Size:** about 130 lines
- **Needs:** U10, U12
- **Source in the fork:** pull request 39
- **State:** ready to be prepared
- **Done:** the official version has own fixes for N116 (0bfaa717) and for the
  difference test of N71 (37e7ce96). Only the scale of `lavInspect(, "ugamma")` is left

Draft:

> For two-level models, lavTestLRT(method = "satorra.2000") and lavInspect(,
> "ugamma") combined matrices with different units (clusters and
> observations). The trace of U Gamma divided by the degrees of freedom is
> now the scaling factor of the Yuan-Bentler test.

### U32 lavTestLRT(method = "satorra.bentler.2010") with conditional.x = TRUE

The extended model contains regressions of the covariates, which stop.

- **Findings:** N79
- **Example:** `dev/repro/N79.R`
- **Commits:** one
- **Files:** R/lav_test_diff.R
- **Size:** about 5 lines
- **Needs:** none
- **Source in the fork:** pull request 39
- **State:** done: the official version has an own fix (commit d0d63eae)

Draft:

> The parameter table of the extended model no longer contains regressions of
> the exogenous covariates if conditional.x = TRUE.

### U33 estimator = "PML": weights, missing values, covariates in the test

The gradient ignores the sampling weights for pairs of numeric variables, and
the test statistic depends on the origin of the covariates.

- **Findings:** N80, N90, N117, N118
- **Example:** `dev/repro/N90.R`
- **Commits:** 1. weights for numeric pairs; 2. casewise scores with missing
  values; 3. weights with "available.cases"; 4. slopes in the test statistic
- **Files:** R/lav_model_gradient_pml.R, R/lav_bvmix.R,
  R/lav_lavaan_step10_cache.R, R/lav_pml_plrt.R, R/lav_pml_plrt2.R
- **Size:** about 60 lines
- **Needs:** U09
- **Source in the fork:** pull request 39
- **State:** ready to be prepared
- **Done:** the official version (7c16d80c) has own fixes for N80, N117, N118. Leave
  them out, and write the unit for its new code
- **Note:** N119 (the variance formula of the test) is not part of it: ask
  first.

Draft:

> The saturated model that is evaluated at the moments under H0 had slopes of
> zero, so that the test statistic changed with the origin of the covariates.
> With sampling weights, the gradient is now the one of the weighted
> objective function.

### U34 sam(): covariates with a nonzero mean, two levels, Yuan-Chan test

With a mean structure and covariates with a nonzero mean, the global approach
gives wrong regression coefficients, and the local one wrong twostep standard
errors.

- **Findings:** N74, N82, N113, N114
- **Example:** `dev/repro/N82.R`
- **Commits:** 1. equality constraints in the Yuan-Chan test; 2. intercepts in
  step 2 of the global approach; 3. standard errors of the local approach; 4.
  two levels with `conditional.x = TRUE`
- **Files:** R/lav_sam_step0.R, R/lav_sam_step2.R, R/lav_sam_step2_se.R,
  R/lav_sam_utils.R, R/lav_partable_subset.R
- **Size:** about 310 lines
- **Needs:** none
- **Source in the fork:** pull request 40
- **State:** ready to be prepared
- **Done:** the official version (7c16d80c) has own fixes for N74, N82, N113. Leave
  them out, and write the unit for its new code

Draft:

> In step 1, the latent means are zero, but the joint model implies other
> means if a covariate has a nonzero mean. The intercepts of the items are
> now estimated again in step 2 of the global approach. The results no longer
> depend on the origin of the covariates.

### U35 sam(): standard errors with sampling weights and clusters

The standard errors ignore the sampling weights, and with missing values also
the clusters.

- **Findings:** N81
- **Example:** `dev/repro/N81.R`
- **Commits:** one
- **Files:** R/lav_sam_step0.R, R/lav_sam_step1_local.R, R/lav_sam_step2.R,
  R/lav_sam_utils.R, R/xxx_sam.R
- **Size:** about 130 lines
- **Needs:** U30, U34
- **Source in the fork:** pull request 40
- **State:** ready to be prepared

Draft:

> With sampling weights, sam() now uses a weighted Gamma matrix, and
> "twostep.robust" instead of "twostep". In simulations, the standard errors
> were 25 to 35% too small.

### U36 a ~~ b and b ~~ a are the same parameter

In the second block, a covariance that is written in another order than the
default one is added twice.

- **Findings:** N84
- **Example:** `dev/repro/N84.R`
- **Commits:** one
- **Files:** R/lav_partable_flat.R
- **Size:** about 20 lines
- **Needs:** none
- **Source in the fork:** pull request 40
- **State:** ready to be prepared

Draft:

> Duplicated rows of the parameter table are now also found if the two
> variables of a covariance are in another order. Until now, a covariance
> could be in the model twice, and a fixed value was ignored.

### U37 the order of the groups in lists of data sets and in sample statistics

lavaanList() assumes that the groups have the same order in all the data sets,
and the names of sample statistics are ignored.

- **Findings:** N85, N86
- **Example:** `dev/repro/N85.R`
- **Commits:** 1. lavaanList(); 2. named sample statistics
- **Files:** R/xxx_lavaanList.R, R/lav_lavaanList_methods.R,
  R/lav_lavaan_step01_ovnames.R, R/lav_data.R, R/xxx_lavaan.R
- **Size:** about 180 lines
- **Needs:** U07
- **Source in the fork:** pull request 40
- **State:** ready to be prepared

Draft:

> lavaanList() now uses the order of the groups in the first data set for all
> the data sets. Named sample statistics (sample.cov, sample.nobs, ...) are
> matched with the groups by name.

### U38 update(): any expression as the model argument

update() stops, or loses options, if the model is not a string or the name of a
variable.

- **Findings:** N87
- **Example:** `dev/repro/N87.R`
- **Commits:** one
- **Files:** R/lav_object_methods.R
- **Size:** about 40 lines
- **Needs:** none
- **Source in the fork:** pull request 40
- **State:** ready to be prepared

Draft:

> The model argument is now evaluated in the environment of the caller, so
> that paste0(), list elements, and calls inside functions work.

### U39 two-level ML: the maximum of the likelihood

A level that is saturated is fixed at the values of the saturated model, which
is not the maximum of the likelihood if there is a model for the other level.
With nearly singular data, the saturated model itself is not at its maximum.

- **Findings:** N88, N89
- **Example:** `dev/repro/N89.R`
- **Commits:** 1. a saturated level: h1 values only as start values; 2. the
  last step of the EM algorithm of the saturated model
- **Files:** R/lav_model_estimate.R, R/lav_lavaan_step11_optim.R,
  R/lav_mvnorm_cluster.R, R/lav_mvnorm_cluster_missing.R
- **Size:** about 320 lines
- **Needs:** U23
- **Source in the fork:** pull request 43
- **State:** ready to be prepared
- **Note:** Changes default results: mention it first. In the fork,
  `lav_fit_by_level.R` was simplified after this change.

Draft:

> optim.fix.saturated = TRUE (the default) kept the parameters of a saturated
> level at their h1 values. The estimates of one level depend on the model
> for the other level, so that this was not the ML solution, and difference
> tests could be negative. The h1 values are now start values; they stay
> fixed only if all the levels are saturated.

### U40 lavInspect(): ordered items

Several matrices of `lavInspect()` are wrong or not available for ordered
items.

- **Findings:** N72, N73, N83
- **Example:** `dev/repro/N83.R`
- **Commits:** 1. "cov.all": scaling factors; 2. "h1.information"; 3. two
  levels: "sampstat", "resid", `lavResiduals()`
- **Files:** R/lav_representation_lisrel.R, R/lav_object_inspect.R,
  R/lav_object_inspect_sampstat.R, R/lav_residuals.R, R/lav_model_wls_2l_cat.R,
  R/lav_samplestats_wls_2l_cat.R
- **Size:** about 370 lines
- **Needs:** U12
- **Source in the fork:** pull request 43
- **State:** ready to be prepared
- **Done:** the official version (7c16d80c) has own fixes for N83. Leave
  them out, and write the unit for its new code

Draft:

> The covariances of the ordered items with the latent variables in
> lavInspect(, "cov.all") are now multiplied with the scaling factors. For
> two-level models with ordered items, the sample statistics and the
> residuals are available.

### U41 missing = "ml": sampling weights and cases without any observed value

The weights of cases without any observed value are included in the sample
size, which gives wrong estimates, even if all the weights are 1.

- **Findings:** N115
- **Example:** `dev/repro/N115.R`
- **Commits:** one
- **Files:** R/lav_data.R, R/lav_data_update.R, R/lav_samplestats.R,
  R/lav_samplestats_gamma.R, R/lav_mvnorm_missing.R, R/lav_mvreg_missing.R,
  R/lav_scores.R, R/lav_model_information.R
- **Size:** about 180 lines
- **Needs:** U02, U30
- **Source in the fork:** pull request 44
- **State:** done: the official version has an own fix (commit ee81c697)

Draft:

> Cases without any observed value are still part of the data, but they are
> not used. Their sampling weights were included in the sample size, so that
> the estimates were wrong. The results are now the same as without these
> cases.

### U42 missing = "ml": items that are never observed together

The chi-square is wrong with "ml.x", several groups stop, and the saturated
model does not always reach its maximum.

- **Findings:** N105, N106, N140
- **Example:** `dev/repro/N105.R`
- **Commits:** 1. several groups; 2. "ml.x"; 3. the maximum of the saturated
  model
- **Files:** R/lav_mvnorm_missing_h1.R, R/lav_h1_implied.R,
  R/lav_data_patterns.R, R/lav_test.R, R/lav_data_update.R, R/lav_samplestats.R
- **Size:** about 140 lines
- **Needs:** none
- **Source in the fork:** pull request 44
- **State:** ready to be prepared
- **Note:** N146 (degrees of freedom) is not part of it: ask first.

Draft:

> If two variables are never observed together, the chi-square is now
> computed from the loglikelihoods for "ml.x" and for several groups too, and
> the EM estimates are used if their loglikelihood is larger.

### U43 several groups with fixed covariates: a group without covariates

An option is changed inside the loop over the groups, so that the results
depend on the order of the groups.

- **Findings:** N104
- **Example:** `dev/repro/N104.R`
- **Commits:** one
- **Files:** R/lav_samplestats.R, R/lav_data.R, R/lav_residuals.R
- **Size:** about 90 lines
- **Needs:** U09
- **Source in the fork:** pull request 44
- **State:** ready to be prepared

Draft:

> If the first group had no covariates, the covariates of the other groups
> were not treated as fixed. The loglikelihood no longer depends on the order
> of the groups, and conditional.x = TRUE works.

### U44 h1.missing.method = "fiml" with several groups

The saturated model of all the groups together is used for every group.

- **Findings:** N107
- **Example:** `dev/repro/N107.R`
- **Commits:** one
- **Files:** R/lav_h1_implied.R, R/lav_data_update.R, R/lav_samplestats.R
- **Size:** about 70 lines
- **Needs:** none
- **Source in the fork:** pull request 44
- **State:** ready to be prepared
- **Note:** Needs the helper functions that select one group (also part of
  U42).

Draft:

> The saturated two-level model is now fitted to the data of one group at a
> time.

### U45 messages with a missing number

Some messages do not show the number that they announce, or stop themselves.

- **Findings:** N108
- **Example:** `dev/repro/N108.R`
- **Commits:** one
- **Files:** R/lav_samplestats.R, R/lav_syntax.R, R/lav_tables.R
- **Size:** about 30 lines
- **Needs:** none
- **Source in the fork:** pull request 44
- **State:** ready to be prepared

Draft:

> Some calls of gettextf() had arguments, but no placeholders.

### U46 lavTestLRT(A.method = "exact"): two levels and constraints

The parameters of the two models are matched by group only, so that the test
stops for two levels. For one level, a constraint of H0 can be dropped, and
constraints with `ceq.simple` are ignored.

- **Findings:** N122
- **Example:** `dev/repro/N122.R`
- **Commits:** one
- **Files:** R/lav_test_diff.R, man/lavTestLRT.Rd
- **Size:** about 270 lines
- **Needs:** none
- **Source in the fork:** pull request 56
- **State:** ready to be prepared

Draft:

> The function that describes the restrictions of H0 matches the parameters
> by block now. If a fixed parameter of H1 is free in H0, "delta" is used,
> with a warning.

### U47 lavInspect(): UGamma, U and vcov without a test or standard errors

`lavInspect(fit, "ugamma")` stops with test = "none", and the `vcov` keywords
stop with an obscure message with se = "none".

- **Findings:** N124
- **Example:** `dev/repro/N124.R`
- **Commits:** one
- **Files:** R/lav_object_inspect.R
- **Size:** about 30 lines
- **Needs:** none
- **Source in the fork:** pull request 56
- **State:** done: the official version has an own fix (commit d0d63eae)

Draft:

> These matrices do not depend on a test statistic, so that they are now
> computed without one.

### U48 PML: the difference test does not depend on the parameterization

The test depends on how the larger model is written (which loading is fixed, a
fixed variance, the order of the variables), and it can be negative.

- **Findings:** N125
- **Example:** `dev/repro/N125.R`
- **Commits:** 1. H1 at the implied statistics of H0, order of the variables;
  2. the Hessian with respect to the implied statistics
- **Files:** R/lav_pml_test_plrt.R, R/lav_test_diff.R, R/lav_partable_merge.R,
  R/lav_model_gradient.R
- **Size:** about 170 lines
- **Needs:** none
- **Source in the fork:** pull request 56, 58
- **State:** ready to be prepared
- **Note:** Changes all the PML difference tests: ask first. They change a
  little if H0 fits, more if it does not. The formula itself (N119) is the
  same.

Draft:

> lavTestLRT() for PML evaluates the matrices of H1 at the estimates of H0.
> The gradient is not zero there, so that the Hessian of the parameters
> depends on the parameterization of H1. With the Hessian of the implied
> statistics (and both Jacobians at the same point), all the ways to write H1
> give the same test.

### U49 FMG tests: p values

The p values are computed with `integrate()`, which stops or is wrong if there
are few eigenvalues.

- **Findings:** N128
- **Example:** `dev/repro/N128.R`
- **Commits:** one
- **Files:** R/lav_test_fmg.R
- **Size:** about 150 lines
- **Needs:** none
- **Source in the fork:** pull request 56
- **State:** ready to be prepared
- **Note:** The function `lav_test_fmg_imhof()` has another name and arguments.

Draft:

> The p value of a weighted sum of chi-squares is now computed with a plain
> sum over a path through the saddle point. The error is at most 4e-13 in the
> cases with an exact formula.

### U50 two-stage missing data: clusters and zero coverage

`missing = "robust.two.stage"` ignores the clusters for the least-squares
estimators. If two variables are never observed together, an arbitrary
covariance is used as data.

- **Findings:** N123, N145
- **Example:** `dev/repro/N123.R`
- **Commits:** 1. clusters; 2. the warning about zero coverage
- **Files:** R/lav_options.R, R/lav_samplestats.R, R/lav_mvnorm_missing_h1.R,
  man/lavOptions.Rd
- **Size:** about 50 lines
- **Needs:** none
- **Source in the fork:** pull request 55
- **State:** ready to be prepared

Draft:

> The two-stage covariance matrix of the EM moments now uses the clusters for
> all the estimators. missing = "two.stage" ignores them, now with a warning.

### U51 std.ov = TRUE and fixed covariates

Only one of the two copies of the covariates is standardized, so that logLik,
AIC and BIC are wrong.

- **Findings:** N141
- **Example:** `dev/repro/N141.R`
- **Commits:** one
- **Files:** R/lav_data.R, man/lavOptions.Rd
- **Size:** about 10 lines
- **Needs:** none
- **Source in the fork:** pull request 55
- **State:** ready to be prepared

Draft:

> The covariates have the same units in both copies of the data now.

### U52 lavScores(): several groups

`lavScores()` stops, or gives wrong rows, for some of the groups, and for
ordered data with several groups or deleted cases.

- **Findings:** N142, N143
- **Example:** `dev/repro/N142.R`
- **Commits:** 1. some of the groups; 2. ordered data
- **Files:** R/lav_scores.R, R/lav_data.R, R/lav_vcov_hc.R,
  R/lav_bootstrap_ij.R, man/lav_scores.Rd
- **Size:** about 35 lines
- **Needs:** none
- **Source in the fork:** pull request 55
- **State:** ready to be prepared
- **Note:** the WLS scores themselves (N137) are U63.

Draft:

> The rows of the scores are now the cases of the selected groups, in the
> order of the data.

### U53 missing = "ml": sampling weights of zero

The estimation stops if all the cases of a missing pattern have a weight of
zero.

- **Findings:** N144
- **Example:** `dev/repro/N144.R`
- **Commits:** one
- **Files:** R/lav_data.R, R/lav_data_patterns.R, R/lav_data_update.R,
  R/lav_mvnorm_missing_h1.R, R/lav_mvreg_missing.R, R/lav_samplestats.R
- **Size:** about 40 lines
- **Needs:** U41
- **Source in the fork:** pull request 55
- **State:** ready to be prepared

Draft:

> Cases with a weight of zero now give the same results as deleted cases.

### U54 missing = "ml", sampling weights and clusters: the observed information

With both, the default is the expected information. The residuals of the means
have a standard error of zero.

- **Findings:** N148
- **Example:** `dev/repro/N148.R`
- **Commits:** 1. the default information; 2. residuals of zero in large units
- **Files:** R/lav_options.R, R/lav_residuals.R
- **Size:** about 90 lines
- **Needs:** none
- **Source in the fork:** pull request 55
- **State:** ready to be prepared
- **Note:** Changes default standard errors: mention it first. After U82, only the
  residuals remain: U82 also changes the default information for missing = "ml".

Draft:

> The manual says that the default is the observed information with sampling
> weights. This was not the case with weights and clusters together.

### U55 local sam(): latent means and intercepts

With `f ~ 0*1` in the model, the slopes of covariates with a mean are wrong.
The intercepts of the indicators are those of step 1, so that the model does
not reproduce the sample means.

- **Findings:** N126, N127, N132
- **Example:** `dev/repro/N127.R`
- **Commits:** 1. fixed intercepts of the factors; 2. constraints on the
  intercepts of observed variables; 3. ordered and continuous variables; 4.
  intercepts of the indicators
- **Files:** R/lav_sam_step2_int.R (new), R/lav_sam_step1_local.R,
  R/lav_sam_step2.R, R/lav_sam_step2_se.R, R/xxx_sam.R, man/sam.Rd
- **Size:** about 960 lines
- **Needs:** U34
- **Source in the fork:** pull request 57
- **State:** done: the official version has own fixes (commits d0d63eae, 1588f16c and 02ad5015)
- **Note:** Large; ask first which intercepts local sam() should report.

Draft:

> If the measurement model does not identify the mean of a factor, a fixed
> intercept is only a choice of the origin. It is no longer a restriction in
> the second step, and the intercepts of the indicators are computed after
> the second step.

### U56 two levels with ordered items: implied between moments

The implied moments of the between level have another scale than the sample
statistics.

- **Findings:** N147
- **Example:** `dev/repro/N147.R`
- **Commits:** one
- **Files:** R/lav_model_utils.R, R/lav_model_wls_2l_cat.R
- **Size:** about 25 lines
- **Needs:** U40
- **Source in the fork:** pull request 57
- **State:** done: the official version has an own fix (commit d0d63eae)

Draft:

> The scaling factors of the within level are now used for both levels. The
> estimates and tests do not change.

### U57 man/lavOptions.Rd: non_pd_action

The manual gives another default than the code.

- **Findings:** N149
- **Commits:** one
- **Files:** man/lavOptions.Rd
- **Size:** about 6 lines
- **Needs:** none
- **Source in the fork:** pull request 55
- **State:** ready to be prepared

Draft:

> The default of non_pd_action is "warn".

### U58 satorra.bentler.2010: the larger model at the moments of the smaller one

The difference test depends on how the larger model is written, and it can be
negative.

- **Findings:** N133
- **Example:** `dev/repro/N133.R`
- **Commits:** one
- **Files:** R/lav_test_diff.R, R/lav_pml_test_plrt.R, man/lavTestLRT.Rd
- **Size:** about 125 lines
- **Needs:** U48
- **Source in the fork:** pull request 64
- **State:** done: the official version has own fixes (commits e59cf1da and 37e7ce96)
- **Note:** N171 (MLR, the same parameters) is not part of it: ask.

Draft:

> The method evaluates the larger model at the estimates of the smaller one.
> The estimates were copied by parameter name, which is wrong if the models
> have other parameters (a fixed variance instead of a fixed loading). Now
> the parameter values are used that give the implied moments of the smaller
> model.

### U59 satorra.2000: another order of the variables

The difference test is wrong if the observed variables have another order in
the two models.

- **Findings:** N134
- **Example:** `dev/repro/N134.R`
- **Commits:** one
- **Files:** R/lav_test_diff.R
- **Size:** about 10 lines
- **Needs:** U48
- **Source in the fork:** pull request 64
- **State:** done: the official version has own fixes (commits e59cf1da and 37e7ce96)

Draft:

> The rows of the two Jacobians are now matched by name. Example: 7.68 for
> both orders; before 7.68 and 4.86.

### U60 lavTestLRT() and lavTestWald(): names of the models, se = "none"

`lavTestLRT()` stops if a model is a long expression, and `lavTestWald()` has
an obscure error if there are no standard errors.

- **Findings:** N136, N166
- **Example:** `dev/repro/N166.R`
- **Commits:** 1. the names of the models; 2. the message
- **Files:** R/lav_test_LRT.R, R/lav_test_net.R, R/lav_object_methods.R,
  R/lav_test_Wald.R
- **Size:** about 25 lines
- **Needs:** none
- **Source in the fork:** pull request 64
- **State:** ready to be prepared

Draft:

> A model that is given as a long expression now has a short name, also in
> anova() and lavTestNET().

### U61 lavResiduals(): the units of the variables

The z values, the SRMR and the CRMR change if the variables have other units,
because of fixed limits.

- **Findings:** N138, N139, N165
- **Example:** `dev/repro/N139.R`
- **Commits:** 1. limits for small residuals; 2. statistics with a small
  information; 3. the generalized inverse
- **Files:** R/lav_residuals.R, R/lav_model_h1_information.R,
  R/lav_model_information.R, R/lav_object_summary.R
- **Size:** about 130 lines
- **Needs:** U54
- **Source in the fork:** pull request 64
- **State:** ready to be prepared
- **Note:** z values of residuals below 1e-4 change (they were almost zero).

Draft:

> Residuals below 1e-5 were set to zero, and statistics with a relatively
> small information were treated as fixed. All the limits are now relative to
> the units of the variables.

### U62 lavResiduals(): two-stage missing data

`lavResiduals()` stops for `missing = "two.stage"` and `"robust.two.stage"`.

- **Findings:** N155
- **Example:** `dev/repro/N155.R`
- **Commits:** one
- **Files:** R/lav_model_h1_information.R
- **Size:** about 15 lines
- **Needs:** none
- **Source in the fork:** pull request 64
- **State:** ready to be prepared

Draft:

> The covariance matrix of the stage 1 estimates is already computed for the
> standard errors of the parameters. It is now used for the residuals too.

### U63 lavScores(): ordered data and estimator = "WLS"

The scores are not the derivatives of the fit function, and the message for
other estimators is wrong.

- **Findings:** N137, N156
- **Example:** `dev/repro/N137.R`
- **Commits:** 1. the scores; 2. the message
- **Files:** R/lav_scores.R, R/lav_constraints.R, man/lav_scores.Rd
- **Size:** about 80 lines
- **Needs:** U52
- **Source in the fork:** pull request 66
- **State:** ready to be prepared
- **Note:** Changes all the values: ask first, the original code has another
  author.

Draft:

> The score of a case now uses its influence on the thresholds and polychoric
> correlations. The sandwich that is made of these scores gives the reported
> standard errors.

### U64 lavPredict(assemble = TRUE): some of the groups

If `group.label` selects some of the groups, `assemble = TRUE` stops or gives a
wrong number of rows.

- **Findings:** N153
- **Example:** `dev/repro/N153.R`
- **Commits:** one
- **Files:** R/lav_data.R, R/lav_predict.R, R/lav_predict_y.R,
  man/lavPredict.Rd, man/lavPredictY.Rd, man/lavResidualsY.Rd
- **Size:** about 50 lines
- **Needs:** none
- **Source in the fork:** pull request 66
- **State:** ready to be prepared

Draft:

> The result has one row for each row of the data; the rows of the other
> groups are NA.

### U65 IV, JS and MGM: clusters

The clusters are ignored without a message, so that the standard errors are too
small.

- **Findings:** N154
- **Example:** `dev/repro/N154.R`
- **Commits:** one
- **Files:** R/lav_options.R, R/lav_options_estimator.R, R/lav_options_se.R,
  R/lav_optim_noniter_vcov.R, R/lav_sem_js.R, R/lav_sem_miiv.R,
  man/estimator_iv.Rd, man/estimator_js.Rd
- **Size:** about 90 lines
- **Needs:** none
- **Source in the fork:** pull request 66
- **State:** ready to be prepared
- **Note:** MGM with weights and clusters stops with a message.

Draft:

> With clusters, these estimators now use the cluster-robust covariance
> matrix of the sample statistics for the standard errors and the test, as
> with sampling weights.

### U66 se = "none": the same test statistics

With `se = "none"`, other defaults for the test and the information are used,
so that the test statistic changes.

- **Findings:** N157
- **Example:** `dev/repro/N157.R`
- **Commits:** one
- **Files:** R/lav_options.R, R/lav_lavaan_step02_options.R, man/lavOptions.Rd
- **Size:** about 40 lines
- **Needs:** none
- **Source in the fork:** pull request 66
- **State:** ready to be prepared
- **Note:** With sampling weights, the default test becomes the robust one,
  which takes longer: ask first.

Draft:

> The options that belong to the test are now those of the default standard
> errors, whether or not these are computed.

### U67 estimator = "PML" with ceq.simple = TRUE

The model does not converge.

- **Findings:** N135
- **Example:** `dev/repro/N135.R`
- **Commits:** one
- **Files:** R/lav_model_gradient.R, R/lav_pml_plrt.R, R/lav_test.R
- **Size:** about 15 lines
- **Needs:** none
- **Source in the fork:** pull request 66
- **State:** done: the official version has an own fix (commit 9d9818de)

Draft:

> The gradient is now reduced to the free parameters.

### U68 local sam(): conditional.x = TRUE and equal latent means

A factor that does not depend on the covariates is forced to be unrelated to
them. Latent means that are fixed to be equal are ignored.

- **Findings:** N159, N160
- **Example:** `dev/repro/N159.R`
- **Commits:** 1. free relations with the covariates in the structural part; 2.
  latent means
- **Files:** R/lav_partable_subset.R, R/lav_sam_step2.R, R/lav_sam_step2_int.R,
  R/lav_sam_step2_se.R, man/sam.Rd
- **Size:** about 260 lines
- **Needs:** U55
- **Source in the fork:** pull request 67
- **State:** ready to be prepared

Draft:

> The relations of an exogenous factor with the covariates are not restricted
> in the structural part, as with conditional.x = FALSE. With equal
> intercepts of the indicators, fixed latent means are a restriction of the
> structural part.

### U69 two levels with ordered items: means in the structural part

The thresholds ignore the means that are implied by the structural part, so
that the estimates are wrong, for example if a covariate has a mean.

- **Findings:** N161
- **Example:** `dev/repro/N161.R`
- **Commits:** one
- **Files:** R/lav_model_wls_2l_cat.R
- **Size:** about 40 lines
- **Needs:** U56
- **Source in the fork:** pull request 67
- **State:** done: the official version has an own fix (commit d6efc5cc)

Draft:

> The implied means of both levels are now subtracted from the thresholds,
> and they are part of the means of the continuous variables. Adding a
> constant to a covariate no longer changes the slopes and the test.

### U70 parallel = "snow": the version of lavaan in the processes

With `optim_method = "bfgs"` or `"nlminb"`, the processes load the lavaan of the
default library, also if another version was loaded with `lib.loc=`.

- **Findings:** L12
- **Example:** `dev/repro/L12.R`
- **Commits:** 1. use `lav_predict_make_cluster()` for all the methods
- **Files:** R/lav_predict.R
- **Size:** 3 lines
- **Needs:** none
- **Source in the fork:** pull request 13
- **State:** ready to be prepared

Draft:

> lavPredict(parallel = "snow") stops if lavaan was loaded from a library that
> is not on the default library path, because the processes load another
> version. For optim_method = "newton" the right library is used already; now
> it is used for the other methods too.

### U71 two levels: a covariate that is dependent at the other level

With `fixed.x = TRUE`, the within variance of a covariate `x` (`fw ~ x` at level
1, `x ~ w` at level 2) is fixed at its value in the saturated model. But the
between part of `x` is modelled, so this is not the maximum of the likelihood.

- **Findings:** N181
- **Example:** `dev/repro/N181.R`
- **Commits:** 1. a covariate that is a dependent variable at the other level is
  not fixed
- **Files:** R/lav_partable.R
- **Size:** about 20 lines
- **Needs:** none
- **Source in the fork:** the merge of the official version 0bfaa717
- **State:** done: the official version has an own fix (commit e18e6430)

Draft:

> In a two-level model, a covariate at the within level can be a dependent
> variable at the between level. Its within variance was fixed at the estimate
> in the saturated model, but this estimate depends on the model for the
> between level. The estimates and standard errors of this variable were
> slightly different from those with fixed.x = FALSE. The variance is now
> a free parameter in these models.

### U72 sam(): two levels with several groups or missing data

Local `sam()` stops for two levels with several groups, `sam()` stops with
`missing = "ml"`, and the standard errors of the global method are too large.

- **Findings:** N163, N164, N167
- **Example:** `dev/repro/N167.R`
- **Commits:** 1. local method, several groups; 2. the number of clusters; 3.
  missing values
- **Files:** R/lav_sam_step2.R, R/lav_sam_step2_se.R, R/lav_data_update.R
- **Size:** about 15 lines
- **Needs:** U34
- **Source in the fork:** pull request 67
- **State:** ready to be prepared

Draft:

> The number of clusters is now that of all the groups, and the missing
> patterns of a measurement block contain the cluster structure.

### U73 sam(): parameters of both steps

The covariances between the estimates of the two steps are zero in `vcov()`,
and defined parameters that use both steps are zero.

- **Findings:** N162, N169, N170
- **Example:** `dev/repro/N169.R`
- **Commits:** 1. defined parameters within a block; 2. defined parameters and
  constraints of both steps; 3. the covariances
- **Files:** R/lav_sam_step1.R, R/lav_sam_step2.R, R/lav_sam_step2_int.R,
  R/lav_sam_step2_se.R, R/xxx_sam.R, man/sam.Rd
- **Size:** about 250 lines
- **Needs:** U68
- **Source in the fork:** pull request 67
- **State:** ready to be prepared
- **Done:** the official version (7c16d80c) has own fixes for N170. Leave
  them out, and write the unit for its new code
- **Note:** Constraints that involve both steps now stop: ask first.

Draft:

> Defined parameters are now computed from the final estimates of both steps.
> The covariances between the steps come from the two-step correction, or
> from the influence functions. They agree with a bootstrap.

### U74 random numbers in the arguments of lavaan()

`cfa(model, d[sample(n, replace = TRUE), ])` in a loop uses the same sample in
every call.

- **Findings:** N168
- **Example:** `dev/repro/N168.R`
- **Commits:** one
- **Files:** R/xxx_lavaan.R
- **Size:** about 12 lines
- **Needs:** none
- **Source in the fork:** pull requests 61 and 77
- **State:** sent on 2027-01-02: pull request 688 of the official version
- **Note:** Send it early: it can invalidate simulations of users, and it is in
  the version on CRAN.

Draft:

> lavaan() stores the seed at the start and restores it at the end. As R
> evaluates arguments later, the data were drawn after the seed was stored.
> All the arguments are now evaluated first.

### U75 local sam(): equal intercepts and another estimator than ML

The means of the factors in the first group are fixed to zero, but the means that
are estimated in step 1 are only exactly zero for ML and complete data. The
difference is ignored.

- **Findings:** N189
- **Example:** `dev/repro/N189.R`
- **Commits:** one
- **Files:** R/lav_sam_step2_int.R (new in the fork; in the official version
  `lav_sam_step2_int_solve()` in R/lav_sam_step2.R)
- **Size:** about 40 lines
- **Needs:** none
- **Source in the fork:** pull request 70
- **State:** ready to be prepared

Draft:

> Local sam() with group.equal = c("loadings", "intercepts") and GLS, ULS, WLS or
> missing = "ml": the latent means that are computed in step 1 are not exactly
> zero in the first group, although they are fixed to zero. The latent means of
> the other groups were therefore relative to the wrong origin (-0.201 instead
> of -0.238 in the example).

### U76 PML: test statistic with numeric items

The rows of Delta for the intercepts of numeric items have the opposite sign, and
this was not taken into account.

- **Findings:** N190
- **Example:** `dev/repro/N190.R`
- **Commits:** one
- **Files:** R/lav_pml_plrt.R, R/lav_pml_plrt2.R
- **Size:** 8 lines
- **Needs:** U33 (the slopes of the saturated model)
- **Source in the fork:** pull request 70
- **State:** ready to be prepared

Draft:

> estimator = "PML" with numeric and ordered items: the asymptotic covariance of
> the two quadratic forms used the intercepts of the numeric items with the wrong
> sign. With a covariate that has a nonzero mean, the test statistic was NA.

### U77 local sam(): ordered outcomes with equal thresholds

The thresholds of an ordered outcome are estimated in step 1, and they are not
adapted if the covariates have a nonzero mean.

- **Findings:** N191
- **Example:** `dev/repro/N191.R`
- **Commits:** one
- **Files:** R/lav_sam_step2.R, R/lav_sam_step2_int.R, R/lav_sam_step2_se.R
- **Size:** about 60 lines, for the code of the fork
- **Needs:** U75
- **Source in the fork:** pull request 70
- **State:** ready to be prepared

Draft:

> Local sam() with an ordered outcome, several groups with equal thresholds, and a
> covariate with a nonzero mean: the thresholds were those of step 1, where the
> mean of the latent response is zero (a threshold of -0.31 instead of 0.80). This is the case for
> conditional.x = FALSE.

### U78 two-stage missing data: the first-order information

Gamma for missing values is now that of the pairwise moments, and it is also used for
the first-order information, which becomes too large.

- **Findings:** N193
- **Example:** `dev/repro/N193.R`
- **Commits:** one
- **Files:** R/lav_mvnorm_h1.R
- **Size:** 10 lines
- **Needs:** none
- **Source in the fork:** pull request 70
- **State:** ready to be prepared

Draft:

> lavInspect(fit, "information.first.order") with missing = "two.stage" is about 1.6 times
> too large since commit 3c598e3b (15% missing values), because Gamma is now divided
> by the proportions of the available cases. This does not hold for the scores.

### U79 two levels: the variance of a covariate with small units

A variance of a covariate below 0.001 is replaced by 0.001. With `fixed.x = TRUE`, this
is also its final value, and the chi-square statistic is wrong without a message.

- **Findings:** N195
- **Example:** `dev/repro/N195.R`
- **Commits:** one
- **Files:** R/lav_start.R
- **Size:** 15 lines
- **Needs:** none
- **Source in the fork:** pull request 71
- **State:** ready to be prepared

Draft:

> Two levels, fixed.x = TRUE: a variance of a covariate below 0.001 is replaced by 0.001
> in lav_start(). For a covariate with a standard deviation of 0.02 (a proportion), the
> chi-square statistic is 821 instead of 3.7, without a warning. The limit is now relative
> to the total variance of the variable.

### U80 two levels: the limits for small variances of the saturated model

The limits (1e-5 for the variances within the clusters, and those of the warnings) do not
depend on the units.

- **Findings:** N196
- **Example:** `dev/repro/N196.R`
- **Commits:** one
- **Files:** R/lav_h1_implied.R, R/lav_h1_logl.R, R/lav_mvnorm_cluster.R,
  R/lav_mvnorm_cluster_missing.R, R/lav_samplestats.R, man/lavOptions.Rd
- **Size:** about 50 lines
- **Needs:** none
- **Source in the fork:** pull request 71
- **State:** ready to be prepared

Draft:

> Two levels: the saturated model is wrong if the variables have small units (variances of
> about 1e-6), because em_h1_args$min_variance (1e-5) is an absolute value. It is now
> relative for variables with a variance smaller than one; nothing changes for the others.

### U81 estimation: wrong solutions with large or small units

The size of the gradient depends on the units. With large units it is almost zero
everywhere, and a point far away from the solution passes the check.

- **Findings:** N172, N173, N174
- **Example:** `dev/repro/N172.R`, `dev/repro/N173.R`, `dev/repro/N174.R`
- **Commits:** three: the scaling factors (observed variables in the structural part), the
  check of the gradient, the objective function of ULS
- **Files:** R/lav_model_estimate.R, R/lav_model_estimate_scale.R,
  R/lav_lavaan_step11_optim.R, R/lav_lavaan_step13_vcov.R, R/lav_lavaan_step14_test.R,
  R/lav_bootstrap.R, man/lavOptions.Rd
- **Size:** about 200 lines
- **Needs:** none (with small units, the example of N172 also needs U79 and U80)
- **Source in the fork:** pull request 71
- **State:** ready to be prepared; ask first whether the check should be on by default

Draft:

> The estimates can be wrong, with converged = TRUE, if the variables have large or small
> units: chi-square 838 instead of 3.7 (two levels, times 100), 335 instead of 8.4 (WLSMV with
> ordered and continuous indicators, times 1000), and a standardized loading of 0.24 instead of
> 0.82 (ULS, times 1e-4). The check of the gradient uses the original parameters. It
> is now also done in the standardized metric; a solution is only rejected for this
> reason if another attempt finds a better one. optim.parscale = "standardized" used a
> latent variance of 1 if there were observed variables in the structural part.

### U82 sampling weights and clusters: the observed information

With weights and clusters together, estimator = "ML" uses the expected information by
default, and the results are not those of estimator = "MLR".

- **Findings:** N158
- **Example:** `dev/repro/N158.R`
- **Commits:** one (with the sentence in the manual)
- **Files:** R/lav_options.R, man/lavOptions.Rd
- **Size:** 10 lines
- **Needs:** none
- **Source in the fork:** pull request 73
- **State:** sent on 2027-01-02: pull request 687 of the official version
- **Note:** Changes the default standard errors of these models: say so in the
  description. `sam()` does not change.

Draft:

> With sampling weights and clusters together, the default standard errors and the scaled
> test of estimator = "ML" are based on the expected information, and not on the observed
> one as with only weights, with only clusters, or with estimator = "MLR".

### U83 rescaling: bounds of the parameters

With badly scaled variables (`rescale_data = "auto"`, the default), a constraint for a
single parameter, such as `a > 1`, is ignored without a message.

- **Findings:** N194
- **Example:** `dev/repro/N194.R`
- **Commits:** one (with the sentence in the manual)
- **Files:** R/lav_rescale.R, man/lavOptions.Rd
- **Size:** about 10 lines
- **Needs:** none
- **Source in the fork:** pull request 80
- **State:** ready to be prepared

Draft:

> If badly scaled variables are rescaled internally, the columns lower and upper of the
> parameter table were removed. A constraint for a single parameter (a > 1, or the
> modifiers lower() and upper()) is only stored there, so it was ignored: a loading of
> 0.559 with the constraint a > 1, with converged = TRUE. The bounds are now transformed
> to the rescaled metric, like the fixed values.

## Fixed in both versions

These need no pull request. "Taken over" means that the fork has the official
code.

| Finding | Official commit | Comparison |
|---|---|---|
| L2 | cb40df12 | taken over; `optim_method = "newton"` has its own code for the tails (U28) |
| L28 | c720d67c | taken over |
| L29 | 3b38ed3a | taken over |
| L30 | fd5a699f | taken over |
| L31 | d9384df1 | taken over |
| L32 | 29b987bc | taken over |
| L33 | 4cc598cb | taken over |
| L34 | a5f00cf7 | taken over |
| L35 | aa33c6f2, d7ca9dbf | taken over |
| N180 | f5de17f1, 710b9f06, 19a5da5b, a88e605c, 904753d6, f1c88f6b | taken over |
| E1 | 8e9b0fbb, a6e7bf59 | different code, the fork combines both. Same results: observed information and standard errors with 12 and 45 items, an empty row and a row with one value (relative differences below 1e-8) |
| E2 | f642bc9c | taken over, the files are the same |
| E3 | a6e7bf59 | taken over, `R/lav_model_hessian.R` is the same |
| E8 | f642bc9c | the same idea: missing values are replaced by zero before the product, unless there are infinite values |

In the fitted models of `dev/bench/`, no difference between the two versions
belongs to one of these findings. E9 is partly solved in the official version
(only the needed columns are formed); the rest is in U29.
