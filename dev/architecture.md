# How lavaan works

A map for people who fix bugs in this package: which function computes what, in
which setting, and what else changes if it changes. It was checked against the
code of version 0.7-4.3548 (new parts: 0.7-4.3572). `inst/understanding_lavaan_internals.R` shows the
steps with a small example, but some of its statements are outdated
([section 7](#7-the-official-guide)).

1. [Steps of the computation](#1-steps-of-the-computation)
2. [Data between the steps: the slots](#2-data-between-the-steps-the-slots)
3. [Which function computes what](#3-which-function-computes-what)
4. [Conventions](#4-conventions)
5. [The effect of a bug](#5-the-effect-of-a-bug)
6. [Common traps](#6-common-traps)
7. [The official guide](#7-the-official-guide)
8. [What was not checked](#8-what-was-not-checked)

In the tables: g = group, l = level, b = block. Numbers such as N70 are in
[findings.md](findings.md).

## 1. Steps of the computation

```mermaid
flowchart TD
  syntax["model syntax"] --> names["1 names, groups, levels"]
  names --> options["2 options"]
  options --> data["3 @Data"]
  data --> pt["4 @ParTable"]
  pt --> samp["5 @SampleStats"]
  samp --> h1["6 @h1 (saturated model)"]
  h1 --> start["7, 8 bounds, start values"]
  start --> model["9 @Model (GLIST)"]
  model --> cache["10 @Cache"]
  cache --> optim["11 estimation: @optim"]
  optim --> implied["12 @implied, @loglik"]
  implied --> vcov["13 @vcov, @boot"]
  vcov --> test["14 @test"]
  test --> base["15 @baseline"]
  base --> rot["16 rotation, alignment"]
  rot --> obj["17 object, post check"]
```

`lavaan()` in R/xxx_lavaan.R calls one function per step; each step returns the
objects that it changed. The arguments in `...` are options; `lav_adapt_func()`
translates the different spellings (`conditional.x`, `conditional_x`).

### How the other functions lead into it

| Entry | File | Route |
|---|---|---|
| `cfa()`, `sem()`, `growth()` | R/xxx_lavaan.R | rewrite the call (`model.type`, `cmd`) and evaluate `lavaan()` in the caller's frame; the `auto.*` / `int.*.free` defaults are set in `lav_step00_parameters()` |
| `efa()` | R/xxx_efa.R | builds syntax with `lav_syntax_efa()`, one `sem()` call per `nfactors`; returns class efaList (or one lavaan object if output = "lavaan") |
| `sam()` | R/xxx_sam.R | `lav_sam_step0()` (joint object without the final fit) -> `lav_sam_step1()` (one `lavaan()` fit per measurement block) -> `lav_sam_step1_local()` (local / fsr / cfsr only) -> `lav_sam_step2()` (structural `lavaan()` fit on the LV moments) -> `lav_sam_step3_joint()` -> `lav_sam_step2_se()` / `lav_sam_step2_se_bootstrap()`; table for the output: `lav_sam_table()`, stored in @internal |
| `lavaanList()`, `semList()`, `cfaList()` | R/xxx_lavaanList.R | first dataset is fitted normally; for the other datasets `lavaan()` is called with slot_options, slot_par_table and slot_model of the first fit (so steps 2, 4, 9 are skipped) |
| `lavBootstrap()` | R/lav_bootstrap.R | `lav_bootstrap_internal()`: per draw `lav_data_update()` -> `lav_samp_from_data()` -> `lavaan()` with slots; or `lav_bootstrap_ij()` (R/lav_bootstrap_ij.R), infinitesimal jackknife, no refit |
| baseline model | R/lav_object_generate.R | `lav_object_baseline()` (alias `lav_object_independence()`) calls `lavaan()` with slots |
| model extended for score tests | R/lav_object_generate.R | `lav_object_extended()` (used by `modindices()` and `lavTestScore()` with add=) |
| external optimizer / sampler | R/lav_backend.R | option backend=: do.fit is set to FALSE, the object is built, then `lav_backend_run()` fills it |

### One row per step

| # | Function (file) | Needs | Produces | Skipped / short-cut when |
|---|---|---|---|---|
| 0 | `lav_step00_parameters()`, `lav_step00_checkdata()` (R/lav_lavaan_step00_init.R) | matched call, dots, data | cleaned call and dots; lavMoments data are unpacked to sample_cov etc.; ov_order = "data" if nacov or wls_v is given | never |
| 1 | `lav_step01_ovnames_initflat()` (R/lav_lavaan_step01_ovnames.R) | model or slot_par_table | "flat" parameter table (`lavParseModelString()`), with attributes modifiers and constraints | parsing is skipped if model is a table / lavaan object / slot |
| 1 | `lav_data_panel()`, `lav_data_panel_long()` (R/lav_data_panel.R) | panel= | reshaped or lagged data | panel = NULL |
| 1 | `lav_step01_ovnames_composites()` | flat | rewrites `<~` to old-style formative | only if composites = FALSE |
| 1 | `lav_step01_ovnames_ovorder()` | flat, data | attribute "ovda" (variable order of the data) | ov_order = "model" |
| 1 | `lav_step01_ovnames_group()` | flat | ov_names, ov_names_x, ov_names_y (= ov.nox), lv_names, ngroups (lists per group if the syntax has group blocks) | never |
| 1 | `lav_step01_ovnames_checklv()`, `lav_step01_ovnames_namesl()`, `lav_step01_ovnames_ordered()` | flat, data | checks; ov_names_l[[g]][[l]]; ordered | ov_names_l is empty for one level |
| 2 | `lav_step02_options()` (R/lav_lavaan_step02_options.R) | flat, data, dots | @Options via `lav_options_set()` (R/lav_options.R) | slot_options given (only overridden by dots) |
| 2b | `lav_step01_ovnames_condx()` | ov_names_l, ov_names_x | x variables moved to the end of each level | not (conditional.x and two-level) |
| 3 | `lav_step03_data()` (R/lav_lavaan_step03_data.R) | names, data, options | @Data via `lav_lavdata()` (R/lav_data.R); may change options: data.type "none" -> do.fit = FALSE, se = test = "none" | slot_data given |
| 4 | `lav_step04_pt()` (R/lav_lavaan_step04_partable.R) | flat, @Data@ov, options | parameter table via `lavParTable()` (= `lav_model_pt()`, R/lav_partable.R); cached attributes by `lav_pt_set_cache()`; may set meanstructure = FALSE, or em -> nlminb | slot_par_table given |
| 5 | `lav_step05_samp()` (R/lav_lavaan_step05_samplestats.R) | @Data, options | @SampleStats via `lav_samp_from_data()` or `lav_samp_from_moments()` | slot_sample_stats given; without data an almost empty object |
| 6 | `lav_step06_h1()` (R/lav_lavaan_step06_h1.R) | @SampleStats, @Data | @h1 via `lav_h1_implied_logl()` | sloth1 given; h1 = FALSE |
| 6b | `lav_samp_wls_2l()` (R/lav_samplestats_wls_2l.R), `lav_samp_wls_2l_cat()` (R/lav_samplestats_wls_2l_cat.R) | @h1 | two-level WLS.obs / NACOV / WLS.V in @SampleStats | not (two-level and WLS, DWLS, ULS) |
| 6c | `lav_pt_marker_adapt()` (R/lav_partable_marker.R) | @h1, table | warning, or a new table with another marker (bad.marker.switch) | std.lv without composites, bad.marker.crit = 0, model is not syntax |
| 7 | `lav_step07_bounds()` (R/lav_lavaan_step07_bounds.R) | @h1, options$optim.bounds | columns lower, upper by `lav_pt_add_bounds()` | optim.bounds is NULL (with bounds = "none" the function runs, but the lists are empty) |
| 8 | `lav_step08_start()` (R/lav_lavaan_step08_start.R) | table, @SampleStats, @h1 | column start by `lav_start()` (R/lav_start.R), check by `lav_start_check_cov()` | slot_model given; an est column is reused if it has no NA and no free zero variance |
| 9 | `lav_step09_model()` (R/lav_lavaan_step09_model.R) | table with start | @Model by `lav_model()` (R/lav_model.R); start = "mgm" by `lav_start_mgm()` | slot_model given |
| 10 | `lav_step10_cache()` (R/lav_lavaan_step10_cache.R) | @Data, @Model | @Cache[[g]] | slot_cache given; content only for PML, MML, random slopes, and pat for categorical data |
| 11 | `lav_step11_estoptim()` (R/lav_lavaan_step11_optim.R) | all above | x (free parameters with attributes converged, fx, ...), @optim, column est, updated @Model | do.fit = FALSE, estimator "none", or no free parameter: fx is evaluated at the start values |
| 12 | `lav_step12_implied()`, `lav_step12_loglik()` (R/lav_lavaan_step12_implied.R) | @Model | @implied by `lav_model_implied()`; @loglik by `lav_model_loglik()` | options implied / loglik FALSE; data-defined (`:~`) parameters |
| 13 | `lav_step13_vcov_boot()` (R/lav_lavaan_step13_vcov.R) | @Model, @h1, @implied | @vcov, @boot, column se, Monte Carlo draws | se none / external / twostep; not converged (unless optim.method = "none"); rotated EFA unless rotation.se = "delta"; bootstrap of an aligned model (both deferred to step 16) |
| 14 | `lav_step14_test()` (R/lav_lavaan_step14_test.R) | x, vcov (attributes E.inv, Delta, WLS.V are reused) | @test by `lav_model_test()` (R/lav_test.R) | test = "none" or not converged (entry "none") |
| 14b | `lav_step14_fit()` | | deprecated @Fit by `lav_model_fit()` (R/lav_fit.R) | never |
| 15 | `lav_step15_baseline()` (R/lav_lavaan_step15_baseline.R) | @SampleStats, @h1 | @baseline (partable, test) | do.fit = FALSE, test has "none", baseline = FALSE |
| 16 | `lav_step16_rotation()` (R/lav_lavaan_step16_rotation.R) | @Model, vcov | rotated / aligned @Model, est, se, @vcov, @boot; @internal$rotation. Uses `lav_model_efa_rotate()` or `lav_model_align()` | no efa blocks (or rotation "none") and no alignment |
| 17 | `lav_step17_lavaan()` (R/lav_lavaan_step17_lavaan.R) | all | the object; est.std / se.std for EFA; `lav_object_post_check()` through lavInspect(, "post.check") | post check: check.post = FALSE or not converged |
| 18 | `lav_object_fit_by_level()` (R/lav_fit_by_level.R) | two-level fit | @internal$fit.by.level | one level or fit.by.level = FALSE |

Steps 7-11 are one local closure in `lavaan()` because they are repeated if a switched marker does not converge, or for MGM cross-loading detection.

### Which optimizer in step 11

In this order:

| Condition | Function |
|---|---|
| badly scaled data (option rescale.data) | `lav_rescale_prep()`, `lav_rescale_estimate()` (R/lav_rescale.R): recursive `lavaan()` in a rescaled metric |
| optim.method = "noniter" (IV, JS, JSA, MGM, FABIN, Bentler1982) | `lav_optim_noniter()` (R/lav_optim_noniter.R) |
| "em" (default for two-level ML with missing = "ml") | `lav_mvn_cl_em_h0()` or, with random slopes, `lav_mvn_cl_rs_em_h0()`; then hand-off to nlminb. Falls back to nlminb for several groups, conditional.x, inequality or nonlinear constraints |
| "gn" (default for DLS) | `lav_optim_gn()` (R/lav_optim_gn.R) |
| estimator.args$rbm_method | `lav_model_est_rbm()` (R/lav_model_estimate_rbm.R) |
| everything else | `lav_model_est()` (R/lav_model_estimate.R): nlminb, L-BFGS-B (`lav_optim_auto_lbfgsb()`, many parameters), BFGS, or `nlminb_constr()` (R/lav_optim_nlminb_constr.R) with nonlinear or general inequality constraints. Up to 4 attempts, then rstarts |

Extras inside `lav_model_est()`: penalties (`lav_penalty_setup()`, R/lav_penalty.R), pd.lv (`lav_model_pd_setup()`, R/lav_model_pd.R), saturated two-level parameters: h1 values as start, or fixed if all levels are saturated (`lav_model_est_h1_saturated()`).

## 2. Data between the steps: the slots

Indexing rule: sample statistics and data are per GROUP; model matrices, implied moments and h1 moments are per BLOCK.

| Slot | Important content | Index | Written by | Mainly read by |
|---|---|---|---|---|
| @Options | dotted option names; internal ones start with a dot (.categorical, .multilevel, .clustered, .rv, .dv, .correlation.ov). information, observed.information, h1.information have length 2: [1] for se, [2] for test | - | `lav_options_set()`; steps 3, 4, 11 and 14 may change it | everywhere |
| @ParTable | lhs op rhs user block group (level) free ustart exo label plabel start est se; optional: lower upper efa rv unco est.std se.std est.unrotated free.unrotated | row | steps 4, 7, 8, 11, 13, 16 | `lav_pt_vnames()`, `lavParameterEstimates()` |
| @pta | vnames, vidx (per type a list per block), nvar, nfac, nblocks, ngroups, nlevels, th.idx | block | `lav_pt_attributes()` in step 17 (R/lav_partable_attributes.R) | inspect, predict |
| @Data (S4) | X[[g]] raw data (all levels; excludes x if conditional.x and one level), eXo[[g]], aux[[g]], weights[[g]] (NULL if two-level), nobs, norig, case.idx, ov.names[[g]], ov.names.x[[g]] : per group. ov.names.l[[g]][[l]]. ov: variable table (one row per variable, not per group). Mp[[g]] missing patterns, Rp[[g]] response patterns, Lp[[g]] cluster patterns (NULL without cluster=) | group | `lav_data_full()` (R/lav_data.R) | sample stats, scores, predict |
| @Data@Lp[[g]] | cluster.idx[[2]], nclusters[[2]], cluster.size[[2]], cluster.id[[2]] (element 1 is NULL or trivial); ov.idx[[l]], both.idx[[2]], within.idx[[2]], between.idx[[2]]; unit_weights, cluster_weights, cluster_size_eff if two-level weights | group, then 2 | `lav_data_cl_patterns()` (R/lav_data_patterns.R), `lav_data_cl_unit_weights()`, `lav_data_cl_weights()` | two-level likelihood, cluster-robust |
| @SampleStats (S4) | cov, mean, var, th, th.idx, res.cov, res.int, res.slopes, res.th, cov.x, mean.x, icov, cov.log.det, res.icov, res.cov.log.det, WLS.obs, WLS.V, WLS.VD, NACOV, nobs, x.idx, group.w : all lists per group; ntotal, ngroups, missing.flag. missing[[g]][[pattern]] = SY, MY, var.idx, freq; missing.h1[[g]] = sigma, mu, h1. Two-level: cov[[g]] is the TOTAL covariance over all variables; YLp[[g]][[2]] = Y1Y1, Y2, s, S.b, S.PW.start, Sigma.W, Mu.W, Sigma.B, Mu.B, cov.d, mean.d, loglik.x | group | `lav_samp_from_data()`, `lav_samp_from_moments()`, `lav_samp_wls_2l()` | objective, information, tests |
| @Model (S4) | GLIST: flat list of matrices, block after block; nmat[b] = number of matrices of block b; dimNames, isSymmetric in the same order; m.free.idx, x.free.idx, x.unco.idx, m.user.idx, x.user.idx per matrix; nvar, nexo, num.idx, th.idx, ov.*.dummy.*.idx per block; constraints: eq.constraints(.K, .k0), ceq.*, cin.*, con.jac, con.lambda | matrix / block | `lav_model()`; `lav_model_set_parameters()` | all model computations |
| @Cache | [[g]]: PML bifreq, nobs, long, (uniweights); MML GH, patterns; random slopes rs (info, stats); pat | group | `lav_step10_cache()` | objective, gradient |
| @implied | cov, mean, th, group.w; with conditional.x: res.cov, res.int, res.slopes, cov.x, mean.x, res.th, group.w | block | `lav_model_implied()` | logl, information, residuals, inspect |
| @loglik | loglik, loglik.group, npar, ntotal, AIC, BIC, BIC2, estimator, conditional.x, fixed.x | group | `lav_model_loglik()` | fit measures, two-level test |
| @h1 | implied (same names as @implied, but per-group sample values for one level), logl (loglik, loglik.group) | block | `lav_h1_implied_logl()` | tests, h1 information |
| @vcov | se, information, vcov (free parameters; dropped if > 200 columns and store.vcov = "default") | - | `lav_step13_vcov_boot()` | `lav_inspect_vcov()` |
| @test | named list; [[1]] is always the standard (or "none") test; fields test, stat, stat.group, df, refdistr, pvalue, (scaling.factor, shift.parameter, scaled.test) | test | `lav_model_test()` | `lavTest()`, fit measures, `lavTestLRT()` |
| @baseline | partable, test | - | `lav_step15_baseline()` | `lav_fit_cfi_lavobject()` |
| @optim | x, dx, npar, iterations, converged, warn.txt, parscale, fx, fx.group, logl, logl.group, control | group (fx.group) | `lav_step11_estoptim()` | inspect, tests |
| @boot | coef (draws in rows, attributes) | - | steps 13, 16 | `lav_inspect_boot()`, CIs |
| @internal | monte.carlo, eqs (IV), rotation, fit.by.level; for sam objects the SAM tables | - | `lavaan()`, `sam()` | print, `lavTestLRT()` |
| @external | free for other packages; h1.model and baseline.model are read by the fit measures | - | user | `lav_fit_cfi_lavobject()` |
| @Fit | deprecated copy (est, se, Sigma.hat, test) | block | `lav_model_fit()` | old packages |

Related list class: lavaanList (same names with suffix List). Old objects are upgraded by `lav_object_check_version()` (R/lav_object_check_version.R).

`Rscript dev/scripts/callgraph.R slot <name>` lists all functions that read or
write a slot.

## 3. Which function computes what

### 3a. Sample statistics

`lav_samp_from_data()` (R/lav_samplestats.R), loop over g; order of the branches:

| Setting | Work done in | Notes |
|---|---|---|
| any ordered variable | `muthen1984()` (R/lav_muthen1984.R): `lav_samp_step1()` (univariate: `lav_uvord_fit()`, `lav_uvreg_fit()`), `lav_samp_step2()` (`lav_bvord_cor_twostep_fit()`, `lav_bvreg_cor_twostep_fit()`, `lav_bvmix_cor_twostep_fit()`) | WLS.W is computed only for estimators that need it; pairwise missing is handled here |
| two-level | `lav_samp_cl_patterns()` -> YLp[[g]] | cov / mean are only total statistics |
| two-level + WLS family | `lav_samp_wls_2l()`; categorical `lav_samp_wls_2l_cat()` -> `lav_muthen2007()` (R/lav_muthen2007.R) | called from `lavaan()` after step 6 |
| conditional.x, complete | moments of cbind(X, eXo) in line (with weights `lav_samp_cov_wt_pairwise()`) -> res.cov, res.int, res.slopes | Gamma with weights or clusters: `lav_samp_gamma_condx_wt()` |
| conditional.x + missing "ml" / two.stage | patterns `lav_samp_mi_patterns_res()` (R/lav_mvreg_missing.R), EM `lav_mvn_mi_h1_est_moments()` | missing.h1 also has res.* |
| missing = "ml", "ml.x" | patterns `lav_samp_mi_patterns()`, EM `lav_samp_mi_aux_moments()` -> `lav_mvn_mi_h1_est_moments()` (R/lav_mvnorm_missing_h1.R) | missing.flag = TRUE; cov = pairwise (with weights: EM); icov is NULL |
| missing = "two.stage", "robust.two.stage" | same EM | cov / mean ARE the EM moments; missing.flag = FALSE |
| pairwise (continuous) | stats::cov(use = "pairwise") | |
| sampling weights, complete | `lav_samp_cov_wt_pairwise()` | nobs[[g]] becomes the sum of the weights |
| sample.cov.robust | `lav_cov_huber()` (R/lav_samplestats_robust.R) | |
| sample.cov input | `lav_samp_from_moments()`; reorders by name with `lav_samp_align_by_names()` | rescaling (N-1)/N if sample.cov.rescale |
| inverse, log det | `lav_samp_icov()` (R/lav_samplestats_icov.R) | |
| WLS.obs vector | `lav_samp_wls_obs()` (R/lav_samplestats_wls_obs.R) | must have the order of `lav_model_wls_est()` |
| Gamma / NACOV | what is needed is decided by `lav_gamma_recipe()` (R/lav_samplestats_gamma_recipe.R); computed by `lav_samp_gamma()` (ADF, clusters, weights), `lav_samp_gamma_nt()`, `lav_mvn_mi_h1_omega_sw()`; recomputed later by `lav_object_gamma()` (R/lav_samplestats_gamma.R) | keep both callers in step |
| weight matrix | GLS `lav_samp_wls_v_nt_g()` (R/lav_samplestats_igamma.R); for plain GLS WLS.V stays NULL and `lav_samp_wls_v_nt_prod()` is used; WLS inverse of NACOV; DWLS / ULS only WLS.VD | |

### 3b. h1 estimates and log-likelihood

`lav_h1_implied_logl()` (R/lav_h1_implied.R) and `lav_h1_logl()` (R/lav_h1_logl.R; only ML / MML with numeric variables, else NA).

| Setting | Moments | Log-likelihood |
|---|---|---|
| complete, one level | copy of @SampleStats | `lav_mvn_h1_loglik_samp()` (R/lav_mvnorm_h1.R) |
| missing "ml" | @SampleStats@missing.h1 | `lav_mvn_mi_loglik_samp()`; conditional.x `lav_mvreg_mi_loglik_samp()` |
| missing with zero coverage | `lav_mvn_mi_h1_est_moments_chol()` (fits a saturated Cholesky model of one group through `lavaan()`; the EM estimates if their loglikelihood is larger) | same; the chi-square is computed from the two loglikelihoods, not from the objective |
| two-level complete | `lav_mvn_cl_em_sat()` (R/lav_mvnorm_cluster.R) | from the EM; `lav_mvn_cl_sat_refine()` continues with nlminb() if this is not the maximum |
| two-level missing | `lav_mvn_cl_mi_em_sat()` (R/lav_mvnorm_cluster_missing.R); h1.missing.method = "fiml": `lav_pt_unrestricted_chol()` + `lavaan()` | from the EM / fit |
| two-level categorical | `lav_samp_wls_2l_cat()` | - |

Two-level convention: the means of variables that are on both levels are stored in the between block; the within mean is 0.
Model log-likelihood: `lav_model_loglik()` (R/lav_model_loglik.R) with `lav_mvn_loglik_samp()`, `lav_mvreg_loglik_samp()`, `lav_mvn_mi_loglik_samp()`, `lav_mvn_cl_loglik_samp_2l()`, `lav_mvreg_cl_loglik_samp_2l()`, `lav_mvn_cl_mi_loglik_samp_2l()`, `lav_mvn_cl_rs_m2ll()`, `lav_model_mml_loglik()`.

### 3c. Objective function and gradient

Dispatch: `lav_model_objective()` (R/lav_model_objective.R) and `lav_model_grad()` (R/lav_model_gradient.R). The functions named "objective" below are in R/lav_objective.R.

| Setting | Objective | Gradient (analytic unless noted) |
|---|---|---|
| ML complete | `lav_model_objective_ml()` | `lav_model_omega()` + `lav_lisrel_df_dmlist()` / `lav_ram_df()` |
| ML with composites, or free delta in a correlation structure | same | `lav_model_omega()` + `lav_model_delta()` |
| FIML | `lav_model_objective_fiml()` (joint fast path `lav_mvn_mi_joint()`) | as ML; `lav_model_omega()` loops over patterns |
| ML conditional.x | `lav_model_objective_ml_res()` | in line in `lav_model_grad()` with `lav_model_delta()` |
| FIML conditional.x | `lav_model_objective_fiml_res()` | `lav_model_grad_condx_mi_post()` |
| two-level ML | `lav_model_objective_2l()` -> `lav_mvn_cl_loglik_samp_2l()` | `lav_mvn_cl_dlogl_2l_samp()` |
| two-level conditional.x | same -> `lav_mvreg_cl_loglik_samp_2l()` | `lav_mvreg_cl_dlogl_2l_samp()` + `lav_mvreg_cl_stat_perm()` |
| two-level missing | same -> `lav_mvn_cl_mi_loglik_samp_2l()` | `lav_mvn_cl_mi_dlogl_2l_samp()` |
| two-level missing + conditional.x | stops with an error | - |
| random slopes | `lav_mvn_cl_rs_m2ll()` (R/lav_mvnorm_cluster_rs.R) | `lav_mvn_cl_rs_grad()`, else numerical `lav_func_grad_simple()` |
| GLS | `lav_model_objective_gls()`; correlation / conditional.x / group.w.free: `lav_model_objective_wls()` | `lav_model_omega()` or WLS form |
| WLS, DLS, NTRLS | `lav_model_objective_wls()` with `lav_model_wls_est()` (R/lav_model_wls.R); DLS weight `lav_dls_wls_v_g()` | `lav_model_delta()`; NTRLS uses optim.gradient = "numerical" |
| DWLS, ULS | `lav_model_objective_dwls()` | `lav_model_omega()` (continuous) or `lav_model_delta()` |
| PML | `lav_model_objective_pml()` | `lav_pml_dploglik_dimplied()` (R/lav_model_gradient_pml.R); two-level PML is a stub |
| FML | `lav_model_objective_fml()` | `lav_pml_fml_dploglik_dimplied()` |
| MML | `lav_model_objective_mml()` -> `lav_model_mml_loglik()` (R/lav_model_lik.R) | `lav_model_grad_mml()` |
| REML | `lav_model_objective_reml()` | no exact analytic gradient (warning) |
| catML | `lav_model_objective_ml()` on the polychoric matrix | as ML |

Jacobian of the implied moments: `lav_model_delta()` -> `lav_lisrel_dimplied_dx()` (R/lav_representation_lisrel.R) or `lav_ram_dimplied_dx()` (R/lav_representation_ram.R); two-level categorical `lav_m07_delta()` (R/lav_model_wls_2l_cat.R). For two levels the result is per GROUP (within rows above between rows, and for ML the means of shared variables are folded into the between rows by `lav_model_delta_fold_idx()`). Numerical checks: `lav_model_delta_numerical()`, `lav_lisrel_test_derivatives()`.

### 3d. Information, h1 information, vcov

| What | Function | File |
|---|---|---|
| dispatcher | `lav_model_info()` | R/lav_model_information.R |
| expected | `lav_model_info_expected()` = Delta' A1 Delta | R/lav_model_information.R |
| observed, "hessian" | `lav_model_info_observed()` -> `lav_model_hessian()` (numerical derivative of the analytic gradient; two-level missing: `lav_mvn_cl_mi_h_louis()`) | R/lav_model_hessian.R |
| observed, "h1" | same function, Delta' A1(observed) Delta | |
| first.order | `lav_model_info_firstorder()`; MML `lav_mml_info_firstorder()` | R/lav_model_information.R |
| with constraints, inverse | `lav_model_info_augment_invert()` (uses @Model@con.jac or ceq.simple.K) | R/lav_model_information.R |
| A1 (h1) expected / observed | `lav_model_h1_info_expected()`, `lav_model_h1_info_observed()`, both by `lav_model_h1_info_ed()` | R/lav_model_h1_information.R |
| B1 (h1) first order | `lav_model_h1_info_firstorder()` | R/lav_model_h1_information.R |

h1.information = "structured": A1 / B1 evaluated at @implied; "unstructured": at @h1 / sample statistics (always unstructured for WLS, DWLS, ULS). The estimator families WLS / DWLS / ULS return WLS.V or WLS.VD as A1.
Building blocks per data type: complete `lav_mvn_info_expected()`, `lav_mvn_info_observed_samp()`, `lav_mvn_info_firstorder()`; missing `lav_mvn_mi_info_expected()`, `lav_mvnorm_missing_information_observed_samplestats()`, `lav_mvn_mi_info_firstorder()` (fast path without the full A1: `lav_model_info_mi_stream()`); conditional.x `lav_mvreg_info_expected()`, `lav_mvreg_information_observed_samplestats()`, `lav_mvreg_info_firstorder()`; two-level `lav_mvn_cl_info_expected()`, `lav_mvn_cl_info_observed()`, `lav_mvn_cl_info_firstorder()` and the same names with cl_mi, e.g. `lav_mvn_cl_mi_info_expected()`. Two-level + conditional.x converts with `lav_model_h1_info_uncond2cond()`.

vcov: `lav_model_vcov()` (R/lav_model_vcov.R), then se by `lav_model_vcov_se()`.

| se | Function | Default for |
|---|---|---|
| standard | `lav_model_info()` inverted | ML, GLS, WLS |
| robust.sem, robust.sem.nt, robust.cluster.sem | `lav_model_nvcov_robust_sem()` (meat from NACOV: `lav_model_meat_robust_sem()`) | MLM, MLMV, MLMVS, WLSMV; DWLS / ULS (nt = normal-theory Gamma) |
| robust.huber.white, robust.cluster | `lav_model_nvcov_robust_sandwich()` (meat = `lav_model_info_firstorder()`) | MLR, weights with ML; cluster= without levels |
| two.stage, robust.two.stage | `lav_model_nvcov_two_stage()` | missing = "(robust.)two.stage" with ML |
| bootstrap | `lav_model_nvcov_bootstrap()` | |
| small-sample HC variants (information.meat.hc) | `lav_hc_nvcov_robust_sem()`, `lav_hc_nvcov_robust_sandwich()`, `lav_hc1_factor()` (R/lav_vcov_hc.R) | |
| IV / JS, JSA / MGM | `lav_sem_miiv_vcov()` / `lav_sem_js_vcov()` / `lav_noniter_vcov()` | called from step 13 directly |
| penalty | `lav_penalty_nvcov()` (R/lav_penalty.R); inference helpers in R/lav_penalty_inference.R | |
| EFA, alignment | delta method or bordered information in `lav_step16_rotation()` | |

se = "first.order", "observed", "expected" are rewritten to se = "standard" + information[1] by `lav_options_check_se()` (R/lav_options_se.R).

### 3e. Tests

`lav_model_test()` (R/lav_test.R). Degrees of freedom: `lav_test_df()` (R/lav_test_utils.R).

| Test | Function (file) |
|---|---|
| standard | in line: fx.group * 2 * nobs (see section 4); two-level ML and zero coverage: -2 (logl - h1 logl); IV, JS, JSA, MGM: NA; MML: no test |
| satorra.bentler, mean.var.adjusted, scaled.shifted (and .corrected) | `lav_test_sb()` (R/lav_test_satorra_bentler.R); trace by `lav_test_sb_trace_original()`, `lav_test_sb_trace_complement()` or `lav_test_sb_trace_aba()`; Hayakawa correction `lav_test_hayakawa_trace2()` |
| yuan.bentler, yuan.bentler.mplus | `lav_test_yb()` (R/lav_test_yuan_bentler.R); omega from `lav_model_h1_omega()` |
| browne.residual.adf / .nt (+ .model) | `lav_test_browne()`; two-level `lav_test_browne_2l()` (R/lav_test_browne.R) |
| PML | `lav_pml_plrt()` (R/lav_pml_plrt.R), structured thresholds `lav_pml_plrt2()` (R/lav_pml_plrt2.R) |
| FMG (peba, pols, pall, all, ...) | `lav_test_fmg()`, name parsing `lav_test_fmg_parse()` (R/lav_test_fmg.R) |
| bollen.stine | `lav_bootstrap_internal()` in step 13 or in `lav_model_test()` |
| on request | `lavTest()` |
| baseline | `lav_object_baseline()` with the table of `lav_pt_indep_or_unrestricted()` or `lav_pt_baseline()` (nested) (R/lav_partable_unrestricted.R) |

`lavTestLRT()` (R/lav_test_LRT.R), method = "default": PML -> `lav_pml_test_plrt()`; satorra.bentler / yuan.bentler(.mplus) -> satorra.bentler.2001 = `lav_test_diff_sb2001()`; other scaled tests -> satorra.2000 = `lav_test_diff_satorra2000()`; on request satorra.bentler.2010 = `lav_test_diff_sb2010()` (all R/lav_test_diff.R); FMG tests `lav_test_lrt_fmg()`; casewise-likelihood models `lav_test_lrt_loglik()`. Nesting check: `lav_test_net_pair()` (R/lav_test_net.R).
Wald: `lavTestWald()` (R/lav_test_Wald.R).
Score tests: `lavTestScore()` (R/lav_test_score.R) and `modindices()` (R/lav_modification.R, alias `modificationIndices()`); shared: `lav_object_extended()`, `lav_test_score_info()`, `lav_test_score_iinv()`; robust versions `lav_test_meat()`, `lav_test_satorra2000()` (R/lav_test_satorra2000.R). Both work in the unconstrained (unco) parameter space when ceq.simple.

### 3f. Fit measures

Front end: `lav_fit()` (R/lav_fit_measures.R), called by the generic `fitMeasures()`.

| Measure | Function (file) | Robust / special versions |
|---|---|---|
| CFI, TLI, NFI, ... | `lav_fit_cfi_lavobject()` (R/lav_fit_cfi.R) | .scaled: scaled chi-squares; .robust: scaling factor; missing "ml": `lav_fit_fiml_corrected()` with version V3 (scaled test) or V6; categorical: `lav_fit_catml_dwls()` (both R/lav_fit_utils.R) |
| RMSEA, CI | `lav_fit_rmsea_lavobject()`, `lav_fit_rmsea()`, `lav_fit_rmsea_ci()` (R/lav_fit_rmsea.R) | same corrections; multiplied by sqrt(number of groups); n from `lav_inspect_ntotal()` |
| SRMR, RMR, CRMR | `lav_fit_srmr_lavobject()` (R/lav_fit_srmr.R) via `lav_residuals_summary()`; `lav_fit_srmr_mplus()` | two-level `lav_fit_srmr_twolevel()`: srmr_within, srmr_between |
| GFI family | `lav_fit_gfi_lavobject()` (R/lav_fit_gfi.R) | |
| AIC, BIC | `lav_fit_aic_lavobject()` (R/lav_fit_aic.R); PML `lav_pml_object_aic_bic()` | |
| CN, WRMR, MFI, ECVI | `lav_fit_cn()`, `lav_fit_wrmr()`, `lav_fit_mfi()`, `lav_fit_ecvi()` (R/lav_fit_other.R) | |
| per level | `lav_object_fit_by_level()`, `lav_fit_by_level_get()` (R/lav_fit_by_level.R): partially saturated models | |

The FIML correction returns NA for conditional.x and for two-level models.

### 3g. Model-implied moments

`lav_model_implied()` (R/lav_model_implied.R) calls (R/lav_model_compute.R) `lav_model_sigma()`, `lav_model_mu()`, `lav_model_th()`, `lav_model_pi()`, `lav_model_gw()`; each loops over blocks and calls a function for one block:

| Quantity | LISREL (R/lav_representation_lisrel.R) | RAM (R/lav_representation_ram.R) |
|---|---|---|
| Table row -> matrix cell | `lav_lisrel()` | `lav_ram()` |
| Sigma | `lav_lisrel_sigma()` | `lav_ram_sigmahat()` |
| Mu | `lav_lisrel_mu()` | `lav_ram_muhat()` |
| thresholds, slopes of x | `lav_lisrel_th()`, `lav_lisrel_pi()` | not available |
| V(eta), E(eta) | `lav_lisrel_veta()`, `lav_lisrel_eeta()` | `lav_ram_veta()` |
| (I - B)^-1 | `lav_lisrel_ibinv()` | `lav_mat_inverse_iminus()` |

RAM matrices: ov.idx, A, S, (m). RAM does not support conditional.x, categorical, correlation, composites (`lav_model_delta()` stops).

| LISREL matrix | Size | Content |
|---|---|---|
| lambda | nvar x nfac | loadings; 1 in the cells of dummy LVs |
| theta | nvar x nvar | residual (co)variances of ov |
| psi | nfac x nfac | (residual) (co)variances of LVs and dummies |
| beta | nfac x nfac | regressions among LVs / dummies; higher-order loadings; only present if needed |
| nu, alpha | nvar x 1, nfac x 1 | intercepts; only with a mean structure |
| tau | nth x 1 | thresholds (categorical) |
| delta | nvar x 1 | scaling factors (categorical, correlation) |
| gamma, cov.x, mean.x | nfac x nexo, nexo x nexo, nexo x 1 | only with conditional.x |
| wmat | nvar x nfac | composite weights (`<~`); theta then also holds the indicator (co)variances; dependent psi / alpha elements are filled by `lav_lisrel_comp_set_intresvar()` |
| gw, dp | 1 x 1, ndp x 1 | group weight; extra parameters |

Dummy LVs: an observed variable in a regression (or in a covariance with an LV) gets a latent copy. Its variance / intercept sits in psi / alpha, not in theta / nu. @Model@ov.y.dummy.ov.idx (row in lambda) and ov.y.dummy.lv.idx (column) for non-x variables; ov.x.dummy.* for x (empty if conditional.x, because x is then in gamma, not in lambda). Moments that must look "as without dummies" use `lav_lisrel_lambda()`, `lav_lisrel_theta()`, `lav_lisrel_nu0()`, `lav_lisrel_alpha0()`; or the remove_dummy_lv argument of `lav_model_veta()` and others.
conditional.x: Sigma, Mu, th are the moments of y given x (nvar counts only y). Joint moments: `lav_model_cond2joint_sigma()`, `lav_model_cond2joint_mu()`, `lav_model_implied_cond2uncond()`, `lav_model_implied_uncond2cond()`, for Jacobians `lav_model_delta_cond2uncond()`. In a two-level model an x that is on both levels is treated as y.

### 3h. lavPredict()

`lavPredict()` -> `lav_predict_internal()` (R/lav_predict.R). method "regression" = EBM, "Bartlett" = ML (`lav_predict_eta()`).

| type | Data | Method | Level | Function |
|---|---|---|---|---|
| lv | all numeric (complete or missing) | EBM, ML (EAP becomes EBM) | 1 or 2 | `lav_predict_eta_normal()`; two-level via `lav_predict_2l_group()` -> EBM posterior or `lav_predict_2l_ml()` (R/lav_predict_2l.R) |
| lv | any ordered | EBM, ML, EAP | one-level only (two-level categorical stops) | `lav_predict_eta_ebm_ml()`; engine `lav_predict_batch_scores()` / `lav_predict_batch_eap()` (all the `lav_predict_batch_...` functions: R/lav_predict_newton.R); composites `lav_predict_comp_scores()` (R/lav_predict_comp.R); EAP per case `lav_predict_eap_i()` |
| yhat, resid (ov) | any (resid: not categorical) | uses the scores | 1; two-level | `lav_predict_yhat()` -> `lav_model_yhat()`; two-level `lav_predict_yhat_2l()`. Observed dependent variables that depend on each other (y ~ f + w; w ~ x): `lav_predict_endo_values()`, based on the observed value of w (its predicted value if w is missing or ordered) |
| fy | any | uses the scores | level 1 only | `lav_predict_fy()` -> `lav_predict_fy_internal()`; the variances in a chain: `lav_predict_endo_var()` |
| mdist = TRUE | numeric / categorical / two-level | - | | `lav_predict_mdist_d2()`, `lav_predict_mdist_mi()` / `lav_predict_mdist_cat()` (R/lav_predict_mdist.R) / `lav_predict_mdist_2l()` |
| y from x | `lavPredictY()`, `lavResidualsY()`, `lavPredictY_cv()` | conditional mean | one level | `lav_predict_y_conditional_mean()` (R/lav_predict_y.R) |

se / acov only for type = "lv". newdata goes through `lav_lavdata()` with the variable table of the fit (`lav_predict_recode_ordered()`).

### 3i. lavInspect() / lavTech() and residuals

`lavInspect()` -> `lav_lavaan_lavinspect()` (R/lav_object_inspect.R): one long if-chain on `what`; `lavTech()` is the same with other label / class / drop defaults.

| what | Function | Source |
|---|---|---|
| free, est, se, std.all, dx.free | `lav_inspect_modelmatrices()` | @Model@GLIST |
| sampstat, h1 | `lav_inspect_sampstat()` | @h1$implied, else @SampleStats |
| implied | `lav_inspect_implied()` | @implied (two-level conditional.x: converted to joint moments) |
| data, case.idx | `lav_inspect_data()`, `lav_inspect_case_idx()` | @Data |
| cov.lv, mean.lv, cov.ov, theta, th | `lav_inspect_cov_lv()`, `lav_inspect_mean_lv()`, `lav_inspect_cov_ov()`, `lav_inspect_theta()`, `lav_inspect_th()` | recomputed from @Model |
| gamma, wls.v, wls.obs, wls.est | `lav_inspect_sampstat_gamma()` (`lav_gamma_used()`), `lav_inspect_wls_v()`, `lav_inspect_wls_obs()`, `lav_inspect_wls_est()` | |
| information*, inverted.*, augmented.* | `lav_inspect_info()` | recomputed |
| h1.information* | `lav_inspect_h1_info()` | recomputed |
| hessian, gradient, delta | `lav_inspect_hessian()`, `lav_inspect_grad()`, `lav_inspect_delta()` | recomputed |
| vcov, vcov.def, vcov.std.all | `lav_inspect_vcov()`, `lav_inspect_vcov_def()` | @vcov or recomputed |
| UGamma, U | `lav_inspect_ugamma()`, `lav_inspect_u_from_ugamma()` | `lavTest()` |
| cluster.*, icc, ranef | `lav_inspect_cl_info()`, `lav_inspect_icc()`, `lav_inspect_ranef()` | Lp, h1, predict |
| patterns, coverage | `lav_inspect_mi_patterns()`, `lav_inspect_mi_coverage()` | Mp |
| rsquare | `lav_inspect_rsquare()` | |
| constraints | `lav_inspect_con()`, `lav_inspect_con_jac()` (R/lav_object_inspect_constraints.R) | |

`lavResiduals()` -> `lav_residuals()`, `lav_residuals_acov()`, `lav_residuals_se()`, `lav_residuals_summary()` (R/lav_residuals.R); casewise `lav_residuals_casewise()` (R/lav_residuals_casewise.R).
Other: scores `lavScores()` -> `lav_sc()` -> `lav_sc_ml()`, `lav_sc_ml_2l()`, `lav_sc_wls()`, `lav_sc_ls()`, `lav_sc_pml()` (R/lav_scores.R); standardization `standardizedSolution()`, `lav_standardize_all()`, `lav_standardize_lv()` (R/lav_standardize.R).

## 4. Conventions

### N versus N - 1

| Where | Rule |
|---|---|
| ML options (R/lav_options.R) | likelihood "normal" (default) -> sample.cov.rescale = TRUE: @SampleStats@cov is divided by N. "wishart": cov is divided by N - 1. GLS, WLS, DWLS, ULS: not rescaled (N - 1); DLS, IV, JS, MGM, FABIN: rescaled |
| group weights (R/lav_samplestats_gamma.R) | `lav_samp_group_nobs()`, `lav_samp_group_w()`: n_g / N, or (n_g - 1) / (N - G) with "wishart" and the least-squares estimators. @SampleStats@group.w has flags for this as attributes. Never compute nobs / ntotal directly. `lav_samp_wishart_y()` gives casewise data that fit the covariance matrix with N - 1; `lav_samp_logl_factor()` is the factor for the log-likelihood |
| `lav_model_vcov()` | vcov = nvcov / n, from `lav_model_vcov_n()` (step 2 of sam(): `lav_sam_step2_se_n()`); n = ntotal (ML, PML, FML, MML with "normal"; MML is always "normal"), number of clusters (two-level), else ntotal - ngroups (wishart, GLS, WLS family) |
| `lav_inspect_ntotal()` | ntotal for ML / PML / FML / MML / catML with "normal", else ntotal - ngroups; used for RMSEA etc. |
| `lav_test_browne()` | nobs - 1, except ML with "normal" (nobs) |
| nobs[[g]] | without weights the number of non-empty cases; with weights the sum of the weights of these cases (`lav_data_sum_wt()`; the empty cases keep their row in @X and their weight). ntotal = sum over g. Two-level information is weighted by clusters: `lav_model_info_group_w()` |

### Scale of the objective function (per case)

| Estimator | fx.group (as stored in @optim) | chi-square |
|---|---|---|
| ML, FIML, catML, REML, NTRLS | 0.5 * F | 2 * N_g * fx (wishart: 2 * (N_g - 1) * fx) |
| GLS, WLS, DWLS, ULS | 0.5 * (N_g - 1) / N_g * F | 2 * N_g * fx = (N_g - 1) * F |
| DLS | 0.5 * F, or with (N_g - 1) / N_g if dls_ftimes_nminus1 | 2 * (N_g - 1) * fx |
| two-level ML | -2 logl (without the constant) / (2 * ntotal) | from the log-likelihoods |
| PML, MML | -logl, NOT per case; `lav_model_est()` divides by ntotal | PML: own test |

Groups are combined by a weighted mean with nobs; for PML, MML and two-level ML by a sum. So `lav_model_grad()` needs group_weight = FALSE for FIML, PML and two-level ML (`lav_model_est()` and `lav_model_info()` do this).

### Blocks

b = (g - 1) * nlevels + l; the within level is l = 1. Two levels are hard-coded in many places as (g - 1) * 2 + 1 and + 2. Matrices of block b in GLIST: `lav_model_group_mm_indices()` or seq_len(nmat[b]) + cumsum(c(0, nmat))[b]. The table columns group and level are integers; the labels are in @Data@group.label, level.label and block.label.

### Order of the observed variables

`lav_pt_vnames()` (R/lav_partable_vnames.R) defines it per block: indicators of LVs (ov.ind), indicators of composites, dependent ov, exogenous ov (ov.x), then variables that occur only in covariances / intercepts. ov.nox = ov without ov.x. Same order in @Data@ov.names, @SampleStats, GLIST.

| Reordering | Where |
|---|---|
| data order wanted (ov_order = "data", nacov or wls_v given) | attribute "ovda" of the table: `lav_pt_ov_from_data()` (R/lav_partable_ov_from_data.R). The attribute is lost by subsetting; `lav_object_extended()`, `lav_object_catml()` and `lav_fit_fiml_k()` restore it |
| sample.cov input | by name: `lav_samp_align_by_names()` |
| conditional.x | y first, x last; x.idx points after the y variables |
| two-level | @Data@X has the union of the variables; level-specific columns by Lp$ov.idx[[l]]; `lav_mvn_cl_implied22l()` and `lav_mvn_cl_2l2implied()` convert block moments <-> (both, within, between) parts |
| conditional.x statistics | stored per y variable (intercept, slopes), i.e. row-wise; the two-level conditional likelihood uses another order: `lav_mvreg_cl_stat_perm()` |
| categorical WLS.obs | thresholds and minus means, slopes, variances (numeric), correlations; continuous: means, vech(cov) |
| vech | column-wise lower triangle: `lav_mat_vech()` (R/lav_matrix.R) |

### Parameters and constraints

| Item | Meaning |
|---|---|
| free (table) | 0 = fixed, else the number of the free parameter |
| m.free.idx[[mm]], x.free.idx[[mm]] | cells of matrix mm (both triangles if symmetric), and the matching elements of x |
| x.unco.idx, nx.unco | as if simple equality constraints were free; equal to x.free.idx otherwise |
| ceq.simple.only | equal labels share one free number (ceq.simple = TRUE; default FALSE). x has nx.free < nx.unco elements; K = ceq.simple.K; gradient and Delta are in the unco space until ceq_simple = TRUE |
| eq.constraints | only linear `==` constraints and no inequality: x = K z + k0 (eq.constraints.K = null space of ceq.JAC, eq.constraints.k0). nx.free is NOT reduced; @optim$x has the full length |
| other constraints | nonlinear or inequality: `nlminb_constr()`; con.jac (attributes ceq.idx, cin.idx, inactive.idx) and con.lambda are stored in @Model |
| parsing | `lav_con_parse()` (R/lav_constraints.R), `lav_pt_con_def()`, `lav_pt_con_ceq()`, `lav_pt_con_ciq()` (R/lav_partable_constraints.R) |
| set / get x | `lav_model_set_parameters()`, `lav_model_get_parameters()`, `lav_model_x2glist()` (R/lav_model_utils.R). Always use these: they also update dependent cells (theta, delta, psi of composites) |

### Parameterization, scaling, mean structure

| Item | Fact |
|---|---|
| parameterization "delta" (default) | delta is a parameter; residual variances of ordered variables are computed: `lav_lisrel_residual_variances()` |
| "theta" | theta is a parameter; delta is computed: `lav_lisrel_delta()`. Not available with composites |
| MML, FML | neither is applied in `lav_model_set_parameters()` |
| rescale.data | R/lav_rescale.R: variables are divided by powers of two, refit, solution mapped back (`lav_rescale_data()`, `lav_rescale_mono()`); one level, raw continuous data, LISREL, no penalty only |
| optim.parscale | R/lav_model_estimate_scale.R: `lav_model_est_parscale()`; the optimizer sees x * scale AFTER packing of the equality constraints |
| units and convergence | the gradient is also checked in the standardized metric (`lav_model_est_dx_factor()`); a solution that only fails this check has the attribute "suspect", and `lav_step11_estoptim()` rejects it only if another attempt has a lower value. ULS: the scaled attempts multiply the objective function (`lav_model_est_fx_factor()`), but not the stored fx, dx and multipliers |
| meanstructure = FALSE | no `~1` rows, no nu / alpha in GLIST; `lav_model_mu()` returns zeros; `lav_model_loglik()` uses the sample means. @SampleStats@mean still exists. Forced TRUE by missing "ml" / two.stage, conditional.x, two-level, categorical, growth, sample_mean, groups |
| fixed.x | x.idx marks the x columns; their part is subtracted from the log-likelihood and their rows in A1 / Gamma are zero |

## 5. The effect of a bug

```mermaid
flowchart LR
  samp["sample statistics"] --> obj["objective function, gradient"]
  h1["h1 moments"] --> tests
  samp --> h1
  impl["implied moments: lav_model_sigma(), lav_model_mu(), ..."] --> obj
  obj --> est["estimates"]
  delta["Jacobian: lav_model_delta()"] --> info["information"]
  h1info["h1 information, Gamma"] --> info
  info --> se["standard errors"]
  h1info --> tests["test statistics"]
  est --> tests
  tests --> fit["fit measures"]
  est --> scores["lavPredict()"]
  est --> resid["residuals, lavInspect()"]
  info --> mi["modindices(), lavTestScore()"]
```

| If this is wrong | These results change |
|---|---|
| `lav_samp_from_data()`, `lav_samp_from_moments()`, `lav_data_full()` | everything; compare `lavInspect(fit, "sampstat")` with a direct computation |
| `lav_pt_vnames()`, `lav_pt_flat()`, `lav_model_pt()` | which parameters exist, the order of the variables, the degrees of freedom, and so everything |
| `lav_start()` | nothing, if the optimizer converges to the same solution. But fixed parameters (covariates with fixed.x = TRUE) keep their start values: then the estimates and tests are wrong (N25) |
| `lav_model_sigma()`, `lav_model_mu()`, `lav_model_th()`, `lav_lisrel_sigma()`, `lav_lisrel_ibinv()` | estimates, standard errors, tests, scores, residuals |
| `lav_model_grad()`, `lav_model_omega()` | convergence; the observed information, because it is the numerical derivative of the gradient; score tests |
| `lav_model_delta()`, `lav_lisrel_dimplied_dx()` | expected and first-order information (standard errors), robust tests, modification indices; estimates for the least-squares estimators |
| `lav_model_h1_info()` and the functions that it calls | standard errors, scaled tests, modification indices; not the estimates |
| `lav_samp_gamma()`, `lav_object_gamma()` | robust standard errors and scaled tests; estimates only for WLS (weight matrix) |
| `lav_h1_implied_logl()`, `lav_h1_logl()` | the chi-square with missing data and for two levels, the unrestricted log-likelihood, start values and bounds |
| `lav_model_loglik()` | logLik(), AIC(), BIC(), and the chi-square for two levels |
| `lav_test_df()`, `lav_pt_ndat()` | degrees of freedom: p-values, RMSEA, CFI, TLI |
| `lav_object_baseline()`, `lav_pt_indep_or_unrestricted()` | CFI, TLI and similar measures only |
| `lav_lisrel_eyetax()`, `lav_lisrel_eyetax3()`, `lav_model_yhat()` | predictions and residuals of `lavPredict()`, and `lavResiduals()` for cases |
| `lav_predict_eta_normal()`, `lav_predict_eta_ebm_ml()` | scores, their standard errors, and everything in `lavPredict()` that uses them |

### The call graph

[callgraph.csv](callgraph.csv) contains all calls between the functions of the
package. It is generated, and

```sh
Rscript dev/scripts/callgraph.R impact lav_samp_gamma
Rscript dev/scripts/callgraph.R slot YLp
```

list the direct callers of a function and the exported functions that can reach
it, and the functions that read and write a slot. Limits:

- **Computed names** are not visible: `get(name)`, `do.call(name, ...)`. The
  rotation criteria (`lav_mat_rotate_*`) are added by hand in the script.
  S4 methods (`summary(lavaan)`) and S3 methods that are registered in
  `NAMESPACE` are included. Functions that are only passed as an argument have
  the kind "name".
- **Slots** are not visible: a function that writes a wrong value into
  `@SampleStats` changes the result of every function that reads it, without
  any call between them. Therefore use the command `slot`, and section 2.
- **Cycles**: about 200 functions call each other in a cycle, because
  `lavaan()` is also called by functions that it calls, and by functions such
  as `lavInspect()`. Nearly everything can reach them. The command `impact`
  sorts the exported functions by the number of calls in between; long chains
  say little.
- **Settings**: a call only matters in some settings (one estimator, one type
  of data). Section 3 says which.

## 6. Common traps

These caused most of the bugs in [findings.md](findings.md). Check them in every
change, and in the series of `dev/bench/`.

| Trap | What goes wrong | Examples |
|---|---|---|
| **Block instead of group** | With two levels, block b = (g - 1) * 2 + l. Code that uses g as an index of a list per block takes the matrices of another group or level; with one level nobody notices | L13, L14, L15, N65, N107, N122 |
| **The first group decides** | A flag or a matrix is taken from group 1, or a flag is reset in the loop over the groups | N104, N105, N163, N167 |
| **Order of the variables** | It differs between the syntax, the data, the groups, the levels, and with conditional.x. Match by name | L7, N25, N48, N52, N84, N134, N143 |
| **Order of the groups** | Blocks in the syntax, `group.label`, lists of matrices, and several data sets can have different orders | N61, N85, N86 |
| **Labels in the group column** | With `group:` blocks, the column `group` of a parameter table contains the labels of the syntax, also numbers, not positions. Use `lav_pt_group_idx()` for the positions and `lav_pt_group_values()` for the values | N61 |
| **N or N - 1** | See section 4. The factor depends on the estimator, `likelihood=`, weights and groups | N69, N77 |
| **Units of the total** | The sum over all cases, the mean per case, per group, or per cluster: matrices with different scales are combined | N28, N71 |
| **Weights and clusters** | A new branch forgets `wt`, `cluster_idx`, or both. Rule: frequency weights equal replicated rows | N11, N54, N70, N75, N76, N78, N80, N81, N115, N118, N123, N144, N148, N154, N158, N179 |
| **Dummy latent variables** | Observed variables in regressions are rows of psi, beta and alpha. Their loadings of 1 are not measurement; their residuals are not in theta | L23 to L27, N1, N12, N40 |
| **Conditional or joint moments** | With conditional.x = TRUE the moments are given the covariates. Rule for ML: the results are those of conditional.x = FALSE | L8, N34, N47, N64, N70 |
| **Covariates in several roles** | At both levels, dependent at one of them, with a variance in the syntax, or missing | N42, N48, N50, N51, N57, N58, N60 |
| **Nonzero means** | Data with means of 0 hide a missing intercept | L10, L27, N2, N31, N82, N90, N113, N126, N127, N161, N185 |
| **Scaling factors (delta)** | Ordered variables have a latent response with variance 1 / delta^2; it is not 1 in several groups or with the theta parameterization | L28, N83, N147 |
| **Fixed thresholds in the code** | A limit such as 1e-6 or the default tolerance of a generalized inverse, that ignores the units of the variables or N | N28, N41, N45, N138, N139, N148, N165, N175 |
| **Very small probabilities** | Compute on the log scale; do not replace them by a floor | L1, L2, N8, N9 |
| **Options that are silently ignored** | An unsupported combination must stop or warn | N54, N68, N70, N154, N160, N184 |
| **The parameterization of a model** | The same model can have a fixed loading, a fixed variance or another order of the variables. Values copied by parameter name then belong to another model, and the Hessian of the parameters is another one where the gradient is not zero. Compare the implied statistics | N125, N133, N171 |
| **Quiet failures** | `try()` without a check, or a needless `NA` | N27, N43 |
| **Units of the variables** | The estimates can be wrong, with `converged = TRUE`, if the variables have very large or small units. Rule: common units change neither the test nor the standardized solution | N172, N173, N174 |
| **Two steps of sam()** | Parameters, constraints, defined parameters and covariances can belong to the first step, the second one, or both | N126, N162, N169, N170 |
| **Late evaluation of the arguments** | R evaluates `data` when it is used first. What `lavaan()` stores before that (the seed) does not belong to the data | N168 |

## 7. The official guide

Outdated or wrong statements in `inst/understanding_lavaan_internals.R` (all other
commands run without an error):

| Line(s) | Statement | Fact |
|---|---|---|
| 31, "will become the default soon" | ceq_simple | default is still FALSE |
| 79 | 18 steps | the step numbers still fit, but there are more now: marker check, two-level WLS statistics, fit by level, backend |
| 145-147 | cache only for PML and MML | also random slopes (rs) and response patterns (pat) for categorical data |
| 149-154 | estimation functions | also l.bfgs.b, `lav_model_est_rbm()`, rescaled fit, `nlminb_constr()`, `lav_mvn_cl_rs_em_h0()` |
| 217-218 | @Fit not used | still created in every fit |
| 221-228 | call of `lav_object_independence()` | fails (hidden by try): lavpartable is now needed, "is.list(partable) is not TRUE" |
| 347 | cov: element per group | correct, but for two-level it is the total covariance |
| 355 | @Cache only PML, MML | see above |
| 372 | implied per group | per block |
| 387 | h1$implied is used for lavInspect(fit, "implied") | wrong: "implied" reads @implied; h1$implied is used for "sampstat" and "h1" |
| 399-409 | 5 main functions, one of them in xxx_fsr.R | that file does not exist; fsr is now a sam_method of `sam()` |
| 419-421 | zzz_OLDNAMES.R has e.g. computeExpectedInformation | old names are now in three files: R/zzz_OLDNAMES.R, R/zzz_OLD_NONEXPORTED.R, R/zzz_old_long_names.R; computeExpectedInformation only occurs there in a comment (line 4) |
| 460-505 | copy of the objective function | the real one first undoes the scaling (x / scale, scale is per packed parameter), then unpacks the equality constraints (here the other way round), then pd.lv, penalty; it also divides MML by ntotal; `lav_model_objective()` has no verbose argument |

## 8. What was not checked

Most facts were read from the code; the important ones (steps, slots, factors N
and 2, constraints) were confirmed with small models. In addition:

- Two-level categorical (R/lav_muthen2007.R, R/lav_model_wls_2l_cat.R), sam(), penalty, shrinkage, alignment, IV / JS / MGM, backend: only the call structure was read, no numbers were checked.
- lavPredict(): the table comes from the dispatch code and a call graph; not every type x method x level combination was run.
- "Default for" in the vcov table: read in the options code, run only for ML, MLR, WLSMV, cluster=.
- Section 3i was read from the if-chain; only a few `what` values were run.
