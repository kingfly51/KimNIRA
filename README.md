# KimNIRA 0.4.5.1

KimNIRA fits a kinetic Ising model (KIM) to repeated binary observations and extends the NodeIdentifyR algorithm (NIRA) to temporal networks. It ranks simulated intervention targets by the projected change in the mean proportion of active symptoms under a sustained shift in one node’s intercept.

The [source repository](https://github.com/kingfly51/KimNIRA) includes an empirical illustration. The [study materials](https://osf.io/wfjrn/) accompany the manuscript.

## Installation

Use R 4.1 or later. Choose one installation method. For the workbook example, install `readxl`. Network plots and the descriptive between-person network use `qgraph`.

### From GitHub

```r
install.packages(c("remotes", "readxl", "qgraph"))
remotes::install_github("kingfly51/KimNIRA")
```

This command installs the version currently published on GitHub. The lag-order diagnostic inherits the person-mean option from version 0.4.5 onward. The examples below use the safeguards in 0.4.5.1. If GitHub still has an earlier version, install the local release.

### From a local release

Install the dependencies once. Run the installation command for your platform from the directory containing the downloaded archive.

```r
install.packages(c("lme4", "sandwich", "ggplot2", "tidyr", "readxl", "qgraph"))

# Option A. Windows binary built using R 4.4.1
install.packages("KimNIRA_0.4.5.1.zip", repos = NULL, type = "win.binary")

# Option B. Source package for Windows, macOS or Linux
# install.packages("KimNIRA_0.4.5.1.tar.gz", repos = NULL, type = "source")
```

### Run the example

```r
library(KimNIRA)
packageVersion("KimNIRA")
stopifnot(packageVersion("KimNIRA") >= "0.4.5.1")
```

Download and extract the repository archive to get the [English tutorial](Empirical%20Illustration/tutorial_kimNIRA.R) and [example workbook](Empirical%20Illustration/ema_long.xlsx). The binary and source installation packages omit these files. Set your working directory to the extracted folder containing `DESCRIPTION` and `R/`, then run the tutorial.

```r
source("Empirical Illustration/tutorial_kimNIRA.R")
```

The default workflow fits the model and computes exact projections. Optional sections are controlled by switches near the top of the script. For local development, use `pkgload::load_all(".")` in the package root. Parallel bootstrap workers require an installed copy of the same version.

## Data and timing

Use long format with one row per assessment. Keep the original participant, day, and occasion identifiers even if some observations are missing. Each node must be numeric and coded 0 or 1. Use `NA` for missing values. Each participant needs at least `min_obs` eligible pairs, ten by default.

Use `dayvar` and `beepvar` for scheduled assessments or `time` for an ordered time index. For data with two assessments per day, excluding overnight transitions retains morning-to-evening pairs. Check `fit$transition_types` before interpreting a model step. Repeated applications of a morning-to-evening transition do not represent successive calendar days.

## Fit the model

Run the example from the root of the downloaded repository. The example workbook is in the repository’s `Empirical Illustration` directory.

```r
library(KimNIRA)
ema_long <- readxl::read_excel(file.path("Empirical Illustration", "ema_long.xlsx"))
symptoms <- c("Dep", "Loneliness", "RIS", "Stress", "SA", "Anx")

fit <- fitKIM(
  data = ema_long, vars = symptoms, id = "BH",
  dayvar = "dayvar", beepvar = "beepvar",
  allow_overnight = FALSE, min_obs = 10L,
  between_person = "re", screen = "fdr", fdr_q = 0.10,
  person_mean_adjustment = FALSE,
  estimate_between = TRUE, verbose = FALSE
)

fit$n_lag_pairs
fit$transition_types
fit$temporal_network
fit$between_network
fit$node_fit_failed
```

- `between_person = "re"` fits a random intercept for each outcome. Use `"res"` for random intercepts and slopes. With automatic slope structure, the model uses a diagonal covariance specification at six or more nodes.
- `screen = "fdr"` applies Benjamini–Hochberg screening to off-diagonal coefficients. Alternatives are `"bonferroni"`, `"uncorrected"` and `"none"`. Autoregressive terms are retained. The second stage refits the selected model without penalization.
- `estimate_between = TRUE` estimates a separate descriptive network by applying EBIC graphical lasso to correlations of participants’ symptom means. It does not enter the intervention calculation.

By default, the temporal regressions use raw lagged states. The fitted coefficients may reflect both within-person variation and stable differences between participants. The random intercepts and the separate between-person network do not fully separate these sources of variation.

### Optional person-mean adjustment

Set `person_mean_adjustment = TRUE` in `fitKIM()` to enable this option. The default is `FALSE`. Both fitting stages include the person means of all lagged predictors as fixed covariates, alongside the raw states. Only off-diagonal lagged coefficients enter screening. For the twice-daily example, the means use mornings with eligible evening outcomes. When overnight transitions are included, eligible evening predictors also contribute. The last observation of a series cannot contribute as a predictor without an eligible outcome.

```r
fit_pm <- fitKIM(
  data = ema_long, vars = symptoms, id = "BH",
  dayvar = "dayvar", beepvar = "beepvar", allow_overnight = FALSE,
  between_person = "re", screen = "fdr", fdr_q = 0.10,
  person_mean_adjustment = TRUE, estimate_between = FALSE, verbose = FALSE
)
main <- runKIMNIRA(fit, method = "exact", verbose = FALSE)
adjusted <- runKIMNIRA(fit_pm, method = "exact", delta = main$delta, verbose = FALSE)
```

The adjustment covariates are standardized for fitting. Estimates are returned on the original scale. A convergence error stops the adjusted fit. With common slopes, rewriting the model in terms of deviations from participant means and the means themselves yields coefficients J and J + G. The matrix G is stored in `fit_pm$person_mean_coefficients`. The means in `fit_pm$lag_person_means` are held fixed in all simulations and recalculated for participant bootstrap refits. For random-slope fits, only the raw lagged states have random slopes. The person means stay in the fixed part of the model. This adjustment leaves the conditional independence assumption unchanged.

The example holds the logit dose fixed across fits. Applying the default dose rule separately can yield different doses because the dispersion of the intercepts can change. See the [person-mean sensitivity script](Empirical%20Illustration/person_mean_sensitivity.R) for both contrasts and an equal-probability comparison.

### Inspect the fit

| Output | Interpretation |
|---|---|
| `fit$J[i, j]` | Conditional lagged coefficient from node j to node i |
| `fit$h` | Intercepts, denoted by *b* in the manuscript |
| `fit$support`, `fit$edge_table` | Retained edges and first-stage off-diagonal screening results |
| `fit$stage1_beta`, `fit$stage1_se`, `fit$stage1_p` | First-stage coefficients, standard errors and unadjusted Wald probabilities |
| `fit$person_sd`, `fit$person_constant` | Intercept variation and participant–outcome combinations with no variation |
| `fit$node_fit_failed` | Legacy record of failed outcomes. New fits stop on failure. |
| `fit$spectral_radius_star` | Local linearization diagnostic |

```r
kimPlotNetwork(fit, type = "temporal")
kimPlotNetwork(fit, type = "between")
cent <- kimCentrality(fit, use_ggplot = TRUE)
cent$temporal
cent$between
```

Node labels can include spaces or punctuation. If a fitted model fails to converge or cannot identify the requested lag coefficients, `fitKIM()` stops and names the outcome. Check for constant or duplicated predictors and sparse transitions. A singular random-effects fit is a separate warning that a variance may be near zero or a correlation near its boundary.

## Check contemporaneous dependence

```r
cont <- kimContemporaneousCheck(fit, ema_long, p_adjust = "holm")
print(cont)
cont$cluster_tests
cont$tests
cont$coefficients
cont$cluster_se
```

For each response node, the reduced auxiliary logistic regression includes the lagged states, their person means, and the person means of the other response-occasion states. The full regression adds the other response-occasion states centered within participant. The joint test evaluates whether those additional coefficients are zero.

For repeated measurements, use `cluster_tests`. The Wald test uses a participant-clustered HC1 covariance matrix with a finite-cluster adjustment. Its chi-squared approximation requires many independent participants. The conventional likelihood-ratio tests in `tests` ignore clustering. Holm adjustment applies separately across outcomes for each method. Check `status` for rank deficiencies or unavailable results. Rows of the coefficient and standard-error matrices index outcomes, and columns index same-occasion predictors.

The synchronous KIM multiplies node-wise probabilities to obtain joint transition probabilities. Residual dependence calls this assumption into question. The diagnostic does not change the fitted model, identify causal direction or establish how rankings would change under another model.

## Compare projected interventions

```r
res <- runKIMNIRA(
  fit, method = "exact", intervention_type = "alleviating",
  intervention_sd = 2, verbose = FALSE
)
res$ranked_targets
res$summary[, c("node", "benefit", "direct_benefit", "spillover_benefit", "rank")]

res_prob <- runKIMNIRA(
  fit, method = "exact", intervention_type = "alleviating",
  dose_scale = "probability", target_dp = 0.10, calibrate_on = "stationary",
  verbose = FALSE
)
res_prob$ranked_targets
kimPathwayDecomposition(res)
kimPlotNIRA(res)
kimPlotTrajectory(res, type = "node", target = res$ranked_targets[1])
```

The default dose applies the same logit shift to each candidate target in turn. The probability dose calibrates a separate shift to achieve the requested change in each target’s stationary activation probability. Direct benefit is the reduction at the target divided by the number of nodes. Spillover benefit is the summed reduction at the remaining nodes divided by the same number. Larger positive benefits indicate larger projected reductions. The ranking depends on the model and dose.

For node-specific shifts, supply an unnamed vector in `fit$vars` order or name every entry exactly once. A scalar applies to all candidate targets. For exact calculations, benefits within 1e-12 of the largest value in a rank group share that rank. The tolerance is 1e-9 for stationary probability calibration because the shifts are obtained numerically. The reported benefit values retain their full precision. Use `res$summary$node[res$summary$rank == 1L]` to list all top-ranked targets.

For an exact solution, the transition matrix has 2^p rows and 2^p columns. The default size limit is 12 nodes. For larger networks, use paired Monte Carlo simulation and examine numerical precision.

```r
res_mc <- runKIMNIRA(fit, method = "mc", intervention_type = "alleviating",
                     intervention_sd = 2, verbose = FALSE)
kimMCError(res_mc, n_runs = 20)
```

## Sampling uncertainty and model diagnostics

```r
boot <- kimStabilityBootstrap(res, data = ema_long, n_boot = 100,
                              seed = 2025, parallel = FALSE)
kimPlotStability(boot, high = length(symptoms))
kimDeltaPlot(boot)

land <- kimBistability(res)
land$count_distribution
land$interventions
kimPlotLandscape(land, per_state = FALSE, type = "potential")
kimMixing(fit)
kimPhaseStability(land, threshold = 3)
kimPersonPhaseStability(res, target = "Loneliness", threshold = 3)
```

The bootstrap resamples participants and refits the model. Monte Carlo error describes numerical variability. Neither addresses misspecification of the joint transition probabilities.

A network state is one binary configuration. The stationary distribution assigns probabilities to configurations. For the landscape, probabilities are grouped by the active symptom count *K* and averaged over participants. The plotted potential is −log P(*K*). A shallow second minimum in a population curve does not establish individual bistability or switching rates.

### Check the incremental value of a second lag

Starting with 0.4.5, `kimMarkovCheck()` automatically reads the person-mean option from the settings saved by `fitKIM()`. Set it once in the main fit. The diagnostic compares a lag-1 model and a joint lag-1/lag-2 model on identical complete triplets and within-participant validation blocks.

| Option saved by `fitKIM()` | Lag-1 regression | Joint regression |
|---|---|---|
| `FALSE` or a legacy fit with no setting | Raw lag-1 states | Raw lag-1 and lag-2 states |
| `TRUE` | Raw lag-1 states and their participant means | Both sets of raw lagged states and separate participant means for each lag |

For every fold, participant means are recomputed using only the training triplets left after the validation block and its `cv_gap` buffer are removed. The same training means and scaling parameters are used for held-out observations. Means stored by the full-data fit are never used for validation. Means and optional response-time context are fixed effects under both `"re"` and `"res"`. Only raw lagged states can have random slopes.

Both regressions include all predictors for the corresponding lag orders. They do not reuse the main model's selected edge set. With adjustment enabled, the gain describes the joint contribution of lag-2 states and their training-fold means.

The following example assumes a separate data frame `study` with the named columns and enough eligible within-day triplets. The supplied twice-daily workbook cannot be used with this timing rule. Keep overnight transitions excluded when required by the research design.

```r
fit3 <- fitKIM(
  data = study, vars = symptoms, id = "BH",
  dayvar = "dayvar", beepvar = "beepvar", allow_overnight = FALSE,
  between_person = "re", person_mean_adjustment = TRUE,
  estimate_between = FALSE, verbose = FALSE
)
check3 <- kimMarkovCheck(fit3, study, n_folds = 5L, cv_gap = 2L)
check3$settings$person_mean_adjustment
check3$overall
check3$nodes
check3$fit_diagnostics
```

A positive gain means that the joint model reduced held-out log loss. This comparison concerns interpolation within previously observed participants. It cannot establish the Markov property. Check `complete`, `issue_details` and the fit diagnostics before interpreting a recommendation.

## Additional functions

| Task | Functions |
|---|---|
| Evaluate a range of doses | `kimDoseResponse()`, `kimPlotDoseResponse()` |
| Calculate and inspect intercept shifts | `kim_compute_delta()`, `kim_delta_prob_table()` |
| Compare selection results with known simulation parameters | `kimSelectionStats()` |
| Compute chance agreement | `kimChanceLevel()` |
| Generate binary trajectories | `kim_init_states()`, `kim_step()`, `kim_trajectory()` |

See the package help for individual arguments, for example `?kimContemporaneousCheck`. The repository includes a longer example in `Empirical Illustration/tutorial_kimNIRA.R`.

## Version history

- **0.4.5.1** checks node fits, preserves node labels and support ordering, validates dose names, and prevents close doses from overwriting each other. It also handles numerical ties in exact rankings and the direction of pathway benefits when some shifts are zero. Response nodes are excluded from validation context predictors.
- **0.4.5** makes `kimMarkovCheck()` inherit `person_mean_adjustment` from `fitKIM()`. Adjustment is fold-specific and remains off for legacy fits and unadjusted models.

- **0.4.4.1** excludes autoregressive positions from the true-negative count when scoring cross-symptom edges. The scorer aligns row and column labels independently. Optional person-mean adjustment remains off by default.

- **0.4.4** adds optional person-mean adjustment to `fitKIM()`. It is off by default.

- **0.4.3** adds participant-clustered Wald tests and standard errors while retaining the conventional likelihood-ratio output.
- **0.4.2** adds participant-level phase stability summaries before and after intervention.
- **0.4.1** adds an off-diagonal edge table and an unadjusted screening option.
- **0.4.0** introduces two-stage selection and re-estimation.

## License

GPL-3.
