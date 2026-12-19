# KimNIRA 0.4.5.1

**Kinetic Ising Model + NodeIdentifyR Algorithm**

KimNIRA fits temporal networks to binary intensive longitudinal data, such as ecological momentary assessment (EMA) and experience sampling (ESM) data. It estimates how a sustained change in one node would affect the whole network.

**Intervention rankings** describe how much the average proportion of active nodes changes. **Stability landscapes** show how probability shifts across low and high levels of activation. Both summaries come from the same fitted model and can be compared before and after each intervention.

| Research question | Start with | Inspect |
|---|---|---|
| Which symptoms predict later symptoms? | `fitKIM()` | Directed lagged coefficients and retained edges |
| Which target gives the largest projected reduction? | `runKIMNIRA()` | Total, direct and spillover benefits |
| Does the intervention change the shape of the distribution? | `kimBistability()`, `kimPlotLandscape()` | Modes, troughs, barriers and the proportion of participants with multiple modes |
| Which activation phase is more stable? | `kimPhaseStability()` | `stability1`, `stability2`, `stability_diff` and `status` |
| How does phase stability change for each person? | `kimPersonPhaseStability()` | Individual baseline, post-intervention values and changes |
| How slowly does the fitted system approach stationarity? | `kimMixing()` | Second eigenvalue modulus and relaxation time |

[Example script](Empirical%20Illustration/tutorial_kimNIRA.R) · [Example data](Empirical%20Illustration/ema_long.xlsx) · [Study materials](https://osf.io/wfjrn/)

## Contents

- [Installation](#installation) and [data requirements](#data-requirements)
- [Quick start](#quick-start)
- [Stability landscapes and phase stability](#stability-landscapes-and-phase-stability)
- [Model fitting and network plots](#model-fitting-and-network-plots)
- [Intervention analysis](#intervention-analysis)
- [Rank stability and Monte Carlo error](#rank-stability-and-monte-carlo-error)
- [Model diagnostics](#model-diagnostics)
- [Function reference](#function-reference)
- [Tutorial](#tutorial) and [version history](#version-history)

## Installation

Use R 4.1 or later. The example reads an Excel workbook, draws networks with `qgraph` and combines plots with `patchwork`.

```r
install.packages(c("remotes", "readxl", "qgraph", "patchwork"))
remotes::install_github("kingfly51/KimNIRA")
```

GitHub installs the published version. To use a local release, install the dependencies and choose the archive for your platform.

```r
install.packages(c("lme4", "sandwich", "ggplot2", "tidyr", "readxl", "qgraph", "patchwork"))

# Windows binary built with R 4.4.1
install.packages("KimNIRA_0.4.5.1.zip", repos = NULL, type = "win.binary")

# Alternatively, install the R source archive.
# install.packages("KimNIRA_0.4.5.1.tar.gz", repos = NULL, type = "source")
```

```r
library(KimNIRA)
packageVersion("KimNIRA")
```

These examples use 0.4.5.1. For local development, run `pkgload::load_all(".")` from the repository root. Parallel bootstrap workers need the same version installed in their R library.

## Data requirements

Supply a long-format data frame with one row per assessment.

| Column or setting | Requirement |
|---|---|
| Nodes | Numeric 0/1 variables. Use `NA` for missing states. |
| Participant | A participant identifier passed to `id`. |
| Time | Use `dayvar` and `beepvar`, or provide the original assessment index or timestamp in `time`. Each participant and assessment time must identify a unique row. Keep IDs and timing fields complete. |
| Observations | The default `min_obs = 10` requires at least ten eligible lagged pairs per participant. |
| Overnight transitions | With day and beep indices, `allow_overnight = FALSE` retains only within-day transitions. Preserve gaps in the original schedule. |

Inspect `fit$transition_types` before interpreting trajectories. The example estimates a morning-to-evening transition. Each projected step repeats that transition rule. Converting a sequence of steps into calendar days would require a model for overnight dynamics as well.

## Quick start

Download the repository for the [workbook](Empirical%20Illustration/ema_long.xlsx). Run the following from the directory containing `DESCRIPTION` and `R/`.

```r
library(KimNIRA)
library(readxl)

ema_long <- read_excel("Empirical Illustration/ema_long.xlsx")
symptoms <- c("Dep", "Loneliness", "RIS", "Stress", "SA", "Anx")

fit <- fitKIM(
  data = ema_long, vars = symptoms, id = "BH",
  dayvar = "dayvar", beepvar = "beepvar", allow_overnight = FALSE,
  between_person = "re", screen = "fdr", fdr_q = 0.10,
  estimate_between = TRUE, person_mean_adjustment = FALSE,
  verbose = TRUE
)

res <- runKIMNIRA(fit, method = "exact", intervention_type = "alleviating",
                  intervention_sd = 2, verbose = FALSE)

res$summary[, c("node", "benefit", "direct_benefit", "spillover_benefit", "rank")]

land_iv <- kimBistability(res, mean_field = FALSE, verbose = FALSE)
kimPlotLandscape(land_iv, conditions = c("baseline", "Loneliness", "Anx"),
                 per_state = FALSE, type = "potential")
kimPhaseStability(land_iv, threshold = 3)
```

The example retains **95 participants and 1,711 morning-to-evening pairs**. With the same logit shift at each target, the model ranks Loneliness first. Mean activation falls from 56.87% to 49.40%, a projected reduction of 7.47 percentage points. The landscape shows which symptom counts gain or lose probability under that shift.

## Stability landscapes and phase stability

### From symptom counts to a landscape

For a network of $p$ binary nodes, let $K$ be the number active at a given time. Each configuration has a stationary probability under the fitted KIM. KimNIRA adds the probabilities of configurations with the same $K$, then averages the count distributions across participants. The potential at each count is

$$
U(K) = -\log P(K).
$$

A peak in the probability curve is a minimum in the potential curve. The mean activation used for NIRA is $E(K)/p$. Two interventions can yield similar means while assigning different probabilities to high symptom counts.

```r
# A fitted model gives the baseline landscape.
land <- kimBistability(fit, mean_field = FALSE, verbose = FALSE)
land$count_distribution
land$modes
land$troughs
land$barriers
land$population_vs_within

# A NIRA result reuses the fitted model and the dose for each target.
land_iv$interventions
kimPlotLandscape(land_iv, conditions = c("baseline", symptoms),
                 per_state = FALSE, type = "probability")
kimPlotLandscape(land_iv, conditions = c("baseline", symptoms),
                 per_state = FALSE, type = "potential")

# Recover the mean activation and the probability of at least four active nodes.
d <- land_iv$count_distribution
by(d, d$condition, function(z) {
  c(mean_activation = sum(z$K * z$probability) / length(symptoms),
    prob_four_or_more = sum(z$probability[z$K >= 4]))
})
```

For the fixed logit shift in the quick start, the same calculation gives the following model projections.

| Condition | Mean proportion active | Probability of at least four active symptoms |
|---|---:|---:|
| Baseline | 56.87% | 47.61% |
| Shift Loneliness | 49.40% | 38.18% |
| Shift Anx | 50.72% | 40.76% |

The cutoff of four illustrates a question about the upper end of the distribution. You can choose it independently of the phase split below.

**Choosing the vertical scale.** With `per_state = FALSE`, the probability at $K$ is the total probability of exactly $K$ active nodes. With `per_state = TRUE`, the plot divides this probability by $\binom{p}{K}$ to show the average probability of a single configuration at that count. For six nodes there are 20 configurations with three active nodes. If $P(3)=0.218$, the two plots show 0.218 and about 0.0109, respectively. Phase stability uses the original count distribution.

### Modes, barriers and relaxation

| Output | How to read it |
|---|---|
| `land$count_distribution` | Each row contains `condition`, `K`, `probability` and `U`. |
| `land$modes`, `land$troughs`, `land$barriers` | Baseline peaks of the count distribution, the counts at the separating troughs and the corresponding barrier heights. |
| `land$population_bimodal` | Whether the population distribution has at least two retained modes. |
| `land$persons`, `land$population_vs_within` | Mode counts and barriers for distinct participant patterns, their weights and the weighted share with multiple modes. |
| `land$state_modes` | Configurations with at least 1% probability and no more probable single-node neighbor. |
| `land_iv$interventions` | For each target, the dose, projected mean activation, signed effect, number of modes, largest barrier and `share_persons_bimodal`. |
| `land$spectral`, `land$mean_field` | Spectral diagnostics for the exact chain and, when requested with `mean_field = TRUE`, fixed points of the approximate mean-field map. |

Between two peaks, the barrier is the log ratio of the smaller peak probability to the intervening trough probability. The default `min_barrier = 0.1` merges peaks separated by a smaller barrier. This choice affects which peaks are counted. The underlying stationary distribution stays the same.

```r
mix <- kimMixing(fit)
print(mix)
# For all distinct participant patterns, use kimMixing(fit, persons = "all").
```

`lambda2` is the second-largest eigenvalue modulus of the transition matrix. Values near one imply slow relaxation. The relaxation time is $-1/\log |\lambda_2|$ in model steps. The default calculation uses the typical participant's intercepts and lag coefficients.

A finite KIM with finite coefficients has a unique stationary distribution. Multiple peaks can suggest metastability. Participant heterogeneity can also produce multiple peaks in the population curve. Inspect the individual patterns and relaxation times before drawing conclusions about within-person switching.

### Low- and high-activation phases

`kimPhaseStability()` follows the phase scoring rule of Cui et al. (2026). The default split is `ceiling(p / 2)`. With six symptoms and `threshold = 3`, the low phase contains counts 0–2 and the high phase contains counts 3–6.

```r
ps <- kimPhaseStability(land_iv, threshold = 3)
ps[, c("condition", "stability1", "stability2", "stability_diff", "status")]
ps[, c("condition", "K_min1", "K_max1", "K_min2", "K_max2")]
```

| Indicator | Definition |
|---|---|
| `stability1` | In the low phase, the potential rise from the leftmost local minimum to the first local maximum to its right. |
| `stability2` | In the high phase, the potential rise from the rightmost local minimum to the last local maximum to its left. |
| `stability_diff` | `stability1 - stability2`. A positive value favors the low-activation phase. A negative value favors the high-activation phase. |
| `K_min1`, `K_max1`, `K_min2`, `K_max2` | The counts selected for the two potential differences. |
| `status` | Indicates whether each phase has the required extrema. Boundaries can be extrema. |

**Read the status with the score.** A phase without a maximum facing the split receives zero. An unavailable minimum or non-finite potential can give `NA`. In the example, both baseline scores are zero at a split of three because both phases report `no_facing_maximum`. These zeros alone give no evidence for two equally stable basins.

After shifting Anx, the high phase has a small potential rise of 0.0238 from $K=5$ to $K=4$. This is below the default barrier cutoff of 0.1, so the full landscape still has one retained mode. The example illustrates why a nonzero phase score alone cannot establish bimodality.

### Participant-level phase stability

```r
pp <- kimPersonPhaseStability(fit, threshold = 3)
head(pp)
table(attr(pp, "status"))

# Reuse a target's fitted dose and compare each person with their own baseline.
pp_iv <- kimPersonPhaseStability(res, target = "Loneliness", threshold = 3)
head(pp_iv)
head(attr(pp_iv, "baseline"))
head(attr(pp_iv, "change"))
table(attr(pp_iv, "status"))
```

Each row contains `id`, `stability1`, `stability2` and `stability_diff`. The `change` attribute gives the post-intervention value minus that participant's baseline. Each person's landscape uses their effective intercepts and, when fitted, their own lag coefficients. Scoring the population distribution and averaging individual scores can yield different results because the extrema are selected after the distribution is formed.

Cui, J., Lunansky, G., Lichtwarck-Aschoff, A., Mendoza, N., & Hasselman, F. (2026). Quantifying the stability landscapes of psychological networks. *Behavior Research Methods, 58*, 68.

## Model fitting and network plots

### Random effects and edge screening

Each node has a logistic regression for its next state given the current binary states. Rows of the matrix $J$ are outcomes and columns are predictors. For example, `fit$J["Dep", "Loneliness"]` is the lagged coefficient from Loneliness to Dep.

- `between_person = "re"` fits a random intercept for each outcome and shares lag coefficients across participants.
- `between_person = "res"` adds participant-specific lag coefficients. With `slope_structure = "auto"`, KimNIRA uses a full covariance structure below six nodes and a diagonal one from six nodes onward. Inspect `fit$slope_singular` for boundary fits.

The first stage estimates the candidate lagged coefficients. Screening applies to cross-node edges. The second stage refits each outcome using the retained predictors without a penalty. Autoregressive terms are retained under the standard screening rules.

| `screen` | Selection rule |
|---|---|
| `"fdr"` | Benjamini–Hochberg adjustment across cross-node tests at `fdr_q` (default 0.10) |
| `"bonferroni"` | Bonferroni correction at `alpha`. The old name `"significance"` is deprecated. |
| `"uncorrected"` | Unadjusted two-sided Wald tests at `alpha` (default 0.05) |
| `"none"` | Include all lagged predictors |

### Optional adjustment for participant means

The default `person_mean_adjustment = FALSE` uses raw lagged states. Stable differences between participants can contribute to the temporal coefficients. The separately estimated between-person network describes associations among participant means.

```r
# Optional sensitivity analysis using the same eligible pairs
fit_pm <- fitKIM(
  data = ema_long, vars = symptoms, id = "BH",
  dayvar = "dayvar", beepvar = "beepvar", allow_overnight = FALSE,
  between_person = "re", screen = "fdr", fdr_q = 0.10,
  person_mean_adjustment = TRUE, estimate_between = FALSE,
  verbose = FALSE
)
head(fit_pm$lag_person_means)
fit_pm$person_mean_coefficients
```

With `TRUE`, each regression includes the participant means of all lagged predictors as fixed covariates in both stages. The means come from the predictor side of eligible pairs. In this example, only mornings paired with an evening contribute. If overnight pairs are included, eligible evening predictors also contribute.

The predictors retain their 0/1 coding. The time-invariant contribution of the means enters each participant's baseline for exact calculations, Monte Carlo trajectories and landscapes. Only the raw lagged states can have random slopes. This option provides a sensitivity analysis. Its ability to separate within-person and between-person effects in short binary series needs further evaluation.

### Inspect the fitted model

| Field | Meaning |
|---|---|
| `fit$temporal_network`, `fit$between_network` | Directed lagged network and descriptive network of participant means estimated with `qgraph::EBICglasso()` |
| `fit$h`, `fit$person_shifts`, `fit$person_sd` | Average effective intercepts, person-specific deviations and their standard deviations |
| `fit$person_J` | Person-specific lag matrices under `"res"` |
| `fit$support`, `fit$edge_table` | Retained edges and first-stage results by source and outcome |
| `fit$stage1_beta`, `fit$stage1_se`, `fit$stage1_p` | First-stage estimates, standard errors and unadjusted two-sided Wald probabilities |
| `fit$screen`, `fit$screen_threshold` | Screening method and threshold |
| `fit$n_lag_pairs`, `fit$transition_types`, `fit$pair_summary` | Number, timing and eligibility of observation pairs |
| `fit$person_constant`, `fit$node_zero_var` | Constant participant-level outcomes and nodes with no outcome variation across the sample |
| `fit$node_fit_failed` | Failed outcomes recorded by older versions. Refit these models before projecting interventions. |
| `fit$spectral_radius_star` | Local mean-field diagnostic. Use `kimMixing()` for the spectrum of the exact chain. |

### Network plots and centrality

```r
p_temporal <- kimPlotNetwork(fit, type = "temporal")
p_between  <- kimPlotNetwork(fit, type = "between")
kimPlotAllNetworks(fit)

cent <- kimCentrality(fit, use_ggplot = TRUE)
cent$temporal
cent$between
cent$plots$temporal
cent$plots$between
```

The temporal measures separate incoming and outgoing strength and expected influence. The between-person measures include strength, closeness, betweenness and expected influence.

## Intervention analysis

### Fixed logit shifts and equal probability changes

In the quick start, every target receives the same sustained intercept shift of `-2 * sd(fit$h)`, one target at a time. A given shift in log odds can produce different changes in probability. The following calculation calibrates a separate dose for each target.

```r
res1 <- runKIMNIRA(
  fit, method = "exact", dose_scale = "probability",
  target_dp = 0.10, calibrate_on = "stationary",
  intervention_type = "alleviating", verbose = FALSE
)
diag(res1$node_changes)
res1$summary[, c("node", "benefit", "direct_benefit", "spillover_benefit", "rank")]
```

Each target's own mean stationary activation probability falls by ten percentage points. In the example, Anx ranks first under this dose definition. To check the achieved stationary changes, read the diagonal of `node_changes`. The `delta_p` column describes a conditional probability change at the typical intercept with all preceding states zero. Use `calibrate_on = "intercept"` to calibrate that conditional change.

For an alleviating intervention, `benefit` is the reduction in the mean proportion active. The target's own reduction divided by $p$ gives `direct_benefit`. The summed reduction across the other nodes divided by $p$ gives `spillover_benefit`. These two contributions add up to the total.

```r
# List every target tied for first place.
res$summary$node[res$summary$rank == 1L]

# Compare rankings across logit shifts and probability changes.
dose <- kimDoseResponse(fit, deltas = c(-0.5, -1, -2), target_dp = 0.10,
                        calibrate_on = "stationary")
dose$top1
dose$rank_agreement
kimPlotDoseResponse(dose)
```

You can also pass a scalar `delta` to `runKIMNIRA()`, a vector in `fit$vars` order or a vector naming every node exactly once. Exact rankings treat numerical differences up to 1e-12 within a rank group as ties, or 1e-9 after stationary probability calibration. Reported effect values retain their precision.

### Pathway decomposition

```r
dc <- kimPathwayDecomposition(res)
print(dc[, c("node", "effect_full", "direct", "spillover", "propagation",
             "feedback", "self_persistence", "out_strength", "out_ei")],
      digits = 3, row.names = FALSE)
```

| Column | Interpretation |
|---|---|
| `effect_full` | Change in mean activation under the original model. Negative values indicate a reduction. |
| `direct`, `spillover` | Signed contributions of the target and of the remaining nodes |
| `propagation` | Full effect minus the effect after removing outgoing cross-node edges |
| `feedback` | Full effect minus the effect after removing incoming cross-node edges |
| `self_persistence` | Full effect minus the effect after removing the target's autoregressive edge |
| `rank_nira`, `rank_out_strength`, `half_time` | Intervention rank, out-strength rank and the first step reaching half the magnitude of the stationary effect |

Each edge-removal comparison recomputes both baseline and intervention. The three contrasts can overlap and do not sum to the total effect.

### NIRA and trajectory plots

```r
p_nira <- kimPlotNIRA(res, perturbation_type = "alleviating")
p_n <- kimPlotNIRA(res, perturbation_type = "alleviating", effect = "spillover")
p_traj_summary <- kimPlotTrajectory(res, type = "summary")
p_traj_node <- kimPlotTrajectory(res, type = "node", target = res$ranked_targets[1])
p_traj_diff <- kimPlotTrajectory(res, type = "diff")
p_traj_panel <- kimPlotTrajectory(res, type = "panel")
print(p_nira)
print(p_traj_node)
```

### Paired Monte Carlo estimation

The exact engine enumerates $2^p$ configurations. One dense transition matrix alone takes about $8\times 4^p$ bytes. The default limit is 12 nodes. A larger model can use paired Monte Carlo estimation for intervention effects. The landscape functions still require exact enumeration.

```r
res_mc <- runKIMNIRA(fit, method = "mc", intervention_type = "alleviating",
                     intervention_sd = 2, verbose = FALSE)
p_nira_mc <- kimPlotNIRA(res_mc, p_adjust = "BH")
p_spaghetti <- kimPlotTrajectory(res_mc, type = "spaghetti", n_traces = 50)
```

Individual simulated paths are available only from Monte Carlo results. Significance markers in the Monte Carlo NIRA plot reflect numerical precision. Exact NIRA calculations are deterministic and have no such markers.

## Rank stability and Monte Carlo error

**Rank stability** asks whether a target would rank similarly if the sample of participants changed. The bootstrap resamples participants and refits the model. **Phase stability** describes the shape of a fitted landscape. The two analyses use different quantities.

```r
boot <- kimStabilityBootstrap(
  obj = res, data = ema_long, n_boot = 100, seed = 2025,
  parallel = TRUE, ncores = 6, progress = TRUE
)
boot$stat
boot$rank_proportions
p_stab <- kimPlotStability(boot, high = length(symptoms))
p_delta <- kimDeltaPlot(boot)
print(p_stab)
print(p_delta)
```

The tutorial uses 100 resamples for a trial run. Adjust the number of workers to your machine or set `parallel = FALSE`. Check failed refits before interpreting intervals or rank proportions.

**Monte Carlo error** measures the variation across repeated numerical runs of the same fitted model. `mc_sd` estimates the run-to-run standard deviation. `mc_se_mean` describes the precision of the average across those runs.

```r
mc_err <- kimMCError(res_mc, n_runs = 20)
mc_err$stat
mc_err$plot
```

## Model diagnostics

### Contemporaneous dependence

The synchronous KIM assumes that the next states of the nodes are conditionally independent given the current states and participant-specific parameters. Multiplying the node probabilities gives each joint transition probability. Residual dependence can affect the resulting stationary distribution, projected intervention effects and stability landscapes.

```r
cont <- kimContemporaneousCheck(fit, ema_long)
print(cont)
cont$cluster_tests
cont$coefficients
cont$cluster_se
cont$tests
```

For each outcome, the diagnostic adds the other same-occasion symptoms centered within participant to a regression that already includes lagged states, their participant means and the participant means of the other same-occasion symptoms.

For repeated observations, inspect `cluster_tests` and its `status` column. The joint Wald tests use participant-clustered HC1 covariance estimates with a finite-cluster correction. Their chi-squared approximation relies on enough independent participants. The conventional likelihood-ratio tests in `tests` ignore clustering. Holm adjustment applies across outcomes separately for each method.

In the example, all six clustered tests remain significant after Holm adjustment. Interpret the rankings and landscapes as projections under the fitted transition model. The diagnostic leaves that model unchanged.

### Does adding a second lag improve prediction?

`kimMarkovCheck()` compares lag 1 with lags 1 and 2 together on the same complete triplets. The example has **two assessments per day and excludes overnight transitions**. It cannot supply three consecutive eligible observations. The following commands are for a dataset and fit with suitable triplets.

```r
# mk <- kimMarkovCheck(fit, ema_long)
# print(mk)
# mk$settings$person_mean_adjustment
# mk$nodes
# mk$fit_diagnostics
```

The diagnostic automatically inherits `person_mean_adjustment` from `fitKIM()`. With `FALSE`, or an older fit without the setting, the comparison uses the raw lagged states. With `TRUE`, both regressions include the lag-1 participant means and the joint model also includes the lag-2 means. Each fold excludes the validation block and its `cv_gap` buffer before computing training means and scaling parameters. Only these training values are used for validation.

A positive gain means the added lag reduced held-out log loss within known participants. Inspect `complete`, `issue_details` and `fit_diagnostics`. This comparison cannot establish the Markov property.

## Function reference

| Function | Purpose |
|---|---|
| `fitKIM()` | Fit a multilevel kinetic Ising model with optional edge screening and participant means |
| `kimPlotNetwork()` | Plot one temporal or between-person network |
| `kimPlotAllNetworks()` | Compare both networks with a shared layout |
| `kimCentrality()` | Compute temporal and between-person centrality |
| `runKIMNIRA()` | Rank targets with exact stationary probabilities or paired Monte Carlo estimation |
| `kimPlotNIRA()` | Show total or spillover effects |
| `kimPlotTrajectory()` | Plot summary, node, difference, panel or individual simulated trajectories |
| `kimPathwayDecomposition()` | Examine direct and spillover effects and edge-removal contrasts |
| `kimDoseResponse()` | Compare rankings across doses and scales |
| `kimPlotDoseResponse()` | Plot target ranks by dose |
| **`kimBistability()`** | Compute stationary landscapes, modes, barriers and intervention summaries |
| **`kimPlotLandscape()`** | Plot count probabilities or potentials, optionally per configuration |
| **`kimPhaseStability()`** | Score low and high phases for each condition |
| **`kimPersonPhaseStability()`** | Obtain participant-level phase scores and intervention changes |
| **`kimMixing()`** | Calculate the second eigenvalue modulus and relaxation time |
| `kimStabilityBootstrap()` | Resample participants and refit to assess effects and rankings |
| `kimPlotStability()` | Display bootstrap rank proportions |
| `kimDeltaPlot()` | Plot bootstrap effect estimates and confidence intervals |
| `kimMCError()` | Estimate Monte Carlo variation across runs |
| `kimContemporaneousCheck()` | Test residual same-occasion dependence |
| `kimMarkovCheck()` | Compare first- and second-order predictors on held-out observations |
| `kimSelectionStats()` | Assess edge recovery when the true coefficient matrix is known |
| `kimChanceLevel()` | Calculate chance levels for target-recovery measures |
| `kim_compute_delta()` | Convert an intercept SD multiplier to a signed logit shift |
| `kim_delta_prob_table()` | Summarize conditional probability changes at the all-zero preceding state |
| `kim_init_states()` | Draw initial binary states |
| `kim_step()` | Advance a set of states by one synchronous step |
| `kim_trajectory()` | Generate trajectories from specified initial states |

### Lower-level examples

```r
delta <- kim_compute_delta(fit$h, intervention_sd = 2, type = "alleviating")
kim_delta_prob_table(fit$h, delta, fit$vars)
kimChanceLevel(p = length(symptoms), k = 3L)

# In a recovery study with a known coefficient matrix J_true:
# kimSelectionStats(fit, truth = J_true)

# Optional simulation for a single set of intercepts and lag coefficients:
# s0 <- kim_init_states(fit$h, n_sim = 5000, vars = fit$vars)
# s1 <- kim_step(s0, fit$J, fit$h)
# paths <- kim_trajectory(s0, fit$J, fit$h, n_steps = 30)
```

## Tutorial

Open [tutorial_kimNIRA.R](Empirical%20Illustration/tutorial_kimNIRA.R) in the repository's **Empirical Illustration** folder. Run it section by section to follow model fitting, plots, intervention comparisons, pathway decomposition, uncertainty, landscapes and diagnostics. The final section combines four figures with `patchwork`.

The full script runs Monte Carlo estimation, a participant bootstrap and repeated Monte Carlo calculations. For a shorter exact analysis, use the [quick start](#quick-start) and [landscape examples](#stability-landscapes-and-phase-stability). The [participant-mean sensitivity script](Empirical%20Illustration/person_mean_sensitivity.R) compares the default and adjusted models. The repository includes the scripts and workbook separately from the installable R archives.

## Version history

- **0.4.5.1** improves checks for failed node models, node labels, support matrices and dose matching. It handles numerical ties in exact rankings, preserves closely spaced doses and displays probability doses in a separate panel.
- **0.4.5** makes `kimMarkovCheck()` inherit the participant-mean setting and estimate means within each training fold.
- **0.4.4.1** corrects cross-node true-negative counts and aligns labeled axes in edge-recovery calculations.
- **0.4.4** adds optional participant-mean adjustment to both fitting stages, off by default.
- **0.4.3** adds participant-clustered Wald tests and standard errors to the contemporaneous diagnostic.
- **0.4.2** adds individual phase stability, including baseline scores and participant-specific changes after intervention.
- **0.4.1** adds first-stage p-values, the cross-node edge table and unadjusted screening.
- **0.4.0** introduces two-stage edge selection and unpenalized refitting.

## License

GPL-3
