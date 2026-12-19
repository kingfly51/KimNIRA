# =============================================================================
# KimNIRA tutorial using ema_long.xlsx
# =============================================================================
# Run the sections in order from the repository root or the example folder.
# Sourcing the entire file also runs Monte Carlo estimation and the bootstrap.
# The README lists the packages needed for the plots and the combined figure.

# For local development, run one of these from the repository root.
# pkgload::load_all(".")
# devtools::install(".")

library(KimNIRA)

# options(KimNIRA.max_exact_p = 14L)
# Raise the default limit of 12 nodes only if memory permits.

library(readxl)
input <- file.path("Empirical Illustration", "ema_long.xlsx")
if (!file.exists(input)) input <- "ema_long.xlsx"
ema_long <- read_excel(input)
# length(unique(ema_long$BH))

symptoms <- c("Dep", "Loneliness", "RIS", "Stress", "SA", "Anx")

## Fit the KIM

fit <- fitKIM(data             = ema_long,
              vars             = symptoms,
              id               = "BH",
              dayvar           = "dayvar",
              beepvar          = "beepvar",
              allow_overnight  = FALSE,      # Keep within-day transitions only
              between_person   = "re",       # "res" adds random slopes
              screen           = "fdr",
              fdr_q            = 0.10,
              estimate_between = TRUE,
              person_mean_adjustment = FALSE,
              verbose          = TRUE)

# Optional sensitivity analysis for either "re" or "res".
# Set person_mean_adjustment = TRUE above to add the participant means of
# all lagged predictors to both fitting stages. Here these are the morning
# observations in eligible morning-to-evening pairs. The lagged states stay 0/1.
# fit$lag_person_means
# fit$person_mean_coefficients

## Inspect the fitted model

fit$temporal_network     # J[to, from] links 'from' at t to 'to' at t + 1
fit$between_network      # Network of participant means (qgraph::EBICglasso)
fit$h                    # Mean effective intercepts on the logit scale
fit$support              # Logical p x p matrix of retained edges
fit$edge_table           # First-stage tests and selection of cross-node edges
fit$n_lag_pairs          # Number of lagged pairs used for estimation
fit$transition_types     # Check which observation intervals define one step
fit$person_sd            # SD of the person-specific intercepts for each node
fit$person_constant      # Participant-node combinations with constant outcomes
fit$node_fit_failed      # Failed nodes in older fits. Current fits stop on failure.
fit$spectral_radius_star # Spectral radius of the local mean-field linearization

# If several transitions are pooled (e.g., beep 1 -> 2 and beep 2 -> 1),
# a step may span different intervals. Interpret multistep trajectories with care.

## Network plots and centrality

# Plot either the temporal network or the between-person network.
p_temporal <- kimPlotNetwork(fit, type = "temporal")
p_between  <- kimPlotNetwork(fit, type = "between")

# Display both networks side by side.
kimPlotAllNetworks(fit)

# Temporal network: in-strength, out-strength and incoming/outgoing expected influence.
# Between-person network: strength, closeness, betweenness and expected influence.
cent <- kimCentrality(fit, use_ggplot = TRUE)

cent$temporal
cent$between
cent$plots$temporal
cent$plots$between

## Exact NIRA with a fixed logit shift

# The default alleviating shift is -2 * sd(fit$h) (Lunansky et al., 2022).
res <- runKIMNIRA(fit, method = "exact",
                  intervention_type = "alleviating",
                  intervention_sd = 2, verbose = FALSE)

cat("Top-ranked target(s)", paste(res$summary$node[res$summary$rank == 1], collapse = ", "), "\n\n")
print(res$summary[, c("node", "benefit", "direct_benefit", "spillover_benefit", "rank")],
      digits = 4, row.names = FALSE)

## Monte Carlo NIRA with the same fixed logit shift

res_mc <- runKIMNIRA(fit, method = "mc",
                     intervention_type = "alleviating",
                     intervention_sd = 2, verbose = FALSE)

cat("Top-ranked target(s)", paste(res_mc$summary$node[res_mc$summary$rank == 1], collapse = ", "), "\n\n")
print(res_mc$summary[, c("node", "benefit", "direct_benefit", "spillover_benefit", "rank")],
      digits = 4, row.names = FALSE)

## Exact NIRA with an equal probability change

res1 <- runKIMNIRA(fit, method = "exact",
                   dose_scale = "probability",
                   target_dp = 0.10,
                   calibrate_on = "stationary",   # Or "intercept"
                   intervention_type = "alleviating",
                   verbose = FALSE)

cat("Top-ranked target(s)", paste(res1$summary$node[res1$summary$rank == 1], collapse = ", "), "\n\n")
print(res1$summary[, c("node", "benefit", "direct_benefit", "spillover_benefit", "rank")],
      digits = 4, row.names = FALSE)

# Each target's own stationary probability should fall by 0.10.
diag(res1$node_changes)

# Optional comparison across several logit shifts and an equal-probability dose.
# dose <- kimDoseResponse(fit, target_dp = 0.10, calibrate_on = "stationary")
# dose$top1
# kimPlotDoseResponse(dose)

### Pathway decomposition: why does a node rank first?

# effect_full      Change in mean activation. Negative values indicate relief.
# direct           Change at the target divided by p
# spillover        Sum of changes at the other nodes divided by p
# propagation      Full effect minus the effect with outgoing cross-edges removed
# feedback         Full effect minus the effect with incoming cross-edges removed
# self_persistence Full effect minus the effect with the target's self-loop removed
# Other columns include out_strength, out_ei, autoregressive, baseline_probability,
# rank_nira, rank_out_strength and half_time. The three removal contrasts can overlap.

dc <- kimPathwayDecomposition(res)
print(dc[, c("node", "effect_full", "direct", "spillover", "propagation",
             "feedback", "self_persistence", "out_strength", "out_ei")],
      digits = 3, row.names = FALSE)

## NIRA plots

p_nira <- kimPlotNIRA(
  res,
  perturbation_type = "alleviating"
)
print(p_nira)

p_n <- kimPlotNIRA(
  res,
  perturbation_type = "alleviating",
  effect = "spillover"
)
print(p_n)

p_nira_mc <- kimPlotNIRA(
  res_mc,
  perturbation_type = "alleviating"
)
print(p_nira_mc)

## Trajectory plots

p_traj_summary <- kimPlotTrajectory(res, type = "summary")
p_traj_node    <- kimPlotTrajectory(res, type = "node", target = res$ranked_targets[1])
p_traj_diff    <- kimPlotTrajectory(res, type = "diff")
p_traj_panel   <- kimPlotTrajectory(res, type = "panel")
# Individual simulated paths are available only for Monte Carlo results.
p_spaghetti    <- kimPlotTrajectory(res_mc, type = "spaghetti", n_traces = 50)

print(p_traj_summary)
print(p_traj_node)
print(p_traj_diff)
print(p_traj_panel)
print(p_spaghetti)

## Rank stability under participant resampling

boot <- kimStabilityBootstrap(
  obj      = res,
  data     = ema_long,
  n_boot   = 100,          # Use a small trial run before increasing this number
  seed     = 2025,
  parallel = TRUE,         # Workers need the same installed version of KimNIRA
  ncores   = 6,            # Adjust to your machine or set parallel = FALSE
  progress = TRUE
)

p_stab <- kimPlotStability(boot, high = length(symptoms))
print(p_stab)

## Bootstrap effects and confidence intervals

# The bars show each target's effect with a 95% interval.
# With stars = "auto", the stars refer to comparisons with zero.
p_delta <- kimDeltaPlot(boot)
print(p_delta)

## Monte Carlo error for a single run

# Repeat the Monte Carlo calculation to estimate run-to-run variation.
# Use the participant bootstrap above to assess sampling uncertainty.
mc_err <- kimMCError(res_mc, n_runs = 20)
print(mc_err$stat)       # Effect, mc_sd, mc_se_mean and the +/- 2 SD range
print(mc_err$plot)

## Model diagnostics

# Mixing and relaxation. The relaxation time is measured in model steps.
mix <- kimMixing(fit)
print(mix)

# Stability landscape at baseline. Examine the modes and the barriers between them.
land <- kimBistability(fit)
print(land)

p_land2 <- kimPlotLandscape(
  land,
  per_state = TRUE,          # Mean probability per configuration, P(K) / choose(p, K)
  type      = "probability"  # Use per_state = FALSE to plot P(K) itself
)
print(p_land2)

land$count_distribution    # Probability and potential at each active-node count K
land$modes                 # Baseline peaks of P(K)
land$troughs               # Counts at the troughs between retained peaks
land$barriers              # Barrier heights in natural-log units
land$population_vs_within  # Compare the population curve with individual patterns
land$persons               # Mode counts and barrier heights by participant pattern
land$spectral              # Second eigenvalue modulus and relaxation time

# To specify the intervention directly, for example:
# land2 <- kimBistability(fit, delta = -1, targets = symptoms)
# land2$interventions

# Reuse the fitted model and the doses from the exact NIRA analysis.
land_iv <- kimBistability(res,min_barrier = 0.01)
land_iv$interventions      # Changes in activation, modes and barriers by target

# land_iv$count_distribution[land_iv$count_distribution$condition == "Loneliness", ]
# land_iv$count_distribution[land_iv$count_distribution$condition == "Anx", ]

p_land3 <- kimPlotLandscape(
  land_iv,
  conditions = c("baseline", "Dep", "Loneliness", "RIS", "Stress", "SA", "Anx"),
  per_state = FALSE,         # Use the total probability at each count K
  type      = "potential"    # U(K) = -log P(K)
)
print(p_land3)

# Phase stability before and after each intervention (Cui et al., 2026).
# With threshold = 3, the low phase covers K = 0, 1, 2 and the high phase K = 3 to 6.
ps <- kimPhaseStability(land_iv, threshold = 3)
print(ps)  # stability1, stability2 and stability_diff = stability1 - stability2
# Check status. A phase with no facing maximum receives a score of zero.

# Participant-level phase stability at baseline and after shifting one target.
pp <- kimPersonPhaseStability(fit, threshold = 3)
head(pp)
table(attr(pp, "status"))

pp_iv <- kimPersonPhaseStability(res, target = res$ranked_targets[1], threshold = 3)
head(pp_iv)
head(attr(pp_iv, "baseline"))
head(attr(pp_iv, "change"))   # Post-intervention minus baseline for each person

# Contemporaneous dependence. Do the other symptoms at the response occasion
# add information beyond the lagged states and participant means?
cont <- kimContemporaneousCheck(fit, ema_long)
print(cont)
cont$cluster_tests    # Participant-clustered Wald tests for repeated observations
cont$cluster_se       # Cluster-robust standard errors
cont$coefficients     # Rows are outcomes and columns are same-occasion predictors
cont$tests            # Conventional likelihood-ratio tests without clustering
# Significant residual dependence challenges the joint transition assumption.

# First-order Markov check. The function compares lag 1 with lags 1 and 2 together.
# It inherits person_mean_adjustment from fitKIM() and uses training-fold means.
# This example has two observations per day and excludes overnight transitions,
# so it provides no eligible triplets. Run these lines only with suitable data.
# mk <- kimMarkovCheck(fit, ema_long)
# print(mk)
# mk$settings$person_mean_adjustment
# mk$fit_diagnostics

### Combine the four plots

library(patchwork)
library(ggplot2)

combined_plot <- (p_traj_summary | p_traj_node) /
  (p_nira         | p_stab) +
  plot_annotation(
    tag_levels = 'A',    # Label the panels (A), (B), (C) and (D)
    tag_prefix = '(',
    tag_suffix = ')',
    title = "",
    theme = theme(plot.title = element_text(size = 6, face = "bold", hjust = 0.5))
  )

print(combined_plot)
