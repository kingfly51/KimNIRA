# =============================================================================
# fitKIM.R  ----  KIM estimator (Kinetic Ising Model for dynamic networks)
#
# Model:
#   For symptom i of person k at measurement t:
#     P(s_ik(t+1) = 1 | s_k(t)) = sigma( h_i + a_ki + sum_j J_ij * s_jk(t) )
#   where a_ki is the person baseline (deviation from the typical person).
#   With mean adjustment, the baseline also contains the fixed contribution
#   of the person's lagged predictor means. These stay fixed during simulation.
#
# `between_person` chooses how a_ki is handled. Only two options are offered:
#   "re"  : random intercept a_ki ~ N(0, tau_i^2) (lme4::glmer). Default.
#           Partial pooling; the natural multilevel form.
#   "res" : random intercept AND random slopes, i.e. person k also gets their
#           own transition matrix J_k = J + u_k. Answers "what if people differ
#           in the temporal relations themselves, not only in their baseline
#           levels?". slope_structure = "diag" (independent slope variances) or
#           "full" (slope covariance matrix); the default "auto" picks "full"
#           below 6 nodes and "diag" from 6 nodes on, mirroring mlVAR's default
#           rule, because correlated slope blocks are routinely singular.
#
# Edge screening (`screen`)
#   A cell of J is kept only if it is distinguishable from zero; the kept cells
#   are then refitted WITHOUT a penalty so the reported weights carry no
#   shrinkage. This is the two-stage ("relaxed lasso") structure, and the
#   screening rule was chosen from a simulation study. Only the p(p-1)
#   off-diagonal cells are candidates: the diagonal (self-persistence) is
#   structural and is always retained.
#     "fdr"          (default) Benjamini-Hochberg over the p(p-1) off-diagonal
#                    cells, at level `fdr_q`. It matched Bonferroni wherever
#                    edges were detectable and kept usable power when they were
#                    not.
#     "bonferroni"   Bonferroni at level `alpha` over the off-diagonal cells;
#                    higher specificity, lower power on weak edges.
#                    ("significance" was the pre-0.4.1 name; it is still
#                    accepted as a deprecated alias.)
#     "uncorrected"  unadjusted two-sided p <= `alpha` over the off-diagonal
#                    cells; no multiplicity control (highest power, highest
#                    false-discovery burden).
#     "none"         no screening: every cell is a candidate (the old dense
#                    behaviour, and what `screen = "none"` reproduces).
#
# What the fit carries, in addition to the population (J, h):
#   support       : p x p logical, the cells that survived screening
#   stage1_beta   : the unpenalised coefficients that were screened
#   stage1_se     : their standard errors
#   stage1_p      : their unadjusted two-sided Wald p-values (diagonal stored
#                   too, but never screened)
#   edge_table    : off-diagonal cells as a data frame (from, to, beta, se, p,
#                   selected)
#   screen_threshold : the |z| cut-off (Bonferroni) or the nominal level (FDR,
#                    uncorrected)
#   person_shifts : n_persons x p matrix with centered baseline deviations,
#                   including the person-mean contribution if requested.
#   person_sd     : length-p vector of per-node SD of a_ki.
# The (J, h + person_shifts) combination defines the population generative
# model used for *population-average* (marginal) intervention simulation.
# For "res", person_J replaces J per person in the same way, and the mean of
# person_J over persons is exactly J (the slopes are centred like the intercepts).
# =============================================================================


# -----------------------------------------------------------------------------
# Internal helper: between-subject (cross-sectional, EBICglasso) network
# -----------------------------------------------------------------------------
.estimate_between_kim <- function(data, vars, id, gamma = 0.5, verbose = TRUE) {

  .null_result <- function(dropped = character(0))
    list(network = NULL, dropped_nodes = dropped)

  if (!requireNamespace("qgraph", quietly = TRUE)) {
    warning("Package 'qgraph' is required to estimate the between-subject network: ",
            "install.packages('qgraph'). Returning NULL.")
    return(.null_result())
  }

  person_ids <- unique(data[[id]])
  person_means <- do.call(rbind, lapply(person_ids, function(pid) {
    pdata <- data[data[[id]] == pid, vars, drop = FALSE]
    colMeans(pdata, na.rm = TRUE)
  }))
  rownames(person_means) <- person_ids
  colnames(person_means) <- vars
  n_persons <- nrow(person_means); n_vars <- length(vars)

  if (n_persons < n_vars + 1L) {
    warning("Number of persons (", n_persons, ") is less than variables + 1 (",
            n_vars + 1L, "). Returning NULL.")
    return(.null_result())
  }

  col_var      <- apply(person_means, 2, var, na.rm = TRUE)
  dropped_vars <- vars[col_var < 1e-10]
  valid_vars   <- vars[col_var >= 1e-10]
  if (length(dropped_vars) > 0L) {
    if (verbose) message("  Between-subject network: ",
                         length(dropped_vars), " node(s) dropped (zero between-person variance).")
    if (length(valid_vars) < 3L) return(.null_result(dropped_vars))
    person_means <- person_means[, valid_vars, drop = FALSE]
  }
  n_valid <- length(valid_vars)

  cor_mat <- cor(person_means, use = "pairwise.complete.obs")
  if (any(is.na(cor_mat))) { cor_mat[is.na(cor_mat)] <- 0
    warning("Correlation matrix contained NAs; set to 0.") }

  eig_vals <- eigen(cor_mat, only.values = TRUE)$values
  if (any(eig_vals <= 0)) {
    if (verbose) message("  Correlation matrix not positive definite; nearPD.")
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      cor_mat <- cor_mat + diag(n_valid) * (abs(min(eig_vals)) + 0.001)
      D_inv   <- diag(1 / sqrt(diag(cor_mat))); cor_mat <- D_inv %*% cor_mat %*% D_inv
    } else {
      cor_mat <- as.matrix(Matrix::nearPD(cor_mat, corr = TRUE, keepDiag = TRUE)$mat)
    }
    dimnames(cor_mat) <- list(valid_vars, valid_vars)
  }

  between_net_small <- tryCatch(
    qgraph::EBICglasso(S = cor_mat, n = n_persons, gamma = gamma,
                       returnAllResults = FALSE),
    error = function(e) { warning("EBICglasso failed: ", e$message); NULL })
  if (is.null(between_net_small)) return(.null_result(dropped_vars))

  if (length(dropped_vars) > 0L) {
    between_net <- matrix(NA_real_, n_vars, n_vars, dimnames = list(vars, vars))
    between_net[valid_vars, valid_vars] <- between_net_small
  } else {
    between_net <- between_net_small
    dimnames(between_net) <- list(vars, vars)
  }
  list(network = between_net, dropped_nodes = dropped_vars)
}


# -----------------------------------------------------------------------------
# Internal helper: fit ONE node of the multilevel transition model
# -----------------------------------------------------------------------------
# `keep` is the logical p-vector saying which lagged predictors enter this node's
# regression. Keep user labels separate from the formula's variable names.
.kim_fit_node <- function(y, Xlag, person, pids, keep, between_person,
                          slope_structure, control, mean_terms = NULL, outcome = "node") {
  Xs  <- Xlag[, keep, drop = FALSE]
  nms <- sub("^lag_", "", colnames(Xs))
  if (length(nms)) colnames(Xs) <- make.names(colnames(Xs), unique = TRUE)
  gd  <- data.frame(y = y, Xs, person = factor(person))
  rhs <- colnames(Xs)
  # Person means are adjustment covariates in both passes, even when the
  # corresponding lagged edge is absent. Only lagged states get random slopes.
  fixed <- rhs
  if (!is.null(mean_terms)) {
    gd <- cbind(gd, mean_terms)
    fixed <- c(colnames(mean_terms), rhs)
  }
  if (!length(fixed)) fixed <- "1"
  form <- if (between_person == "re" || !length(rhs)) {
    stats::as.formula(sprintf("y ~ %s + (1 | person)", paste(fixed, collapse = " + ")))
  } else {
    op <- if (slope_structure == "full") "|" else "||"
    stats::as.formula(sprintf("y ~ %s + (1 + %s %s person)",
                              paste(fixed, collapse = " + "),
                              paste(rhs, collapse = " + "), op))
  }
  # Never allow a failed node to become a row of zero coefficients.
  fit <- tryCatch(lme4::glmer(form, data = gd, family = stats::binomial,
                              control = control),
                  error = function(e) stop("Node '", outcome, "' failed: ",
                    conditionMessage(e), call. = FALSE))
  conv <- fit@optinfo$conv
  codes <- unlist(c(conv$opt, conv$lme4$code), use.names = FALSE)
  if (anyNA(codes) || any(codes != 0))
    stop("Node '", outcome, "' did not converge. Inspect the lme4 diagnostics.",
         call. = FALSE)
  co <- summary(fit)$coefficients
  missing_lags <- nms[!rhs %in% rownames(co)]
  if (length(missing_lags))
    stop("Lag coefficients cannot be identified for node '", outcome, "': ",
         paste(missing_lags, collapse = ", "),
         ". Check predictor variation and collinearity.", call. = FALSE)
  if (any(!is.finite(co[,1L])) || any(!is.finite(co[rhs,2L])) || any(co[rhs,2L] <= 0))
    stop("Invalid coefficient or lag standard error for node '", outcome, "'.",
         call. = FALSE)
  re <- lme4::ranef(fit)$person
  re <- re[match(pids, rownames(re)), , drop = FALSE]
  if (any(!is.finite(as.matrix(re))))
    stop("Invalid participant effects for node '", outcome, "'.", call. = FALSE)
  list(fit = fit, co = co, re = re, nms = nms, terms = rhs,
       singular = if (between_person == "res") lme4::isSingular(fit) else FALSE)
}


# -----------------------------------------------------------------------------
# Main estimation function
# -----------------------------------------------------------------------------

#' Fit a Kinetic Ising Model to multi-person binary EMA data
#'
#' Estimates the temporal interaction matrix J and intercept vector h with
#' conditional transition likelihood (node-wise multilevel logistic regressions).
#' `between_person` selects how the between-person heterogeneity a_ki is handled:
#' `"re"` (random intercepts; default) or `"res"` (random intercepts AND random
#' slopes, so each person also gets their own transition matrix).
#'
#' Edges are screened before the reported weights are computed: a cell of J is
#' kept only if it is distinguishable from zero, and the kept cells are then
#' refitted without a penalty. See `screen`.
#'
#' A failed node model, a convergence error or a non-identifiable lag
#' coefficient stops fitting. Remove constant or redundant predictors, or
#' revise the design, before interpreting a network. Random-effect boundary
#' fits are flagged separately. Legacy fits with failed nodes must be refitted
#' before intervention analysis.
#'
#' @param data Long-format data frame, one row per EMA measurement.
#' @param vars Character vector of binary (0/1) symptom variable names.
#' @param id Character, subject ID column. Default `"id"`.
#' @param time Original global measurement-index column, OR an actual Date/POSIX
#'   time column for advanced elapsed-time filtering. Integer numeric indices
#'   automatically detect missing scheduled occasions (1, 2, 4 is not continuous).
#'   Omit when using dayvar + beepvar. If neither is specified, a column named
#'   `time` is used for backward compatibility. Never renumber after missingness.
#' @param lags Integer lag distance. Default `1L`; a value of two uses only
#'   the second lag, not jointly the first and second lags.
#' @param between_person One of `"re"` (default) or `"res"`.
#'   `"re"` gives each person a random intercept per node (partial pooling).
#'   `"res"` adds random slopes, so each person also has their own transition
#'   matrix; see `slope_structure`.
#' @param person_mean_adjustment Logical. Default FALSE reproduces the original
#'   temporal model. TRUE adds each participant's means of all lagged binary
#'   predictors as fixed covariates in both estimation stages. Means use only
#'   the predictor rows of retained pairs. They are never screened or used as
#'   random slopes. This option is independent of `estimate_between`.
#'   Mean covariates are standardized over retained pairs for numerical
#'   stability. Returned coefficients and intercepts use the original scale.
#'   A failed fit or convergence error stops the adjusted analysis before
#'   unreliable estimates can be used for screening or simulation.
#'
#'   With adjustment the linear predictor for person k is
#'   `a + u[k] + G mean_x[k, ] + J[k] x` (matrix products). The observed
#'   lagged means are held fixed throughout all simulated conditions. For
#'   common slopes, the equivalent regression on deviations and means has
#'   coefficients J and J + G, respectively. G is a contextual coefficient
#'   matrix, distinct from the descriptive between-person network.
#'   The adjustment does not model residual contemporaneous associations.
#' @param slope_structure Only used when `between_person = "res"`. `"auto"`
#'   (default) mirrors the default rule of `mlVAR` for multilevel temporal
#'   networks: `"full"` (the complete slope covariance matrix) for fewer than six
#'   nodes and `"diag"` (independent slope variances) from six nodes on.
#'   Correlated slope covariances add p(p+1)/2 parameters per node on top of
#'   the p variances and are routinely singular. Passing `"diag"` or `"full"`
#'   explicitly always wins over the rule.
#' @param slope_warn_singular Warn when a `"res"` fit is singular.
#' @param screen How edges are screened before the reported weights:
#'   `"fdr"` (default) keeps cells whose unpenalised coefficient is significant
#'   under Benjamini-Hochberg control at level `fdr_q`, applied over the
#'   `p(p-1)` off-diagonal cells; `"bonferroni"` uses a Bonferroni-corrected
#'   level `alpha` over the same cells; `"uncorrected"` keeps cells with
#'   unadjusted two-sided `p <= alpha` (no multiplicity control); `"none"`
#'   screens nothing, so every cell is a candidate and J is dense (the
#'   behaviour of earlier versions). The deprecated alias `"significance"` is
#'   still accepted and maps to `"bonferroni"`. The diagonal (self-persistence)
#'   is never screened and is always retained.
#' @param support Optional p x p logical matrix of cells to keep. When supplied,
#'   it replaces `screen`: every `TRUE` cell enters the refit and every `FALSE`
#'   cell is fixed at zero. The diagonal is not treated specially, so callers
#'   who want to retain self-persistence must set it to `TRUE`. Intended for
#'   simulation studies that compare screening rules on a common support.
#'   Labeled axes are matched to the node names independently. Unlabeled
#'   axes use the order in `vars`. Missing entries are invalid.
#'   `NULL` (default) uses `screen`.
#' @param fdr_q Benjamini-Hochberg level for `screen = "fdr"`. Default `0.10`.
#' @param alpha Level for `screen = "bonferroni"` (family-wise, corrected over
#'   the `p(p-1)` off-diagonal cells) or `screen = "uncorrected"` (per-test,
#'   unadjusted). Default `0.05`.
#' @param min_obs Minimum lag pairs retained per subject. Default `10L`.
#' @param max_time_gap Maximum elapsed time between each adjacent recorded
#'   measurement in a lag window (NULL = no upper bound). For lags greater
#'   than one, checked per step, not on the total window duration.
#' @param min_time_gap Minimum elapsed time per adjacent measurement (NULL = no
#'   lower bound). Neither bound establishes a first-order Markov process.
#' @param gamma EBIC hyperparameter for the between-subject network.
#' @param seed Random seed (kept for reproducibility of any downstream sampling).
#' @param verbose Logical.
#' @param estimate_between Whether to additionally estimate a between-person network.
#' @param consec Compatibility/advanced option: a separate global integer
#'   schedule-index column, for example alongside a real timestamp.
#' @param dayvar,beepvar Optional day and within-day scheduled measurement columns.
#'   Together these replace time entirely: records are sorted by person, day
#'   and beep. Days must be integer study-day indices or Date; beeps start at
#'   one and preserve missing slots. Nonconsecutive within-day beeps are excluded.
#' @param allow_overnight Keep cross-day transitions when dayvar is supplied?
#'   Default FALSE.
#' @param beeps_per_day Planned number of measurements per day, only needed for
#'   overnight day/beep pairing without a global index. Never inferred from
#'   observed data.
#' @param time_unit Units for Date/POSIX time-gap bounds: auto, secs, mins, hours,
#'   days or weeks.
#'
#' @return A `"dynaNIRA_kim"` list with `J`, `h`, `support` (p x p logical, the
#'   cells that survived screening), `stage1_beta`/`stage1_se`/`stage1_p` (the
#'   unpenalised coefficients that were screened, their standard errors, and
#'   their unadjusted two-sided Wald p-values; `stage1_p` is `NA` where not
#'   estimable, and entirely `NA` when an external `support` was supplied),
#'   `edge_table` (a data frame with one row per off-diagonal cell: `from`,
#'   `to`, `beta`, `se`, `p`, `selected`), `screen_threshold` (the |z| cut-off
#'   for `"bonferroni"`, the nominal level for `"fdr"`/`"uncorrected"`, and
#'   `NA` otherwise), `person_shifts`, `person_sd`, `between_network`, spectral
#'   diagnostics, and call metadata.
#'
#'   `person_mean_adjustment` is also saved in `settings` for bootstrap refits.
#'   When TRUE, `lag_person_means` contains one row per participant in
#'   `person_ids` order. `person_mean_coefficients` stores G (outcomes by
#'   predictors), `fixed_intercept` stores a and `random_intercepts` stores
#'   u. Aliased mean terms are NA and make no additional contribution.
#'   `h` is the equal-person mean of the effective intercepts and
#'   `person_shifts` contains their centered deviations. `person_sd` then
#'   describes these combined deviations. To compare models at the same
#'   logit shift, supply the main model's `delta` to `runKIMNIRA`.
#'
#'   For `between_person = "res"` it additionally carries `person_J`
#'   (`n_persons x p x p`, person k's transition matrix, whose mean over persons
#'   is `J`), `slope_sd_est` (`p x p`, model-estimated random-slope SD: the
#'   quantity to report for "do slopes vary across persons?"), `slope_sd`
#'   (`p x p`, SD of the fitted deviations behind `person_J`, which is smaller
#'   because conditional modes are shrunk), `slope_varcorr` (per-node `VarCorr`
#'   table, including slope correlations when `slope_structure = "full"`), and
#'   `slope_singular` (per-node boundary-fit flag).
#'
#'   `person_constant` (`n_persons x p`) marks person-node cells whose outcome
#'   never varies. Under `"re"`/`"res"` such a person's random intercept is
#'   determined by shrinkage towards the population distribution rather than by
#'   their own data (the conditional mode is finite but prior-driven).
#'
#'   `spectral_radius_star` is the weighted-Jacobian spectral radius at the
#'   mean-field fixed point of the typical person; `spectral_radius_star_max` is
#'   its maximum over persons. Both are local, linearised heuristics; the exact
#'   relaxation time of the finite chain is given by [kimMixing()].
#' @export
fitKIM <- function(data,
                   vars,
                   id               = "id",
                   time             = NULL,
                   lags             = 1L,
                   between_person   = c("re", "res"),
                   slope_structure  = c("auto", "diag", "full"),
                   slope_warn_singular = TRUE,
                   screen           = c("fdr", "bonferroni", "uncorrected", "none"),
                   fdr_q            = 0.10,
                   alpha            = 0.05,
                   min_obs          = 10L,
                   max_time_gap     = NULL,
                   gamma            = 0.5,
                   seed             = 42L,
                   verbose          = TRUE,
                   estimate_between = TRUE,
                   min_time_gap     = NULL,
                   consec           = NULL,
                   dayvar           = NULL,
                   beepvar          = NULL,
                   allow_overnight  = FALSE,
                   time_unit        = "auto",
                   beeps_per_day    = NULL,
                   support          = NULL,
                   person_mean_adjustment = FALSE) {

  if (!is.logical(person_mean_adjustment) || length(person_mean_adjustment) != 1L ||
      is.na(person_mean_adjustment))
    stop("`person_mean_adjustment` must be TRUE or FALSE.")
  between_person  <- match.arg(between_person)
  slope_structure <- match.arg(slope_structure)
  # "significance" was the pre-0.4.1 name for Bonferroni screening. Normalise
  # before match.arg so the formal argument no longer advertises it, while old
  # scripts and saved settings keep working.
  if (length(screen) == 1L && identical(screen, "significance")) {
    warning("`screen = \"significance\"` is deprecated; use \"bonferroni\".",
            call. = FALSE)
    screen <- "bonferroni"
  }
  screen          <- match.arg(screen)
  if (length(lags) != 1L || !is.finite(lags) || lags < 1 ||
      lags != as.integer(lags) || min_obs < 2)
    stop("Invalid lags or min_obs.")
  if (fdr_q <= 0 || fdr_q >= 1) stop("`fdr_q` must be in (0, 1).")
  if (alpha <= 0 || alpha >= 1) stop("`alpha` must be in (0, 1).")

  if (!requireNamespace("lme4", quietly = TRUE))
    stop("between_person='", between_person,
         "' requires package 'lme4': install.packages('lme4')")

  if (!is.data.frame(data)) stop("`data` must be a data.frame.")
  if (!is.character(vars) || anyNA(vars) || any(!nzchar(vars)) ||
      anyDuplicated(vars) || length(vars) < 2L)
    stop("Use at least two distinct, nonempty node names.")
  if (anyDuplicated(names(data)[names(data) %in% c(vars,id,time,dayvar,beepvar,consec)]))
    stop("Selected data columns must have unique names.")
  miss <- setdiff(c(vars, id, time), names(data))
  if (length(miss) > 0) stop("Columns missing from data: ", paste(miss, collapse = ", "))
  non_binary <- vars[!vapply(vars, function(v)
    all(stats::na.omit(unique(data[[v]])) %in% c(0, 1)), logical(1))]
  if (length(non_binary) > 0) stop("Non-binary variables: ", paste(non_binary, collapse = ", "))
  n_vars <- length(vars)

  # Optional externally supplied support. Captured before Section 3 assigns
  # the internal `support` variable, so `support = NULL` keeps the old path.
  support_ext <- support
  if (!is.null(support_ext)) {
    if (!is.matrix(support_ext) || !is.logical(support_ext) ||
        !identical(dim(support_ext), c(n_vars, n_vars)))
      stop("`support` must be a p x p logical matrix.")
    if (anyNA(support_ext)) stop("`support` must not contain NA.")
    if (is.null(rownames(support_ext))) rownames(support_ext) <- vars
    if (is.null(colnames(support_ext))) colnames(support_ext) <- vars
    if (!setequal(rownames(support_ext), vars) || !setequal(colnames(support_ext), vars))
      stop("`support` row/column names must match `vars`.")
    support_ext <- support_ext[vars, vars, drop = FALSE]
    storage.mode(support_ext) <- "logical"
  }

  # Random-slope structure, resolved from the node count. This mirrors the
  # default rule in mlVAR::mlVAR (temporal = "default"): correlated slopes for
  # fewer than six nodes, orthogonal slopes otherwise. The reason is
  # identification, not taste -- a correlated block adds p(p+1)/2 covariance
  # parameters per node, and mlVAR's own documentation marks correlated random
  # effects "no longer practical".
  slope_requested <- slope_structure
  if (slope_structure == "auto")
    slope_structure <- if (between_person == "res" && n_vars < 6L) "full" else "diag"
  if (slope_requested == "full" && between_person != "res")
    warning("`slope_structure` is only used when between_person = 'res'; ignored.",
            call. = FALSE)
  if (slope_requested == "auto" && between_person == "res" && verbose)
    message("  slope_structure = 'auto' resolved to '", slope_structure,
            "' for ", n_vars, " nodes", if (n_vars >= 6L) " (>= 6)." else ".")
  if (anyNA(data[c(id, time)])) stop("Missing person IDs or time indices.")
  if (!is.null(time) && anyDuplicated(data[c(id, time)]))
    stop("Repeated person-time indices: use a unique ordered measurement index.")

  # -- keep subjects with enough observations ---------------------------------
  obs_counts <- tapply(seq_len(nrow(data)), data[[id]], length)
  excluded   <- names(obs_counts)[obs_counts < (min_obs + lags)]
  if (length(excluded) > 0 && verbose)
    message("Excluding ", length(excluded), " subject(s) with fewer than ",
            min_obs + lags, " observations.")
  data_clean <- data[!data[[id]] %in% excluded, ]
  n_persons  <- length(unique(data_clean[[id]]))
  if (n_persons == 0L) stop("No subjects with sufficient observations.")

  # ==========================================================================
  # Section 1: build lag pairs (s(t) -> s(t+1)) within person
  # ==========================================================================
  pairs <- .kim_time_pairs(data, vars, id, time, lags, min_obs,
    max_time_gap, min_time_gap, consec, dayvar, beepvar, allow_overnight, time_unit,
    beeps_per_day)
  X_lag <- pairs$X[[1L]]; Y_t1 <- pairs$Y; person_id_pool <- pairs$person
  storage.mode(X_lag) <- "double"; storage.mode(Y_t1) <- "double"
  total_na_removed <- sum(pairs$audit$reason == "missing")
  total_gap_removed <- sum(pairs$audit$reason == "time_gap")
  excluded_post_clean <- setdiff(pairs$excluded, excluded)

  if (verbose) {
    message("  Valid lag pairs: ", nrow(X_lag))
    if (total_na_removed > 0L) message("  Lag pairs removed (missing): ", total_na_removed)
    if (!is.null(max_time_gap) && total_gap_removed > 0L)
      message("  Lag pairs removed (time gaps): ", total_gap_removed)
  }
  if (is.null(X_lag) || nrow(X_lag) < n_vars * 2L) stop("Insufficient lag pairs.")

  transition_types <- NULL
  if (!is.null(dayvar) && !is.null(beepvar)) {
    kept <- pairs$rows
    from_b <- data[[beepvar]][kept[, ncol(kept)]]; to_b <- data[[beepvar]][kept[, 1L]]
    cross <- data[[dayvar]][kept[, ncol(kept)]] != data[[dayvar]][kept[, 1L]]
    lab <- paste0(ifelse(cross, "overnight ", ""), "beep ", from_b, " -> ", to_b)
    tt <- table(lab)
    transition_types <- data.frame(transition = names(tt), n = as.integer(tt),
                                   stringsAsFactors = FALSE)
    if (verbose) {
      message("  Retained transition types: ",
              paste(sprintf("%s (n=%d)", transition_types$transition, transition_types$n),
                    collapse = "; "))
      if (nrow(transition_types) == 1L)
        message("  All retained transitions are of one type, so one model step is ",
                "exactly that interval; simulated multi-step paths repeat it.")
    }
  }

  colnames(X_lag) <- paste0("lag_", vars)
  pids_clean <- sort(unique(person_id_pool))
  n_p <- length(pids_clean)
  mean_terms <- NULL
  if (person_mean_adjustment) {
    # Use precisely the same lag pairs and participant order as the GLMM.
    # In a twice-daily design without overnight lags these are morning means.
    k <- match(person_id_pool, pids_clean)
    lag_means <- rowsum(X_lag, k, reorder = TRUE) / tabulate(k, nbins = n_p)
    dimnames(lag_means) <- list(pids_clean, vars)
    mean_terms <- lag_means[k, , drop = FALSE]
    rownames(mean_terms) <- NULL
    colnames(mean_terms) <- paste0("pm_", seq_len(n_vars))
    # Standardize only the nuisance covariates. A constant mean is aliased
    # with the intercept, so leave its centered column at zero for lme4.
    mean_center <- colMeans(mean_terms)
    mean_scale <- apply(mean_terms, 2L, stats::sd)
    mean_scale[mean_scale == 0] <- 1
    mean_terms <- scale(mean_terms, center = mean_center, scale = mean_scale)
    G <- matrix(NA_real_, n_vars, n_vars, dimnames = list(vars, vars))
    if (verbose) message("  Adjusting for person means of all retained lagged predictors.")
  }
  ctrl <- lme4::glmerControl(optimizer = "bobyqa")
  eps <- 0.01

  # ==========================================================================
  # Section 2: pass 1 -- unpenalised multilevel fit of every node
  # ==========================================================================
  # This fit serves two purposes: its coefficients are what the screen tests,
  # and when nothing is screened out it is also the reported estimate. When an
  # external `support` is supplied there is nothing to screen, so pass 1 is
  # skipped entirely; Section 4 then refits only the requested cells (and uses
  # a baseline-only model, including any mean terms, for an empty row).
  beta1 <- matrix(NA_real_, n_vars, n_vars, dimnames = list(vars, vars))
  se1   <- beta1
  pass1 <- vector("list", n_vars)
  node_fit_failed <- character(0); node_zero_var <- character(0)
  person_constant <- matrix(FALSE, n_p, n_vars, dimnames = list(pids_clean, vars))
  all_keep <- rep(TRUE, n_vars)

  if (is.null(support_ext)) {
    for (i in seq_len(n_vars)) {
      y_i <- Y_t1[, i]
      pc <- tapply(y_i, person_id_pool, function(z) length(unique(z)) == 1L)
      person_constant[, i] <- as.logical(pc[as.character(pids_clean)])
      if (var(y_i) < 1e-10) { node_zero_var <- c(node_zero_var, vars[i]); next }
      if (verbose) message("  [fit] node ", i, "/", n_vars, ": ", vars[i])
      f1 <- .kim_fit_node(y_i, X_lag, person_id_pool, pids_clean, all_keep,
                          between_person, slope_structure, ctrl, mean_terms, vars[i])
      pass1[[i]] <- f1
      co <- f1$co
      beta1[i, f1$nms] <- co[f1$terms, 1L]
      se1[i, f1$nms]   <- co[f1$terms, 2L]
    }
  } else {
    # No pass-1 model is needed for an external support; only the constant-
    # outcome bookkeeping is kept (it is reported with the returned object).
    for (i in seq_len(n_vars)) {
      y_i <- Y_t1[, i]
      pc <- tapply(y_i, person_id_pool, function(z) length(unique(z)) == 1L)
      person_constant[, i] <- as.logical(pc[as.character(pids_clean)])
      if (var(y_i) < 1e-10) node_zero_var <- c(node_zero_var, vars[i])
    }
  }

  # Unadjusted two-sided Wald p-values from the pass-1 fits. Stored for all
  # p^2 cells (the diagonal is reported but never screened). Non-estimable
  # cells -- external support, failed/constant nodes, non-finite SE -- are NA.
  stage1_p <- 2 * stats::pnorm(-abs(beta1 / se1))
  stage1_p[!is.finite(stage1_p)] <- NA_real_

  # ==========================================================================
  # Section 3: screen
  # ==========================================================================
  support <- if (is.null(support_ext)) {
    matrix(TRUE, n_vars, n_vars, dimnames = list(vars, vars))
  } else support_ext
  screen_threshold <- NA_real_
  screen_used <- screen
  if (!is.null(support_ext)) {
    screen_used <- "user"
    if (verbose) message("  [support] user-supplied: ",
                         sum(support & !diag(TRUE, n_vars)),
                         " off-diagonal cell(s) selected.")
  } else if (screen == "none") {
    if (verbose) message("  [screen] none: all ", n_vars^2, " cells are candidates.")
  } else if (screen == "bonferroni") {
    off <- !diag(TRUE, n_vars)
    n_tests <- sum(off)
    z <- stats::qnorm(1 - alpha / (2 * n_tests))
    zz <- abs(beta1) / se1
    zz[!is.finite(zz)] <- 0
    support[] <- FALSE
    support[off] <- zz[off] > z
    diag(support) <- TRUE
    screen_threshold <- z
    if (verbose) message("  [screen] Bonferroni |z| > ", round(z, 3),
                         " (alpha = ", alpha, " over ", n_tests,
                         " off-diagonal cells): ",
                         sum(support & off), " edge(s) selected.")
  } else if (screen == "uncorrected") {
    off <- !diag(TRUE, n_vars)
    support[] <- FALSE
    support[off] <- !is.na(stage1_p[off]) & stage1_p[off] <= alpha
    diag(support) <- TRUE
    screen_threshold <- alpha
    if (verbose) message("  [screen] uncorrected p <= ", alpha,
                         " over ", sum(off), " off-diagonal cells: ",
                         sum(support & off), " edge(s) selected.")
  } else {   # "fdr"
    off <- !diag(TRUE, n_vars)
    pv <- stage1_p
    pv[is.na(pv)] <- 1
    pv_off <- pv[off]; m <- length(pv_off)
    ord <- order(pv_off)
    pass <- pv_off[ord] <= (seq_len(m) / m) * fdr_q
    sel <- rep(FALSE, m)
    if (any(pass)) sel[ord[seq_len(max(which(pass)))]] <- TRUE
    support[] <- FALSE
    support[off] <- sel
    diag(support) <- TRUE
    screen_threshold <- fdr_q
    if (verbose) message("  [screen] BH-FDR q = ", fdr_q, " over ", m,
                         " off-diagonal cells: ", sum(sel), " edge(s) selected.")
  }

  # Off-diagonal cells as a reporting table. J[i, j] is the effect of node j
  # at t on node i at t+1, so `from` is the predictor (column) and `to` is the
  # outcome (row).
  idx <- which(!diag(TRUE, n_vars), arr.ind = TRUE)
  edge_table <- data.frame(
    from     = vars[idx[, 2L]],
    to       = vars[idx[, 1L]],
    beta     = beta1[idx],
    se       = se1[idx],
    p        = stage1_p[idx],
    selected = support[idx],
    row.names = NULL
  )

  # ==========================================================================
  # Section 4: pass 2 -- refit the surviving cells WITHOUT a penalty
  # ==========================================================================
  J_mat  <- matrix(0, n_vars, n_vars, dimnames = list(vars, vars))
  h_vec  <- setNames(numeric(n_vars), vars)
  person_shifts <- matrix(0, n_p, n_vars, dimnames = list(pids_clean, vars))
  if (person_mean_adjustment) {
    fixed_intercept <- h_vec
    random_intercepts <- person_shifts
  }
  person_sd <- setNames(numeric(n_vars), vars)
  person_J <- if (between_person == "res")
    array(0, c(n_p, n_vars, n_vars), dimnames = list(pids_clean, vars, vars)) else NULL
  slope_sd  <- if (between_person == "res")
    matrix(NA_real_, n_vars, n_vars, dimnames = list(vars, vars)) else NULL
  slope_sd_est <- if (between_person == "res")
    matrix(NA_real_, n_vars, n_vars, dimnames = list(vars, vars)) else NULL
  slope_varcorr  <- setNames(vector("list", n_vars), vars)
  slope_singular <- setNames(logical(n_vars), vars)

  for (i in seq_len(n_vars)) {
    y_i <- Y_t1[, i]
    if (var(y_i) < 1e-10) {
      if (!vars[i] %in% node_zero_var) node_zero_var <- c(node_zero_var, vars[i])
      p_m <- mean(y_i); p_m <- max(min(p_m, 1 - eps), eps)
      h_vec[i] <- log(p_m / (1 - p_m))
      if (person_mean_adjustment) fixed_intercept[i] <- h_vec[i]
      next
    }
    keep <- support[i, ]
    # reuse the pass-1 fit when the screen kept everything
    fit_obj <- if (all(keep) && !is.null(pass1[[i]])) pass1[[i]] else {
      if (verbose) message("  [refit] node ", i, "/", n_vars, ": ", vars[i])
      .kim_fit_node(y_i, X_lag, person_id_pool, pids_clean, keep,
                    between_person, slope_structure, ctrl, mean_terms, vars[i])
    }
    fe  <- lme4::fixef(fit_obj$fit)
    re  <- fit_obj$re
    nms <- fit_obj$nms
    h_vec[i] <- fe["(Intercept)"]
    if (person_mean_adjustment) {
      G[i, ] <- fe[colnames(mean_terms)] / mean_scale
      fixed_intercept[i] <- h_vec[i] - sum(G[i, ] * mean_center, na.rm = TRUE)
      random_intercepts[, i] <- re[, 1L]
      # Mean-adjusted baselines are centered together after the loop.
    } else {
      u <- re[, 1L]
      h_vec[i] <- h_vec[i] + mean(u)
      person_shifts[, i] <- u - mean(u)
      person_sd[i] <- stats::sd(u)
    }
    # External support can leave a baseline-only regression, with or without means.
    if (!length(nms)) next
    J_vec <- stats::setNames(as.numeric(fe[fit_obj$terms]), nms)

    if (between_person == "res") {
      if (fit_obj$singular) {
        slope_singular[i] <- TRUE
        if (slope_warn_singular)
          warning("Node '", vars[i], "': random-slope fit is singular, so at least ",
                  "one slope variance or covariance sits on the boundary. These ",
                  "slopes are not identified by the data; see $slope_singular and ",
                  "consider slope_structure = 'diag'.", call. = FALSE)
      }
      vc <- as.data.frame(lme4::VarCorr(fit_obj$fit))
      want <- fit_obj$terms
      if (all(want %in% colnames(re))) {
        dev <- as.matrix(re[, want, drop = FALSE]); colnames(dev) <- nms
        # Centre exactly as the random intercept is centred, so the reported J is
        # the mean of the person-specific transition matrices and person_J
        # deviates from it with mean zero (sum_k u_kij = 0 for every edge).
        J_vec <- J_vec + colMeans(dev)
        dev <- sweep(dev, 2, colMeans(dev), "-")
        person_J[, i, nms] <- sweep(dev, 2, J_vec, "+")
        slope_sd[i, nms]   <- apply(dev, 2, stats::sd)
        for (j in seq_along(nms)) {
          hit <- vc$sdcor[vc$var1 == want[j] & (is.na(vc$var2) | vc$var1 == vc$var2)]
          if (length(hit) == 1L) slope_sd_est[i, nms[j]] <- hit
        }
      } else {
        stop("Cannot map random slopes to predictors for node '", vars[i], "'.",
             call. = FALSE)
      }
      for (field in c("var1", "var2")) {
        ix <- match(vc[[field]], want)
        mapped <- !is.na(ix)
        if (any(mapped)) vc[[field]][mapped] <- paste0("lag_", nms[ix[mapped]])
      }
      slope_varcorr[[i]] <- vc
    }
    J_mat[i, nms] <- J_vec
  }

  if (verbose) {
    n_const <- colSums(person_constant)
    if (any(n_const > 0L))
      message("  Constant-outcome person-node cells (intercept determined by ",
              "shrinkage towards the population, not by own data): ",
              paste(sprintf("%s %d/%d", names(n_const), n_const, n_p)[n_const > 0L],
                    collapse = ", "), ". See $person_constant.")
    if (length(node_zero_var) > 0L)
      message("  Zero-variance nodes: ", paste(node_zero_var, collapse = ", "),
              " (intercept = marginal logit, edges = 0).")
    if (!is.null(person_J)) {
      message("  Person-specific transition matrices: ", n_p, " x ", n_vars, " x ",
              n_vars, ". Use $person_J.")
      message("  Random-slope SD by node (row) and predictor (column), ",
              slope_structure, " structure:")
      print(round(slope_sd_est, 3))
      if (any(slope_singular))
        message("  Singular node(s): ", paste(names(which(slope_singular)),
                collapse = ", "), ": slope variances/covariances on the boundary.")
    }
  }

  # ==========================================================================
  # Fold the time-invariant mean contribution into each person's baseline.
  # This preserves the raw 0/1 state space for the exact and MC engines.
  if (person_mean_adjustment) {
    effective <- sweep(random_intercepts, 2L, fixed_intercept, "+")
    contribution <- lag_means %*% t(replace(G, is.na(G), 0))
    effective <- effective + contribution
    h_vec <- colMeans(effective)
    person_shifts <- sweep(effective, 2L, h_vec, "-")
    person_sd <- apply(person_shifts, 2L, stats::sd)
  }

  # Section 5: spectral diagnostics (weighted Jacobian)
  # ==========================================================================
  # Linearised (heuristic) contraction rate of the mean-field map
  # m -> sigma(b + J m), evaluated at its fixed point rather than at the
  # all-zero state, for the typical person and for every person. The exact
  # relaxation time of the finite chain is -1/log|lambda_2(P)| (kimMixing()).
  rho_J <- max(abs(eigen(J_mat, only.values = TRUE)$values))
  rho_at <- function(Jk, bk) {
    m <- .kim_mf_fixed_point(Jk, bk)
    d <- m * (1 - m)
    max(abs(eigen(diag(d, length(d)) %*% Jk, only.values = TRUE)$values))
  }
  rho_star <- rho_at(J_mat, h_vec)
  rho_persons <- vapply(seq_len(n_p), function(k) {
    Jk <- if (is.null(person_J)) J_mat else matrix(person_J[k, , ], n_vars, n_vars)
    rho_at(Jk, h_vec + person_shifts[k, ])
  }, numeric(1))
  rho_star_max <- max(c(rho_star, rho_persons))
  mixing_time_approx <- if (rho_star_max < 1) max(1, 1 / (1 - rho_star_max)) else {
    warning("Weighted-Jacobian spectral radius >= 1 for at least one person; ",
            "the linearised heuristic gives no finite relaxation time. Use kimMixing().")
    Inf
  }

  if (verbose) {
    message("  Spectral radius rho(J)            = ", round(rho_J, 4), " (reference)")
    message("  rho_star typical / max over persons = ", round(rho_star, 4), " / ",
            round(rho_star_max, 4), " (linearised heuristic)")
    message("  Heuristic relaxation time         = ",
            if (is.finite(mixing_time_approx)) round(mixing_time_approx, 2) else "Inf",
            " transitions (exact value: kimMixing())")
  }

  # ==========================================================================
  # Section 6: between-subject network + return
  # ==========================================================================
  if (verbose) message("Estimating between-subject network...")
  between_est <- if (estimate_between) .estimate_between_kim(
    data_clean[as.character(data_clean[[id]]) %in% pids_clean, , drop = FALSE],
    vars, id, gamma, verbose) else
    list(network = NULL, dropped_nodes = character())
  between_net           <- between_est$network
  between_dropped_nodes <- between_est$dropped_nodes

  result <- list(
    J                     = J_mat,
    h                     = h_vec,
    temporal_network      = J_mat,
    thresholds            = h_vec,
    support               = support,
    support_was_external  = !is.null(support_ext),
    stage1_beta           = beta1,
    stage1_se             = se1,
    stage1_p              = stage1_p,
    edge_table            = edge_table,
    screen                = screen_used,
    screen_threshold      = screen_threshold,
    between_network       = between_net,
    between_dropped_nodes = between_dropped_nodes,
    spectral_radius       = rho_star,
    spectral_radius_J     = rho_J,
    spectral_radius_star  = rho_star,
    spectral_radius_star_max = rho_star_max,
    mixing_time           = mixing_time_approx,
    transition_types      = transition_types,
    n_lag_pairs           = nrow(X_lag),
    n_na_removed          = total_na_removed,
    n_gap_removed         = total_gap_removed,
    pair_audit            = pairs$audit,
    pair_summary          = pairs$summary,
    pair_time_unit        = pairs$time_unit,
    excluded_post_clean   = excluded_post_clean,
    vars                  = vars,
    n_persons             = n_p,
    excluded              = excluded,
    node_fit_failed       = node_fit_failed,
    node_zero_var         = node_zero_var,
    between_person        = between_person,
    person_shifts         = person_shifts,     # n_p x p ; a_ki (mean 0 per node)
    person_sd             = person_sd,         # per-node SD of a_ki
    person_J              = person_J,          # n_p x p x p ; NULL unless "res"
    slope_sd              = slope_sd,          # p x p SD of the FITTED (shrunk) deviations
    slope_sd_est          = slope_sd_est,      # p x p model-estimated slope SD (use this one)
    slope_varcorr         = slope_varcorr,     # per-node VarCorr table
    slope_singular        = slope_singular,    # per-node singular-fit flag
    person_constant       = person_constant,   # n_p x p ; outcome never varies
    person_ids            = pids_clean,
    model                 = "kim",
    estimation_method     = paste0("screened conditional transition likelihood (",
                                   between_person, ", screen = ", screen_used, ")"),
    max_time_gap          = max_time_gap,
    call                  = match.call()
  )
  result$person_mean_adjustment <- person_mean_adjustment
  if (person_mean_adjustment) {
    result$lag_person_means <- lag_means
    result$person_mean_coefficients <- G
    result$fixed_intercept <- fixed_intercept
    result$random_intercepts <- random_intercepts
    result$estimation_method <- paste0(result$estimation_method, " with lagged person means")
  }
  class(result) <- "dynaNIRA_kim"
  result$settings <- list(vars = vars, id = id, time = time, lags = lags,
    between_person = between_person, screen = screen_used, fdr_q = fdr_q, alpha = alpha,
    support_was_external = !is.null(support_ext),
    min_obs = min_obs, max_time_gap = max_time_gap, gamma = gamma, seed = seed,
    estimate_between = estimate_between, slope_structure = slope_structure,
    slope_warn_singular = slope_warn_singular, min_time_gap = min_time_gap,
    consec = consec, dayvar = dayvar, beepvar = beepvar,
    person_mean_adjustment = person_mean_adjustment,
    allow_overnight = allow_overnight, time_unit = time_unit,
    beeps_per_day = beeps_per_day)
  if (verbose) message("fitKIM complete (between_person = ", between_person,
                       ", screen = ", screen_used, ").")
  result
}
