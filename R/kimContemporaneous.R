#' Diagnose residual contemporaneous associations in a fitted KIM
#'
#' Test whether the other nodes at the response occasion add information
#' about each binary outcome given the lagged states and person means.
#' The diagnostic reuses the fitted time rules and retained participants.
#'
#' @details
#' For each node, two auxiliary binomial logistic regressions are fitted
#' to the retained pairs. Both include all lagged states, their person means
#' and the person means of the other response-occasion states. The full
#' regression adds the other response-occasion states centered within person.
#' The joint null is that the coefficients of this added block are zero.
#'
#' For repeated measurements, use \code{cluster_tests}. The Wald statistic
#' uses \code{sandwich::vcovCL} on the full regression with participant ID
#' as the cluster, \code{type = "HC1"} and \code{cadjust = TRUE}. This
#' allows correlated scores within participants and assumes independent
#' participants. The chi-squared reference distribution is asymptotic in
#' the number of participants and can be unreliable with few clusters.
#' The conventional likelihood-ratio (LR) results in \code{tests} retain
#' the model-based chi-squared reference, which ignores clustering.
#' Multiplicity adjustment is applied separately to the two sets of tests.
#'
#' Degrees of freedom equal the increase in model rank. Aliased terms
#' are omitted. A constant outcome, failed regression or empty added block
#' gives missing tests. Too few clusters for the block or a singular
#' clustered covariance gives a missing Wald test. See \code{status}.
#' Missing tests count toward the original family size for adjustment.
#'
#' These auxiliary regressions do not change the fitted transition model.
#' Residual associations do not establish causal direction or determine
#' the size or direction of bias in projected intervention effects.
#'
#' @param kim_fit A \code{fitKIM} result with saved settings.
#' @param data Original data supplied to \code{fitKIM}.
#' @param p_adjust A method accepted by \code{stats::p.adjust} (default Holm).
#' @return A \code{kim_contemporaneous_check} list containing
#' \item{tests}{Conventional node-wise LR results with \code{node}, \code{lr},
#'   \code{df}, \code{p_value} and \code{p_adjusted}.}
#' \item{coefficients}{Matrix of within-person log-odds coefficients.
#'   Rows are outcomes and columns are contemporaneous predictors.}
#' \item{note}{Interpretation of the two diagnostics.}
#' \item{cluster_tests}{Participant-clustered joint Wald results with
#'   \code{node}, \code{wald}, \code{df}, \code{p_value}, \code{p_adjusted}
#'   and \code{status}.}
#' \item{cluster_se}{Cluster-robust standard errors in the same layout as
#'   \code{coefficients}. Diagonals and unavailable entries are \code{NA}.}
#' \item{n_persons, n_pairs}{Numbers of participants and retained pairs.}
#' \item{p_adjust}{Multiplicity adjustment method.}
#' @references Zeileis A, Koell S, Graham N (2020). Various Versatile
#' Variances: An Object-Oriented Implementation of Clustered Covariances
#' in R. Journal of Statistical Software, 95(1). \doi{10.18637/jss.v095.i01}.
#' @export
kimContemporaneousCheck <- function(kim_fit, data, p_adjust = "holm") {
  if (!inherits(kim_fit, "dynaNIRA_kim") || is.null(kim_fit$settings))
    stop("kim_fit must be a fitKIM object with saved settings.")
  p_adjust <- match.arg(p_adjust, stats::p.adjust.methods)
  spec <- kim_fit$settings
  vars <- spec$vars
  p <- length(vars)
  if (p < 2L) stop("At least two nodes are required.")
  args <- spec[intersect(names(spec), names(formals(.kim_time_pairs)))]
  args$data <- data
  pr <- do.call(.kim_time_pairs, args)
  keep <- pr$person %in% kim_fit$person_ids
  person <- pr$person[keep]
  n_persons <- length(unique(person))
  if (!length(person) || !setequal(unique(person), kim_fit$person_ids) ||
      (!is.null(kim_fit$n_lag_pairs) && length(person) != kim_fit$n_lag_pairs))
    stop("Retained participants or pair count differ from the fit. Supply the original data.")
  X <- pr$X[[1L]][keep, , drop = FALSE]
  Y <- pr$Y[keep, , drop = FALSE]
  storage.mode(X) <- storage.mode(Y) <- "double"

  # Integer codes preserve the order even for non-numeric or unsorted IDs.
  group <- match(person, unique(person))
  counts <- tabulate(group)
  pmean <- function(M) (rowsum(M, group, reorder = FALSE) / counts)[group, , drop = FALSE]
  Xm <- pmean(X)
  Ym <- pmean(Y)
  Yw <- Y - Ym
  # Internal names also work for symptom labels containing spaces or punctuation.
  colnames(X) <- paste0("lag_", seq_len(p))
  colnames(Xm) <- paste0("lagmean_", seq_len(p))
  colnames(Ym) <- paste0("nowmean_", seq_len(p))
  colnames(Yw) <- paste0("now_", seq_len(p))

  coefs <- se <- matrix(NA_real_, p, p, dimnames = list(vars, vars))
  tests <- data.frame(node = vars, lr = NA_real_, df = NA_integer_, p_value = NA_real_)
  robust <- data.frame(node = vars, wald = NA_real_, df = NA_integer_,
                       p_value = NA_real_, p_adjusted = NA_real_, status = "ok")
  for (i in seq_len(p)) {
    y <- Y[, i]
    if (length(unique(y)) < 2L) {
      robust$status[i] <- "constant outcome"
      next
    }
    other <- setdiff(seq_len(p), i)
    base <- data.frame(y = y, X, Xm, Ym[, other, drop = FALSE])
    full <- data.frame(base, Yw[, other, drop = FALSE])
    fits <- tryCatch({
      f0 <- stats::glm(y ~ ., family = stats::binomial(), data = base)
      f1 <- stats::glm(y ~ ., family = stats::binomial(), data = full)
      if (!f0$converged || !f1$converged || f0$boundary || f1$boundary)
        stop("GLM did not converge to an interior solution")
      list(reduced = f0, full = f1)
    }, warning = conditionMessage, error = conditionMessage)
    if (is.character(fits)) {
      robust$status[i] <- paste("GLM:", fits)
      next
    }

    df <- fits$full$rank - fits$reduced$rank
    cf <- stats::coef(fits$full)[colnames(Yw)[other]]
    active <- is.finite(cf)
    if (df < 1L || df != sum(active)) {
      robust$status[i] <- "no identifiable added block"
      next
    }
    coefs[i, other] <- cf
    tests$df[i] <- robust$df[i] <- df
    tests$lr[i] <- max(0, fits$reduced$deviance - fits$full$deviance)
    tests$p_value[i] <- stats::pchisq(tests$lr[i], df, lower.tail = FALSE)

    # Cluster scores sum to zero, so the covariance has rank at most G - 1.
    if (n_persons <= df) {
      robust$status[i] <- "too few participants for this block"
      next
    }
    beta <- cf[active]
    w <- tryCatch({
      V <- sandwich::vcovCL(fits$full, cluster = person, type = "HC1", cadjust = TRUE)
      V <- V[names(beta), names(beta), drop = FALSE]
      if (!all(is.finite(V)) || rcond(V) < sqrt(.Machine$double.eps))
        stop("singular or ill-conditioned clustered covariance")
      z <- forwardsolve(t(chol(V)), beta)
      list(stat = sum(z^2), se = sqrt(diag(V)))
    }, warning = conditionMessage, error = conditionMessage)
    if (is.character(w)) {
      robust$status[i] <- paste("Wald:", w)
      next
    }
    robust$wald[i] <- w$stat
    robust$p_value[i] <- stats::pchisq(w$stat, df, lower.tail = FALSE)
    se[i, other[active]] <- w$se
    if (df < p - 1L) robust$status[i] <- "reduced rank"
  }
  tests$p_adjusted <- stats::p.adjust(tests$p_value, method = p_adjust, n = p)
  robust$p_adjusted <- stats::p.adjust(robust$p_value, method = p_adjust, n = p)
  note <- paste("For repeated observations, use the participant-clustered Wald tests.",
                "Their chi-squared approximation requires many independent participants.",
                "The conventional LR tests ignore clustering.")
  structure(list(tests = tests, coefficients = coefs, note = note,
                 cluster_tests = robust, cluster_se = se,
                 n_persons = n_persons, n_pairs = length(person), p_adjust = p_adjust),
            class = "kim_contemporaneous_check")
}

#' @export
print.kim_contemporaneous_check <- function(x, ...) {
  cat("Contemporaneous association diagnostics for", x$n_persons, "participants and",
      x$n_pairs, "pairs\nAdjustment across nodes:", x$p_adjust, "(each method separately)\n")
  cat("\nParticipant-clustered Wald tests (HC1, cluster adjustment)\n")
  print(x$cluster_tests, row.names = FALSE, ...)
  cat("\nConventional likelihood-ratio tests (unclustered)\n")
  print(x$tests, row.names = FALSE, ...)
  cat("\n", x$note, "\n", sep = "")
  invisible(x)
}
