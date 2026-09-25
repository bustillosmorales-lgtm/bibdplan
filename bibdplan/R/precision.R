# Learner-level layout of a design: m learners per unit, all using the unit's sequence.
expand_units <- function(seqs, m = 1) {
  seqs <- as.matrix(seqs); k <- ncol(seqs); n <- nrow(seqs)
  learner <- rep(seq_len(n * m), each = k)
  unit <- rep(rep(seq_len(n), each = m), each = k)
  sys <- as.vector(t(seqs[rep(seq_len(n), each = m), , drop = FALSE]))
  pos <- rep(seq_len(k), n * m)
  prev <- as.vector(t(cbind(0, seqs[rep(seq_len(n), each = m), -k, drop = FALSE])))
  data.frame(unit = unit, learner = learner, pos = pos, sys = sys, prev = prev)
}

# Treatment information matrix after removing nuisance effects (learner, position
# and, optionally, carry-over), for sigma_e = 1. Returns C (v x v) and residual df.
info_matrix <- function(seqs, v, m = 1, carryover = FALSE) {
  d <- expand_units(seqs, m)
  k <- ncol(as.matrix(seqs))
  XT <- outer(d$sys, seq_len(v), "==") * 1
  if (k == 1) {
    Xn <- matrix(1, nrow(d), 1)
  } else {
    Xn <- cbind(stats::model.matrix(~ factor(learner), d),
                if (k > 1) stats::model.matrix(~ factor(pos), d)[, -1, drop = FALSE],
                if (carryover) stats::model.matrix(~ factor(prev, levels = 0:v), d)[, -1, drop = FALSE])
  }
  q <- qr(Xn)
  R <- qr.resid(q, XT)
  C <- crossprod(XT, R)
  full_rank <- qr(cbind(Xn, XT))$rank
  list(C = C, df1 = full_rank - q$rank, df2 = nrow(d) - full_rank, n_obs = nrow(d))
}

#' Exact precision of all pairwise comparisons
#'
#' Variance of every difference between two system effects, in units of the
#' within-learner residual variance, for the within-learner analysis with learner
#' and position effects (and carry-over effects if requested).
#'
#' @param seqs design matrix from make_design() (one row per unit, systems in order of use).
#' @param v number of systems.
#' @param m learners per unit (all using the unit's sequence).
#' @param carryover include first-order carry-over effects in the model.
#' @return a list with the matrix of pairwise variances (Inf when a comparison is
#'   not estimable), their mean and maximum, and the number of non-estimable pairs.
#' @export
pair_precision <- function(seqs, v, m = 1, carryover = FALSE) {
  im <- info_matrix(seqs, v, m, carryover)
  C <- im$C
  e <- eigen(C, symmetric = TRUE)
  tol <- max(e$values) * 1e-9
  pos <- e$values > tol
  G <- e$vectors[, pos, drop = FALSE] %*% (t(e$vectors[, pos, drop = FALSE]) / e$values[pos])
  pv <- outer(diag(G), diag(G), "+") - 2 * G
  # a contrast is estimable when it lies in the row space of C
  P <- e$vectors[, pos, drop = FALSE] %*% t(e$vectors[, pos, drop = FALSE])
  est <- matrix(TRUE, v, v)
  for (i in seq_len(v)) for (j in seq_len(v)) if (i != j) {
    cvec <- numeric(v); cvec[i] <- 1; cvec[j] <- -1
    est[i, j] <- sum((cvec - P %*% cvec)^2) < 1e-8
  }
  pv[!est] <- Inf; diag(pv) <- 0
  up <- pv[upper.tri(pv)]
  list(variances = pv, mean = mean(up), max = max(up), not_estimable = sum(!is.finite(up)))
}

#' Exact power of the F test for systems
#'
#' Noncentral F power for a fixed design under the within-learner model
#' y = tau_sys + pi_pos + u_learner + e (and carry-over if requested), without
#' fatigue-driven heteroscedasticity or dropout (use simulate_design() for those).
#'
#' @param seqs design matrix from make_design().
#' @param v number of systems.
#' @param f effect size, SD of system effects divided by the total SD.
#' @param rho share of total variance that is between learners.
#' @param m learners per unit.
#' @param pattern shape of the system effects (rescaled to f); default equally spaced.
#' @param carryover model carry-over effects.
#' @param alpha significance level.
#' @return power (numeric).
#' @export
power_exact <- function(seqs, v, f, rho, m = 1, pattern = seq_len(v),
                        carryover = FALSE, alpha = 0.05) {
  z <- pattern - mean(pattern); z <- z / sqrt(mean(z^2))
  tau <- f * z                                   # total SD = 1
  im <- info_matrix(seqs, v, m, carryover)
  k <- ncol(as.matrix(seqs))
  sig2 <- if (k == 1) 1 else 1 - rho             # between design keeps learner variance
  ncp <- as.numeric(t(tau) %*% im$C %*% tau) / sig2
  1 - stats::pf(stats::qf(1 - alpha, im$df1, im$df2), im$df1, im$df2, ncp)
}

#' Closed-form power for a BIBD analysed within learners
#'
#' @param par output of bibd_parameters().
#' @param n_learners total number of learners (a multiple of b).
#' @param f effect size relative to the total SD.
#' @param rho share of total variance between learners.
#' @param alpha significance level.
#' @return power.
#' @export
power_bibd <- function(par, n_learners, f, rho, alpha = 0.05) {
  v <- par[["v"]]; b <- par[["b"]]; k <- par[["k"]]; lambda <- par[["lambda"]]
  lam_star <- lambda * n_learners / b
  ncp <- lam_star * v^2 * f^2 / (k * (1 - rho))
  df1 <- v - 1; df2 <- n_learners * (k - 1) - (v - 1) - (k - 1)
  1 - stats::pf(stats::qf(1 - alpha, df1, df2), df1, df2, ncp)
}

#' Efficiency of a BIBD against a between-learner design, per observation
#'
#' Equals E / (1 - rho): above 1 the BIBD gives more precise comparisons for the
#' same learner time.
#' @param par output of bibd_parameters().
#' @param rho share of total variance between learners.
#' @export
efficiency_vs_between <- function(par, rho) par[["E"]] / (1 - rho)
