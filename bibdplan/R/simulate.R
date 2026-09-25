#' Simulate learner-level data for a design
#'
#' @param seqs design matrix from make_design().
#' @param v number of systems.
#' @param m learners per unit.
#' @param tau vector of system effects (length v), in score units.
#' @param sd_total total SD of scores.
#' @param rho share of total variance between learners.
#' @param delta fatigue: points lost per later position; the residual SD also grows
#'   by 2.5 percent times delta per position.
#' @param gamma carry-over: the score at a position gets gamma times the effect of
#'   the previous system.
#' @param dropout probability per position, from position 4 on, that a learner stops.
#' @return a data frame with unit, learner, pos, sys, prev and y.
#' @export
simulate_design <- function(seqs, v, m = 1, tau, sd_total = 10, rho = 0.4,
                            delta = 0, gamma = 0, dropout = 0) {
  d <- expand_units(seqs, m)
  sd_u <- sqrt(rho) * sd_total; sd_e <- sqrt(1 - rho) * sd_total
  u <- stats::rnorm(max(d$learner), 0, sd_u)
  carry <- ifelse(d$prev == 0, 0, gamma * tau[pmax(d$prev, 1)])
  d$y <- tau[d$sys] + u[d$learner] - delta * (d$pos - 1) + carry +
    stats::rnorm(nrow(d), 0, sd_e * (1 + 0.025 * delta * (d$pos - 1)))
  if (dropout > 0 && max(d$pos) >= 4) {
    stop_at <- sapply(seq_len(max(d$learner)), function(l) {
      for (p in 4:max(d$pos)) if (stats::runif(1) < dropout) return(p - 1)
      max(d$pos)
    })
    d <- d[d$pos <= stop_at[d$learner], ]
  }
  d
}

#' Within-learner analysis of a comparison of systems
#'
#' Fits y ~ learner + position (+ previous system) + system, or y ~ system when each
#' learner used one system, and tests the systems with an F test.
#'
#' @param d data frame with learner, pos, sys, prev, y (as from simulate_design()).
#' @param v number of systems.
#' @param carryover include first-order carry-over effects.
#' @return a list with the F test p-value, adjusted means (system effects plus
#'   the grand mean) and the fitted model.
#' @export
analyse <- function(d, v, carryover = FALSE) {
  d$learner <- factor(d$learner); d$pos <- factor(d$pos)
  d$sys <- factor(d$sys, levels = seq_len(v)); d$prev <- factor(d$prev, levels = 0:v)
  single <- all(tapply(d$sys, d$learner, length) == 1)
  if (single) { f1 <- y ~ sys; f0 <- y ~ 1 }
  else if (carryover) { f1 <- y ~ learner + pos + prev + sys; f0 <- y ~ learner + pos + prev }
  else { f1 <- y ~ learner + pos + sys; f0 <- y ~ learner + pos }
  m1 <- stats::lm(f1, d); m0 <- stats::lm(f0, d)
  p <- stats::anova(m0, m1)[2, "Pr(>F)"]
  cf <- stats::coef(m1)
  eff <- c(0, cf[paste0("sys", 2:v)]); eff[is.na(eff)] <- NA
  adj <- mean(d$y) + eff - mean(eff, na.rm = TRUE)
  names(adj) <- paste0("S", seq_len(v))
  list(p_value = p, adjusted_means = adj, model = m1)
}
