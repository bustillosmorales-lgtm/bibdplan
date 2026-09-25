#' Recommend a design for comparing v systems
#'
#' Compares the feasible designs for a fixed number of units (learners or groups)
#' and a maximum number of systems per unit, by simulation under the stated
#' scenario. Rule: discard designs whose relative bias for the largest contrast
#' exceeds 5 percent or whose 95 percent interval coverage is below 0.93; among the
#' rest take the highest power, breaking ties (within 0.02) by the smallest
#' worst-pair variance.
#'
#' @param v number of systems.
#' @param k_max maximum number of systems a unit can use.
#' @param n_units number of units available.
#' @param m learners per unit (1 when units are learners).
#' @param f expected effect size relative to the total SD.
#' @param rho expected share of total variance between learners.
#' @param delta expected fatigue (points lost per position, on a 10-point SD scale).
#' @param gamma expected carry-over coefficient.
#' @param dropout per-position dropout from position 4 on.
#' @param nsim number of simulated experiments per design.
#' @return a data frame, one row per candidate design, with power, relative bias,
#'   coverage, worst-pair variance (median over 200 allocations for random and
#'   complete designs) and the recommended design flagged.
#' @export
recommend <- function(v, k_max, n_units, m = 1, f = 0.25, rho = 0.4, delta = 0,
                      gamma = 0, dropout = 0, nsim = 300) {
  sd_total <- 10
  z <- seq_len(v) - mean(seq_len(v)); z <- z / sqrt(mean(z^2))
  tau <- f * sd_total * z; truth <- tau[v] - tau[1]
  k <- min(k_max, v)
  cand <- list()
  cand$between <- list(seqs = matrix(rep_len(seq_len(v), n_units), ncol = 1), carry = FALSE)
  if (k == v) {
    cand$complete <- list(seqs = NULL, carry = FALSE)
  } else {
    par <- bibd_parameters(v, k)
    if (n_units %% par[["b"]] == 0)
      cand$bibd_position <- list(seqs = make_design(v, k, n_units, "bibd_position"), carry = FALSE)
    nperm <- factorial(k)
    if (n_units %% (par[["b"]] * nperm) == 0) {
      s <- make_design(v, k, n_units, "bibd_allorders")
      cand$bibd_allorders <- list(seqs = s, carry = FALSE)
      cand$`bibd_allorders+carry` <- list(seqs = s, carry = TRUE)
    }
    cand$random <- list(seqs = NULL, carry = FALSE)
  }
  rows <- lapply(names(cand), function(nm) {
    cd <- cand[[nm]]
    fixed <- !is.null(cd$seqs)
    res <- replicate(nsim, {
      seqs <- if (fixed) cd$seqs else if (nm == "complete") t(replicate(n_units, sample.int(v)))
              else t(replicate(n_units, sample.int(v, k)))
      d <- simulate_design(seqs, v, m, tau, sd_total, rho, delta, gamma,
                           dropout = if (ncol(seqs) >= 4) dropout else 0)
      a <- analyse(d, v, cd$carry)
      mod <- a$model
      nm_v <- paste0("sys", v)
      est <- stats::coef(mod)[nm_v]; se <- sqrt(stats::vcov(mod)[nm_v, nm_v])
      c(p = a$p_value, est = unname(est), se = se, df = mod$df.residual)
    })
    res <- t(res)
    draw <- function() if (nm == "complete") t(replicate(n_units, sample.int(v)))
                       else t(replicate(n_units, sample.int(v, k)))
    seqs_ex <- if (fixed) cd$seqs else draw()
    # random allocations: median worst-pair variance over 200 draws, not a single draw
    worst <- if (fixed) pair_precision(seqs_ex, v, m, cd$carry)$max
             else stats::median(replicate(200, pair_precision(draw(), v, m, cd$carry)$max))
    pp <- list(max = worst)
    data.frame(design = nm, systems_per_unit = ncol(seqs_ex),
               power = mean(res[, "p"] < 0.05),
               rel_bias = (mean(res[, "est"]) - truth) / truth,
               coverage = mean(abs(res[, "est"] - truth) <= stats::qt(0.975, res[, "df"]) * res[, "se"]),
               # in units of the total variance: within designs remove the learner variance
               worst_pair_var = pp$max * (if (ncol(seqs_ex) == 1) 1 else 1 - rho))
  })
  out <- do.call(rbind, rows)
  ok <- abs(out$rel_bias) <= 0.05 & out$coverage >= 0.93
  out$recommended <- FALSE
  if (any(ok)) {
    c2 <- out[ok, ]
    top <- c2[c2$power >= max(c2$power) - 0.02, ]
    pick <- top$design[which.min(top$worst_pair_var)]
    out$recommended <- out$design == pick
  }
  out
}
