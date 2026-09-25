# Core of the planned BRM tutorial: two-level model for BIBD comparisons of
# v educational systems, groups of m learners, each learner using k systems.
#   y = mu + tau_sys + pi_pos + g_group + u_learner + e
# Closed-form power for the within-learner (intra-block) analysis, and the
# efficiency of the BIBD against a between-subject design per unit of learner time.
# Everything is checked against Monte Carlo below.

.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))
suppressMessages(library(lme4))

## ---- design: basic BIBD(7,7,3,3,1) in Youden order (rows = groups) ----------
base_design <- rbind(c(1,2,3), c(4,1,5), c(6,7,1), c(2,6,4), c(7,5,2), c(3,4,7), c(5,3,6))
v <- 7; b <- 7; k <- 3; r <- 3; lambda <- 1

## ---- closed-form power -------------------------------------------------------
# f      : Cohen's f relative to the TOTAL SD, sigma_tau / sigma_T
# rho    : share of total variance due to group + learner (1 - rho is within-learner)
# level  : "learner" = learner as block (fixed learner effects), "group" = group means
power_closed <- function(f, s, m, rho, level = c("learner", "group"), alpha = 0.05) {
  level <- match.arg(level)
  fe2  <- f^2 / (1 - rho)                          # effect size vs within-learner SD
  ncp  <- s * m * lambda * v^2 * fe2 / k
  df1  <- v - 1
  df2  <- if (level == "learner") s * b * m * (k - 1) - (v - 1) - (k - 1)
          else                    s * b * (k - 1)     - (v - 1) - (k - 1)
  1 - pf(qf(1 - alpha, df1, df2), df1, df2, ncp)
}

# Between-subject design with the same learner TIME (each learner k observations
# of one system is not the comparison; we compare equal numbers of observations):
# n_obs observations split over v arms, one observation per learner.
eff_vs_between <- function(rho) (lambda * v / (r * k)) / (1 - rho)   # = E / (1 - rho)

## ---- simulation ----------------------------------------------------------------
make_data <- function(s, m, tau, sd_g, sd_u, sd_e, pos_eff) {
  rows <- list(); id <- 0
  for (rep in 1:s) for (j in 1:b) {
    g <- rnorm(1, 0, sd_g); grp <- paste(rep, j)
    for (l in 1:m) {
      u <- rnorm(1, 0, sd_u); id <- id + 1
      ord <- base_design[j, ]                      # group-level Youden order
      rows[[id]] <- data.frame(group = grp, learner = id, pos = 1:k, sys = ord,
        y = tau[ord] + pos_eff + g + u + rnorm(k, 0, sd_e))
    }
  }
  d <- do.call(rbind, rows)
  d$group <- factor(d$group); d$learner <- factor(d$learner)
  d$pos <- factor(d$pos); d$sys <- factor(d$sys, levels = 1:v)
  d
}

ftest <- function(X1, X0, y) {
  q1 <- qr(X1); q0 <- qr(X0)
  rss1 <- sum(qr.resid(q1, y)^2); rss0 <- sum(qr.resid(q0, y)^2)
  df2 <- length(y) - q1$rank; df1 <- q1$rank - q0$rank
  pf(((rss0 - rss1) / df1) / (rss1 / df2), df1, df2, lower.tail = FALSE)
}

one_sim <- function(s, m, f, rho, pos_eff = c(0, -2, -4), sd_T = 10, mixed = FALSE) {
  tau <- c(-3, -2, -1, 0, 1, 2, 3); tau <- tau / sqrt(mean(tau^2)) * f * sd_T
  sd_b <- sqrt(rho) * sd_T                      # split between group and learner
  d <- make_data(s, m, tau, sd_g = sd_b / sqrt(2), sd_u = sd_b / sqrt(2),
                 sd_e = sqrt(1 - rho) * sd_T, pos_eff = pos_eff)
  # learner-level intra-block
  p_learner <- ftest(model.matrix(~ learner + pos + sys, d), model.matrix(~ learner + pos, d), d$y)
  # group-mean intra-block
  gm <- aggregate(y ~ group + pos + sys, d, mean)
  p_group <- ftest(model.matrix(~ group + pos + sys, gm), model.matrix(~ group + pos, gm), gm$y)
  out <- c(learner = p_learner, group = p_group)
  if (mixed) {
    m1 <- lmer(y ~ pos + sys + (1 | group) + (1 | learner), d, REML = FALSE)
    m0 <- lmer(y ~ pos + (1 | group) + (1 | learner), d, REML = FALSE)
    out <- c(out, mixed = anova(m0, m1)[2, "Pr(>Chisq)"])
  }
  out
}

## ---- checks ----------------------------------------------------------------------
set.seed(11)
grid <- expand.grid(s = c(1, 2), m = c(3, 6), f = c(0.15, 0.25), rho = c(0.3, 0.6))
nsim <- 600
res <- t(apply(grid, 1, function(g) {
  p <- replicate(nsim, one_sim(g["s"], g["m"], g["f"], g["rho"]))
  c(mc_learner = mean(p["learner", ] < 0.05), cf_learner = power_closed(g["f"], g["s"], g["m"], g["rho"], "learner"),
    mc_group   = mean(p["group", ]   < 0.05), cf_group   = power_closed(g["f"], g["s"], g["m"], g["rho"], "group"))
}))
tab <- cbind(grid, round(res, 3))
print(tab)
mc_se <- sqrt(0.25 / nsim)
cat("max |MC - closed| learner:", max(abs(res[, 1] - res[, 2])), " group:", max(abs(res[, 3] - res[, 4])),
    " (4 MC SE =", round(4 * mc_se, 3), ")\n")
stopifnot(max(abs(res[, 1] - res[, 2])) < 4 * mc_se, max(abs(res[, 3] - res[, 4])) < 4 * mc_se)

# type I error of the mixed model and its power gain, one cell
set.seed(12)
p0 <- replicate(300, one_sim(2, 6, 0, 0.3, mixed = TRUE))
p1 <- replicate(300, one_sim(2, 6, 0.15, 0.3, mixed = TRUE))
cat("size (f=0):", round(rowMeans(p0 < 0.05), 3), "\n")
cat("power f=0.15, s=2, m=6, rho=0.3:", round(rowMeans(p1 < 0.05), 3),
    " closed learner:", round(power_closed(0.15, 2, 6, 0.3), 3), "\n")

# efficiency vs between-subject design, per observation (learner time)
check_eff <- function(rho, n_learn = 84, nsim = 2000, sd_T = 1) {
  # BIBD: n_learn learners x k obs; between: n_learn*k learners x 1 obs (same number of obs)
  vb <- replicate(nsim, {
    d <- make_data(1, n_learn / b, rep(0, v), 0, sqrt(rho) * sd_T, sqrt(1 - rho) * sd_T, c(0, 0, 0))
    co <- coef(lm(y ~ learner + sys, d)); co["sys2"]
  })
  n_arm <- n_learn * k / v
  var_between <- 2 * sd_T^2 / n_arm
  var_between / var(vb)
}
set.seed(13)
for (rho in c(0, 0.22, 0.5)) cat("rho", rho, " efficiency MC:", round(check_eff(rho, nsim = 800), 3),
                                 " formula E/(1-rho):", round(eff_vs_between(rho), 3), "\n")

## Key values quoted in Sect. 3 of the paper (read by verify_all.py)
key <- c(pow_learner = power_closed(0.15, 2, 6, 0.3, "learner"),
         pow_group = power_closed(0.15, 2, 6, 0.3, "group"),
         pow_mixed = mean(p1["mixed", ] < 0.05), size_mixed = mean(p0["mixed", ] < 0.05),
         maxdev_learner = max(abs(res[, 1] - res[, 2])), maxdev_group = max(abs(res[, 3] - res[, 4])),
         four_mc_se = 4 * mc_se, n_cells = nrow(grid))
writeLines(sprintf("%s=%.6f", names(key), key), "key_values_nested.txt")
