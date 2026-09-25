# Summaries of the design-comparison sweep (design_comparison.R -> sweep_results.csv)
# quoted in Sect. 5 of the paper. Writes key_values_sweep.txt for verify_all.py.
# Usage: Rscript design_comparison_summary.R [results.csv truth E out.txt]
# Defaults: the v = 7 sweep, truth tau7 - tau1 = 7.5, E = 7/9.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) args <- c("sweep_results.csv", "7.5", as.character(7 / 9), "key_values_sweep.txt")
r <- read.csv(args[1]); truth_diff <- as.numeric(args[2]); E_des <- as.numeric(args[3])
stopifnot(nrow(r) == 216)
w <- reshape(r[, c("rho", "delta", "gamma", "design", "power")], idvar = c("rho", "delta", "gamma"),
             timevar = "design", direction = "wide")
names(w) <- sub("power\\.", "", names(w))
des <- c("youden", "allord", "allord+carry", "random", "complete", "between")
best <- apply(w[, des], 1, function(x) des[which.max(x)])
within_inc <- c("youden", "allord", "random")

## Table for the paper: rows (delta, gamma) x rho, columns designs
sel <- subset(w, delta %in% c(0, 4) & gamma %in% c(0, 0.5) & rho %in% c(0.2, 0.6))
sel <- sel[order(sel$gamma, sel$delta, sel$rho), c("gamma", "delta", "rho", des)]
print(sel, row.names = FALSE)
cat(apply(sel, 1, function(x) paste(c(sprintf("%g", as.numeric(x[1:3])), sprintf("%.2f", as.numeric(x[4:9]))), collapse = " & ")), sep = " \\\\\n")

## Bias and coverage of tau7 - tau1 (truth 7.5) by carry-over, averaged over rho and delta
bc <- aggregate(cbind(bias, coverage) ~ design + gamma, r, mean)
print(bc, digits = 3)
g <- function(d, gm, col) bc[bc$design == d & bc$gamma == gm, col]

key <- c(
  n_scen = nrow(w),
  n_best_complete = sum(best == "complete"),
  n_best_between = sum(best == "between"),
  n_best_within_inc = sum(best %in% c(within_inc, "allord+carry")),
  complete_best_nofatigue = mean(best[w$delta <= 1] == "complete") * 100,
  max_abs_youden_random = max(abs(w$youden - w$random)),
  mean_youden_minus_random = mean(w$youden - w$random),
  mc_se_max = sqrt(0.25 / 400),
  between_best_rho02 = sum(best[w$rho == 0.2] == "between"),
  n_rho02 = sum(w$rho == 0.2),
  youden_rho06_mean = mean(w$youden[w$rho == 0.6]), between_rho06_mean = mean(w$between[w$rho == 0.6]),
  bias_inc_g05 = mean(sapply(within_inc, g, gm = 0.5, col = "bias")),
  cov_inc_g05_min = min(sapply(within_inc, g, gm = 0.5, col = "coverage")),
  cov_inc_g05_max = max(sapply(within_inc, g, gm = 0.5, col = "coverage")),
  bias_complete_g05 = g("complete", 0.5, "bias"),
  bias_carry_g05 = g("allord+carry", 0.5, "bias"), cov_carry_g05 = g("allord+carry", 0.5, "coverage"),
  pow_allord_g0 = mean(w$allord[w$gamma == 0]), pow_carry_g0 = mean(w$`allord+carry`[w$gamma == 0]),
  pow_youden_g0 = mean(w$youden[w$gamma == 0]), pow_random_g0 = mean(w$random[w$gamma == 0]))
marg <- apply(as.matrix(w[, des]), 1, function(x) { s <- sort(x, TRUE); s[1] - s[2] })
key <- c(key,
  n_d01 = sum(w$delta <= 1), n_best_complete_d01 = sum(best[w$delta <= 1] == "complete"),
  n_best_complete_d4 = sum(best[w$delta == 4] == "complete"), n_d4 = sum(w$delta == 4),
  n_margin_lt05 = sum(marg < 0.05), mc_se_diff = sqrt(2 * 0.25 / 400),
  youden_d0 = mean(w$youden[w$delta == 0]), youden_d4 = mean(w$youden[w$delta == 4]),
  between_000_02 = w$between[w$delta == 0 & w$gamma == 0 & w$rho == 0.2],
  youden_000_02 = w$youden[w$delta == 0 & w$gamma == 0 & w$rho == 0.2],
  eff_02 = E_des / (1 - 0.2),
  bias_youden_g05_pct = 100 * g("youden", 0.5, "bias") / truth_diff,
  bias_allord_g05_pct = 100 * g("allord", 0.5, "bias") / truth_diff,
  bias_random_g05_pct = 100 * g("random", 0.5, "bias") / truth_diff)
key <- c(key, bias_inc_g05_pct = 100 * key[["bias_inc_g05"]] / truth_diff,
         bias_complete_g05_pct = 100 * key[["bias_complete_g05"]] / truth_diff)
print(round(key, 3))
writeLines(sprintf("%s=%.6f", names(key), key), args[4])
