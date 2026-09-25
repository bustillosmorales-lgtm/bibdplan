# Exact precision of all 21 pairwise contrasts (learner fixed effects, sigma_e = 1)
# for the BIBD vs random allocation of 3 of 7 systems, by number of learners.
set.seed(5)
base_design <- rbind(c(1,2,3), c(4,1,5), c(6,7,1), c(2,6,4), c(7,5,2), c(3,4,7), c(5,3,6))
pair_var <- function(seqs) {
  d <- data.frame(learner = factor(rep(seq_len(nrow(seqs)), each = 3)),
                  sys = factor(as.vector(t(seqs)), levels = 1:7))
  X <- model.matrix(~ learner + sys, d)
  if (qr(X)$rank < ncol(X)) return(c(mean = Inf, max = Inf))   # some contrast not estimable
  V <- solve(crossprod(X))[paste0("sys", 2:7), paste0("sys", 2:7)]
  # contrasts i - j for all pairs, reference sys1 has effect 0
  Vf <- rbind(0, cbind(0, V))
  pv <- outer(diag(Vf), diag(Vf), "+") - 2 * Vf
  pv <- pv[upper.tri(pv)]
  c(mean = mean(pv), max = max(pv))
}
key <- c()
for (m in c(1, 2, 6)) {
  n <- 7 * m
  bibd <- pair_var(base_design[rep(1:7, m), ])
  rnd <- t(replicate(2000, pair_var(t(replicate(n, sample(1:7, 3))))))
  ok <- is.finite(rnd[, "mean"])
  cat(sprintf("learners=%3d  BIBD mean/max var=%.3f/%.3f | random: not estimable %.1f%%, mean var median %.3f, max var median %.3f, max var 90th pct %.3f\n",
              n, bibd["mean"], bibd["max"], 100 * mean(!ok), median(rnd[ok, "mean"]),
              median(rnd[ok, "max"]), quantile(rnd[ok, "max"], 0.9)))
  key <- c(key, setNames(c(100 * mean(!ok), median(rnd[ok, "max"]) / bibd["max"]), paste0(c("not_estimable_pct_", "worst_ratio_"), n)))
}
writeLines(sprintf("%s=%.6f", names(key), key), "key_values_balance.txt")
