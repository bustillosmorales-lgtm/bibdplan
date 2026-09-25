# Sensitivity of the strong-fatigue result (phi = delta = 4) to the two assumptions that
# penalise long sessions in design_comparison.R: dropout of the complete design, and a
# residual SD that grows with position. v = 7, same designs, truth and analyses.
# Variants: "base" (both, as in the main sweep), "no_dropout", "no_sd_growth", "neither".
library(parallel)
v <- 7
base_design <- rbind(c(1,2,3), c(4,1,5), c(6,7,1), c(2,6,4), c(7,5,2), c(3,4,7), c(5,3,6))
z <- (1:7 - 4); z <- z / sqrt(mean(z^2))
gen <- function(design) switch(design,
  youden   = do.call(rbind, lapply(1:7, function(j) matrix(rep(base_design[j, ], 6), 6, byrow = TRUE))),
  complete = t(replicate(18, sample(1:7, 7))),
  between  = matrix(rep(1:7, each = 18), ncol = 1))
sim <- function(seqs, tau, rho, delta, gamma, dropout, sd_growth) {
  sd_T <- 10; sd_u <- sqrt(rho) * sd_T; sd_e <- sqrt(1 - rho) * sd_T
  rows <- vector("list", nrow(seqs))
  for (i in seq_len(nrow(seqs))) {
    sq <- seqs[i, ]; K <- length(sq)
    if (dropout && delta > 0) { for (p in 4:K) if (runif(1) < 0.0125 * delta) { K <- p - 1; break }; sq <- sq[1:K] }
    p <- seq_len(K); prev <- c(0, sq[-K])
    carry <- ifelse(prev == 0, 0, gamma * tau[pmax(prev, 1)])
    y <- tau[sq] + rnorm(1, 0, sd_u) - delta * (p - 1) + carry +
         rnorm(K, 0, sd_e * (1 + sd_growth * 0.025 * delta * (p - 1)))
    rows[[i]] <- data.frame(learner = i, pos = p, sys = sq, y = y)
  }
  d <- do.call(rbind, rows)
  d$learner <- factor(d$learner); d$pos <- factor(d$pos); d$sys <- factor(d$sys, levels = 1:7); d
}
pval <- function(d, design) {
  if (design == "between") { m1 <- lm(y ~ sys, d); m0 <- lm(y ~ 1, d) }
  else { m1 <- lm(y ~ learner + pos + sys, d); m0 <- lm(y ~ learner + pos, d) }
  anova(m0, m1)[2, "Pr(>F)"]
}
variants <- list(base = c(1, 1), no_dropout = c(0, 1), no_sd_growth = c(1, 0), neither = c(0, 0))
scen <- expand.grid(rho = c(0.2, 0.4, 0.6), gamma = c(0, 0.25, 0.5), variant = names(variants),
                    stringsAsFactors = FALSE)
run <- function(si) {
  sc <- scen[si, ]; tau <- 0.25 * 10 * z; vv <- variants[[sc$variant]]
  do.call(rbind, lapply(c("youden", "complete", "between"), function(des) {
    p <- replicate(400, pval(sim(gen(des), tau, sc$rho, 4, sc$gamma,
                                 dropout = des == "complete" && vv[1] == 1, sd_growth = vv[2]), des))
    data.frame(sc, design = des, power = mean(p < 0.05))
  }))
}
cl <- makeCluster(18); clusterSetRNGStream(cl, 4040)
clusterExport(cl, c("base_design", "z", "gen", "sim", "pval", "variants", "scen"))
res <- do.call(rbind, parLapply(cl, seq_len(nrow(scen)), run)); stopCluster(cl)
write.csv(res, "fatigue_sensitivity.csv", row.names = FALSE)
w <- reshape(res, idvar = c("rho", "gamma", "variant"), timevar = "design", direction = "wide")
names(w) <- sub("power\\.", "", names(w))
w$best <- c("youden", "complete", "between")[apply(w[, c("youden", "complete", "between")], 1, which.max)]
print(w, row.names = FALSE)
agg <- aggregate(cbind(youden, complete, between) ~ variant, w, mean)
print(agg, digits = 3)
key <- c(setNames(agg$complete, paste0("compl_", agg$variant)), setNames(agg$youden, paste0("youd_", agg$variant)),
         n_complete_best_neither = sum(w$best[w$variant == "neither"] == "complete"),
         n_complete_best_base = sum(w$best[w$variant == "base"] == "complete"))
writeLines(sprintf("%s=%.6f", names(key), key), "key_values_fatigue.txt")
