# Second design for the simulation study: v = 5 systems, k = 3 per session,
# BIBD(5,10,6,3,3) (the design of the real data). Added after the first sweep
# (design_comparison.R, v = 7); its settings were fixed here before it was run,
# and they copy the first sweep except for the design and the budget.
#
# Budget: 180 learner-sessions.
#   BIBD-Youden    60 learners x 3; 6 per block, same order in the block, each system
#                  twice in each position over the 10 blocks
#   BIBD-AllOrders 60 learners x 3; the 6 learners of a block use the 6 permutations
#   Random         60 learners x 3 random systems in random order
#   Complete       36 learners x 5, random order; dropout after position 4 (as before)
#   Between        180 learners x 1; 36 per system
# Truth, fatigue (delta), carry-over (gamma), rho grid, analyses and 400 replicates:
# as in design_comparison.R.

library(parallel)
v <- 5; k <- 3
blocks <- t(combn(5, 3))                       # the 10 blocks of the BIBD(5,10,6,3,3)
perms3 <- rbind(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))

## order each block so that every system is used twice in each position
set.seed(55)
repeat {
  ord <- t(apply(blocks, 1, function(b) b[sample(3)]))
  cnt <- sapply(1:3, function(p) tabulate(ord[, p], v))
  if (all(cnt == 2)) break
}
base_design <- ord
stopifnot(all(sapply(1:3, function(p) tabulate(base_design[, p], v)) == 2))
lam <- crossprod(table(rep(1:10, each = 3), as.vector(t(base_design))))
stopifnot(all(lam[upper.tri(lam)] == 3))
z <- (1:v - mean(1:v)); z <- z / sqrt(mean(z^2))

gen_sequences <- function(design) {
  switch(design,
    youden   = do.call(rbind, lapply(1:10, function(j) matrix(rep(base_design[j, ], 6), 6, byrow = TRUE))),
    allord   = do.call(rbind, lapply(1:10, function(j) t(apply(perms3, 1, function(p) base_design[j, p])))),
    random   = t(replicate(60, sample(1:v, 3))),
    complete = t(replicate(36, sample(1:v, v))),
    between  = matrix(rep(1:v, each = 36), ncol = 1))
}

simulate <- function(seqs, tau, rho, delta, gamma, dropout) {
  sd_T <- 10; sd_u <- sqrt(rho) * sd_T; sd_e <- sqrt(1 - rho) * sd_T
  rows <- vector("list", nrow(seqs))
  for (i in seq_len(nrow(seqs))) {
    sq <- seqs[i, ]; K <- length(sq)
    if (dropout && delta > 0) {
      for (p in 4:K) if (runif(1) < 0.0125 * delta) { K <- p - 1; break }
      sq <- sq[1:K]
    }
    p <- seq_len(K); prev <- c(0, sq[-K])
    carry <- ifelse(prev == 0, 0, gamma * tau[pmax(prev, 1)])
    y <- tau[sq] + rnorm(1, 0, sd_u) - delta * (p - 1) + carry +
         rnorm(K, 0, sd_e * (1 + 0.025 * delta * (p - 1)))
    rows[[i]] <- data.frame(learner = i, pos = p, sys = sq, prev = prev, y = y)
  }
  d <- do.call(rbind, rows)
  d$learner <- factor(d$learner); d$pos <- factor(d$pos)
  d$sys <- factor(d$sys, levels = 1:v); d$prev <- factor(d$prev, levels = 0:v)
  d
}

analyse <- function(d, design, carry_model = FALSE) {
  if (design == "between") { f1 <- y ~ sys; f0 <- y ~ 1 }
  else if (carry_model)    { f1 <- y ~ learner + pos + prev + sys; f0 <- y ~ learner + pos + prev }
  else                     { f1 <- y ~ learner + pos + sys; f0 <- y ~ learner + pos }
  m1 <- lm(f1, d); m0 <- lm(f0, d)
  c(p = anova(m0, m1)[2, "Pr(>F)"], est = unname(coef(m1)[paste0("sys", v)]),
    se = sqrt(vcov(m1)[paste0("sys", v), paste0("sys", v)]), df = m1$df.residual)
}

designs <- list(c("youden", FALSE), c("allord", FALSE), c("allord", TRUE),
                c("random", FALSE), c("complete", FALSE), c("between", FALSE))
scen <- expand.grid(rho = c(0.2, 0.4, 0.6), delta = c(0, 1, 2, 4), gamma = c(0, 0.25, 0.5))
nsim <- 400

run_scenario <- function(si) {
  sc <- scen[si, ]; tau <- 0.25 * 10 * z; truth <- tau[v] - tau[1]
  do.call(rbind, lapply(designs, function(dz) {
    des <- dz[1]; cm <- as.logical(dz[2])
    r <- t(replicate(nsim, analyse(simulate(gen_sequences(des), tau, sc$rho, sc$delta, sc$gamma,
                                            dropout = des == "complete"), des, cm)))
    tq <- qt(0.975, r[, "df"])
    data.frame(sc, design = paste0(des, if (cm) "+carry" else ""),
               power = mean(r[, "p"] < 0.05), bias = mean(r[, "est"]) - truth,
               rmse = sqrt(mean((r[, "est"] - truth)^2)),
               coverage = mean(abs(r[, "est"] - truth) <= tq * r[, "se"]))
  }))
}

cl <- makeCluster(18)
clusterSetRNGStream(cl, 2026)
clusterExport(cl, c("v", "base_design", "perms3", "z", "gen_sequences", "simulate", "analyse",
                    "designs", "scen", "nsim"))
res <- do.call(rbind, parLapply(cl, seq_len(nrow(scen)), run_scenario))
stopCluster(cl)
num <- c("power", "bias", "rmse", "coverage")
res[, num] <- round(res[, num], 3)
write.csv(res, "sweep_results_v5.csv", row.names = FALSE)
cat("rows:", nrow(res), "\n"); print(base_design)
