# Parameter sweep of the design comparison. PRE-REGISTERED 23-09-2026 before running.
# Same designs, budget (126 learner-slots), truth (f = 0.25, sigma_T = 10) and analyses
# as compare_designs.R. Changes: fatigue is now a slope delta (points lost per position)
# with residual SD growing by 2.5% x delta per position and, in the complete design only,
# dropout probability 0.0125 x delta per position from position 4 on (delta = 2 reproduces
# the first run's 0.05). Grid: delta {0,1,2,4} x gamma {0,0.25,0.5} x rho {0.2,0.4,0.6}.
# 400 replicates per cell. Seeds: one L'Ecuyer stream per scenario.

library(parallel)
v <- 7
base_design <- rbind(c(1,2,3), c(4,1,5), c(6,7,1), c(2,6,4), c(7,5,2), c(3,4,7), c(5,3,6))
perms3 <- rbind(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
z <- (1:7 - 4); z <- z / sqrt(mean(z^2))

gen_sequences <- function(design) {
  switch(design,
    youden   = do.call(rbind, lapply(1:7, function(j) matrix(rep(base_design[j, ], 6), 6, byrow = TRUE))),
    allord   = do.call(rbind, lapply(1:7, function(j) t(apply(perms3, 1, function(p) base_design[j, p])))),
    random   = t(replicate(42, sample(1:7, 3))),
    complete = t(replicate(18, sample(1:7, 7))),
    between  = matrix(rep(1:7, each = 18), ncol = 1))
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
  d$sys <- factor(d$sys, levels = 1:7); d$prev <- factor(d$prev, levels = 0:7)
  d
}

analyse <- function(d, design, carry_model = FALSE) {
  if (design == "between") { f1 <- y ~ sys; f0 <- y ~ 1 }
  else if (carry_model)    { f1 <- y ~ learner + pos + prev + sys; f0 <- y ~ learner + pos + prev }
  else                     { f1 <- y ~ learner + pos + sys; f0 <- y ~ learner + pos }
  m1 <- lm(f1, d); m0 <- lm(f0, d)
  c(p = anova(m0, m1)[2, "Pr(>F)"], est = unname(coef(m1)["sys7"]),
    se = sqrt(vcov(m1)["sys7", "sys7"]), df = m1$df.residual)
}

designs <- list(c("youden", FALSE), c("allord", FALSE), c("allord", TRUE),
                c("random", FALSE), c("complete", FALSE), c("between", FALSE))
scen <- expand.grid(rho = c(0.2, 0.4, 0.6), delta = c(0, 1, 2, 4), gamma = c(0, 0.25, 0.5))
nsim <- 400

run_scenario <- function(si) {
  sc <- scen[si, ]; tau <- 0.25 * 10 * z; truth <- tau[7] - tau[1]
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
write.csv(res, "sweep_results.csv", row.names = FALSE)
cat("rows:", nrow(res), "\n")
