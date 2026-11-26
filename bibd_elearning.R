# BIB designs for comparing e-learning systems: planning and a real application.
# Part A: the BIBD(7,7,3,3,1) in Youden-square order and its power (Sect. 4).
# Part B: intra-block and mixed-model analysis of the real data of Martins (2017),
#         a BIBD with repeated blocks, (v,b,r,k,lambda) = (5,100,60,3,30) (Sect. 5).
# Base R, plus lme4 for the mixed model. Run: Rscript bibd_elearning.R

########## Part A. Planning design: seven systems, seven learner groups ##########
design <- rbind(c(1,2,3), c(4,1,5), c(6,7,1), c(2,6,4), c(7,5,2), c(3,4,7), c(5,3,6))
v <- 7; b <- 7; k <- 3; r <- 3; lambda <- 1
stopifnot(b*k == v*r, r*(k-1) == lambda*(v-1))
pairs <- table(unlist(apply(design, 1, function(s) combn(sort(s), 2, paste, collapse="-"))))
stopifnot(length(pairs) == choose(v,2), all(pairs == lambda))          # every pair once
stopifnot(all(apply(design, 2, function(col) all(sort(col) == 1:v))))  # Youden: each system once per position
E7 <- lambda * v / (r * k)
cat("Efficiency factor E =", E7, "\n")

power_bibd <- function(f, s, alpha = 0.05) {
  df1 <- v - 1; df2 <- 14 * s - 8          # s replicates, blocks + positions in the model
  ncp <- s * lambda * v^2 * f^2 / k        # sum(tau^2)/sigma^2 = v f^2
  1 - pf(qf(1 - alpha, df1, df2), df1, df2, ncp)
}
fs <- c(0.25, 0.40, 0.60, 1.00); ss <- c(1, 2, 3, 4, 6)
pw <- outer(fs, ss, Vectorize(power_bibd)); dimnames(pw) <- list(paste0("f=", fs), paste0("s=", ss))
cat("\nPower of the treatment F test\n"); print(round(pw, 2))

## Monte Carlo check of one power cell (f = 0.6, s = 2)
mc_power <- function(f, s, nsim = 4000) {
  tau <- c(-3, -2, -1, 0, 1, 2, 3); tau <- tau / sqrt(mean(tau^2)) * f  # sigma = 1
  dd <- do.call(rbind, lapply(1:s, function(rep) data.frame(
          block = factor(paste(rep, rep(1:b, each = k))), pos = factor(rep(1:k, times = b)),
          trt = factor(as.vector(t(design)), levels = 1:v))))
  X <- model.matrix(~ block + pos + trt, dd); X0 <- model.matrix(~ block + pos, dd)
  mu <- tau[as.integer(dd$trt)]
  mean(replicate(nsim, {
    y <- mu + rnorm(b * s)[as.integer(dd$block)] + rnorm(nrow(dd))
    rss1 <- sum(qr.resid(qr(X), y)^2); rss0 <- sum(qr.resid(qr(X0), y)^2)
    Fv <- ((rss0 - rss1) / (v - 1)) / (rss1 / (nrow(dd) - ncol(X)))
    Fv > qf(0.95, v - 1, nrow(dd) - ncol(X))
  }))
}
set.seed(7); mc <- mc_power(0.6, 2)
cat("\nMonte Carlo power f=0.6, s=2:", mc, " exact:", power_bibd(0.6, 2), "\n")
stopifnot(abs(mc - power_bibd(0.6, 2)) < 0.03)

########## Part B. Real data: Martins (2017), Annex IV ##########
## 100 ninth-grade students, each answered 3 of the 5 mathematics domains;
## score = percentage of correct answers in the domain (0-100).
m <- read.csv("martins2017_data.csv")
dom <- c("NO", "GM", "FSS", "ALG", "OTD")
m$student <- factor(m$student); m$domain <- factor(m$domain, levels = dom)
vm <- 5; km <- 3; bm <- nlevels(m$student)
blk <- tapply(as.character(m$domain), m$student, function(x) paste(sort(match(x, dom)), collapse = ""))
stopifnot(nrow(m) == 300, bm == 100, all(table(m$student) == km))
rm_ <- as.numeric(table(m$domain)); stopifnot(all(rm_ == 60))
stopifnot(length(table(blk)) == choose(vm, km), all(table(blk) == 10))  # each block of the BIBD(5,10,6,3,3) ten times
inc <- table(m$student, m$domain)
lam <- crossprod(inc); stopifnot(all(lam[upper.tri(lam)] == 30))        # lambda = 30
lm_ <- 30; Em <- lm_ * vm / (60 * km)

fitm <- lm(score ~ student + domain, data = m)            # domains adjusted for students
tabm <- anova(fitm); print(tabm)
fitm_b <- lm(score ~ domain + student, data = m)          # students adjusted for domains
abm <- anova(fitm_b)
Tm <- tapply(m$score, m$domain, sum); Bm <- tapply(m$score, m$student, sum)
Qm <- sapply(dom, function(d) Tm[d] - sum(Bm[inc[, d] == 1]) / km)
stopifnot(abs(km * sum(Qm^2) / (lm_ * vm) - tabm["domain", "Sum Sq"]) < 1e-6)
tau_m <- setNames(km * Qm / (lm_ * vm), dom)
adj_m <- mean(m$score) + tau_m
raw_m <- as.numeric(tapply(m$score, m$domain, mean))
sd_m  <- as.numeric(tapply(m$score, m$domain, sd))
cat("\nMeans\n"); print(round(data.frame(raw = raw_m, adjusted = adj_m, sd = sd_m, row.names = dom), 2))

MSEm <- tabm["Residuals", "Mean Sq"]; dfEm <- tabm["Residuals", "Df"]
se_diff_m <- sqrt(2 * km * MSEm / (lm_ * vm))
hsd_m <- qtukey(0.95, vm, dfEm) * se_diff_m / sqrt(2)
cmm <- outer(adj_m, adj_m, "-")
p_pairs <- ptukey(abs(cmm) / se_diff_m * sqrt(2), vm, dfEm, lower.tail = FALSE)
dimnames(p_pairs) <- list(dom, dom)
cat("\nSE diff:", se_diff_m, " HSD:", hsd_m, "\n"); print(signif(p_pairs, 3))

## Mixed model: students as random effects (recovers inter-block information)
library(lme4)
mm1 <- lmer(score ~ domain + (1 | student), data = m, REML = FALSE)
mm0 <- lmer(score ~ 1 + (1 | student), data = m, REML = FALSE)
lrt <- anova(mm0, mm1); print(lrt)
mmr <- lmer(score ~ domain + (1 | student), data = m, REML = TRUE)
vc <- as.data.frame(VarCorr(mmr))$vcov
icc <- vc[1] / sum(vc)
cat("\nStudent variance", vc[1], " residual", vc[2], " ICC", icc, "\n")
fe <- fixef(mmr); mix_mean <- fe[1] + c(0, fe[-1])
cat("Mixed-model means\n"); print(round(setNames(mix_mean, dom), 2))

## Effect size, power of this design, and gain over a between-student design
f_m <- sqrt(mean(tau_m^2)) / sqrt(MSEm)
power_m <- function(f, alpha = 0.05) {
  ncp <- lm_ * vm^2 * f^2 / km
  1 - pf(qf(1 - alpha, vm - 1, dfEm), vm - 1, dfEm, ncp)
}
gain <- Em / (1 - icc)
cat("\nf =", f_m, " power(0.25) =", power_m(0.25), " power(0.10) =", power_m(0.10), " E =", Em, " E/(1-rho) =", gain, "\n")

## Robustness to the bounded, coarse scores
## (a) Durbin rank test for a BIBD (Conover 1999, ties-corrected form)
rk_ <- ave(m$score, m$student, FUN = rank)
Rj <- tapply(rk_, m$domain, sum)
A_ <- sum(rk_^2); C_ <- bm * km * (km + 1)^2 / 4
T1 <- (vm - 1) * sum((Rj - 60 * (km + 1) / 2)^2) / (A_ - C_)
p_durbin <- pchisq(T1, vm - 1, lower.tail = FALSE)
T2 <- (T1 / (vm - 1)) / ((bm * (km - 1) - T1) / (bm * km - bm - vm + 1))
p_durbin_F <- pf(T2, vm - 1, bm * km - bm - vm + 1, lower.tail = FALSE)
cat("\nDurbin T1 =", T1, " p =", p_durbin, " | F form", T2, " p =", p_durbin_F, "\n")
## (b) permutation test: under H0 the three scores of a student are exchangeable
##     over the three domains that student answered
X1q <- qr(model.matrix(~ student + domain, m)); X0q <- qr(model.matrix(~ student, m))
Ffast <- function(y) { rss1 <- sum(qr.resid(X1q, y)^2); rss0 <- sum(qr.resid(X0q, y)^2)
  ((rss0 - rss1) / (vm - 1)) / (rss1 / dfEm) }
F_obs <- Ffast(m$score); stopifnot(abs(F_obs - tabm["domain", "F value"]) < 1e-8)
idx <- split(seq_len(nrow(m)), m$student)
set.seed(2026); nperm <- 9999
Fp <- replicate(nperm, { y <- m$score; for (ii in idx) y[ii] <- y[ii][sample.int(km)]; Ffast(y) })
p_perm <- (1 + sum(Fp >= F_obs)) / (nperm + 1)
cat("Permutation p =", p_perm, "\n")

## What the thesis printed for the same data (Martins 2017, Table 5.13 and p. 143)
thesis <- c(SS_student = 221279, SS_domain = 19206, SS_err = 94432, F_domain = 9.9656, mean = 58.70333)
stopifnot(abs(tabm["student", "Sum Sq"] - thesis["SS_student"]) < 1,
          abs(mean(m$score) - thesis["mean"]) < 1e-4)

## The seven scores that differ between the chapter tables (5.3-5.12) and Annex IV
mc_ <- m; fix <- rbind(c(5,"OTD",25), c(23,"GM",60), c(31,"ALG",25), c(38,"ALG",25),
                       c(41,"ALG",50), c(48,"GM",40), c(100,"NO",45))
for (i in seq_len(nrow(fix))) mc_$score[mc_$student == fix[i,1] & mc_$domain == fix[i,2]] <- as.numeric(fix[i,3])
tabc <- anova(lm(score ~ student + domain, data = mc_))

## Effect sizes with confidence intervals (added 28-09-2026)
## (a) Tukey simultaneous 95% intervals for the ten differences of adjusted means
half_m <- qtukey(0.95, vm, dfEm) * se_diff_m / sqrt(2)
prs <- t(combn(dom, 2))
ci_m <- data.frame(pair = paste(prs[,1], prs[,2], sep = "-"),
                   diff = cmm[prs], lwr = cmm[prs] - half_m, upr = cmm[prs] + half_m)
cat("\nTukey 95% intervals\n"); print(ci_m, digits = 4)
## difference as a multiple of the within-student and of the total standard deviation
d_within_GM_ALG <- cmm["GM","ALG"] / sqrt(MSEm)
d_total_GM_ALG  <- cmm["GM","ALG"] / sqrt(sum(vc))
## (b) 90% and 95% interval for f_e by inverting the noncentral F (ncp = lambda v^2 f_e^2 / k)
F_m <- tabm["domain","F value"]
ncp_at <- function(prob) {                     # ncp such that P(F <= F_m | ncp) = prob
  g <- function(nc) pf(F_m, vm - 1, dfEm, ncp = nc) - prob
  if (g(0) < 0) return(0); uniroot(g, c(0, 500))$root }
fe_of <- function(nc) sqrt(nc * km / (lm_ * vm^2))
fe_ci95 <- c(fe_of(ncp_at(0.975)), fe_of(ncp_at(0.025)))
cat("f_e 95% CI:", fe_ci95, "\n")
## Youden order of Part A: adjacent ordered pairs (carry-over structure)
adj_pairs <- unlist(lapply(1:b, function(j) paste(design[j, 1:2], design[j, 2:3], sep = ">")))
unord <- unique(sapply(strsplit(adj_pairs, ">"), function(x) paste(sort(as.integer(x)), collapse = "-")))
both_orders <- sum(sapply(strsplit(adj_pairs, ">"), function(x) paste(x[2], x[1], sep = ">")) %in% adj_pairs)
cat("Youden order: adjacent ordered pairs", length(adj_pairs), " distinct pairs", length(unord),
    " never adjacent", choose(v, 2) - length(unord), " in both orders", both_orders, "\n")

## Key values quoted in the paper (read by verify_all.py)
key <- c(E = E7, mc = mc, exact_06_2 = power_bibd(0.6, 2), power_04_6 = power_bibd(0.4, 6),
  power_025_14 = power_bibd(0.25, 14),
  m_SS_stu = tabm["student","Sum Sq"], m_SS_dom = tabm["domain","Sum Sq"], m_SS_err = tabm["Residuals","Sum Sq"],
  m_SS_tot = sum(tabm[,"Sum Sq"]), m_MS_stu = tabm["student","Mean Sq"], m_MS_dom = tabm["domain","Mean Sq"],
  m_MS_err = MSEm, m_F_dom = tabm["domain","F value"], m_p_dom = tabm["domain","Pr(>F)"],
  m_SS_stu_adj = abm["student","Sum Sq"], m_F_stu_adj = abm["student","F value"],
  m_grand = mean(m$score), m_se_diff = se_diff_m, m_hsd = hsd_m,
  m_d_GM_ALG = cmm["GM","ALG"], m_p_GM_ALG = p_pairs["GM","ALG"], m_d_ALG_OTD = -cmm["ALG","OTD"],
  m_p_ALG_OTD = p_pairs["ALG","OTD"],
  m_n_sig = sum(p_pairs[upper.tri(p_pairs)] < 0.05),
  m_lrt = lrt$Chisq[2], m_p_lrt = lrt$`Pr(>Chisq)`[2], m_icc = icc,
  m_sd_stu = sqrt(vc[1]), m_sd_res = sqrt(vc[2]),
  m_E = Em, m_gain = gain, m_f = f_m,
  m_f_unbiased = sqrt(max(0, (tabm["domain","Sum Sq"] - (vm - 1) * MSEm) * km / (lm_ * vm)) / vm / MSEm),
  m_f025_total = 0.25 * sqrt(1 - icc), m_pow_025 = power_m(0.25), m_pow_010 = power_m(0.10),
  m_max_raw_adj = max(abs(raw_m - adj_m)),
  m_share100 = 100 * mean(m$score == 100), m_share0 = 100 * mean(m$score == 0),
  m_sd_min = min(sd_m), m_sd_max = max(sd_m),
  m_durbin = T1, m_p_durbin = p_durbin, m_p_perm = p_perm,
  c_F_dom = tabc["domain","F value"], c_p_dom = tabc["domain","Pr(>F)"],
  setNames(raw_m, paste0("raw_", dom)), setNames(adj_m, paste0("adj_", dom)),
  setNames(mix_mean, paste0("mix_", dom)),
  m_tk_half = half_m, m_tk_lwr_GM_ALG = ci_m$lwr[ci_m$pair == "GM-ALG"], m_tk_upr_GM_ALG = ci_m$upr[ci_m$pair == "GM-ALG"],
  m_d_within = d_within_GM_ALG, m_d_total = d_total_GM_ALG, m_fe_lo = fe_ci95[1], m_fe_hi = fe_ci95[2],
  y_adj_distinct = length(unord), y_never_adj = choose(v, 2) - length(unord), y_both = both_orders)
writeLines(sprintf("%s=%.6f", names(key), key), "key_values.txt")
