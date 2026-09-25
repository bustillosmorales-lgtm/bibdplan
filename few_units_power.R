# Exact power of the test for systems when few units (classes of m learners) are allocated:
# BIBD(7,7,3,3,1) replicated vs random allocation of 3 of 7 systems to each unit (Sect. 5).
# Uses the information-matrix power of the bibdplan package (learners as blocks).
source("bibdplan/R/precision.R")
base <- rbind(c(1,2,3), c(4,1,5), c(6,7,1), c(2,6,4), c(7,5,2), c(3,4,7), c(5,3,6))
set.seed(5)
key <- c()
for (units in c(7, 14, 42)) {
  m <- 6
  pb <- power_exact(base[rep(1:7, units / 7), ], 7, f = 0.25, rho = 0.4, m = m)
  pr <- replicate(2000, power_exact(t(replicate(units, sample(1:7, 3))), 7, f = 0.25, rho = 0.4, m = m))
  cat(sprintf("units=%2d m=%d  BIBD %.3f | random: median %.3f, 10th pct %.3f\n",
              units, m, pb, median(pr), quantile(pr, 0.1)))
  key <- c(key, setNames(c(pb, median(pr), quantile(pr, 0.1)),
                         paste0(c("bibd_", "rand_med_", "rand_p10_"), units)))
}
writeLines(sprintf("%s=%.6f", names(key), key), "key_values_fewunits.txt")
