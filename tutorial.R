# Tutorial of the article: planning and analysing a comparison of seven AI tools
# with the bibdplan package. Each class of m = 6 students can use k = 3 tools in
# one session, and 14 classes are available.
# The code between "#>> CODEn" and "#<<" is printed in the article as listing n, and
# the output between "##OUTn" and "##END" as its output. Run with
#   Rscript tutorial.R > tutorial.out
options(width = 90)

#>> CODE0
# install.packages("crossdes")
# install.packages("bibdplan_0.1.0.tar.gz", repos = NULL, type = "source")
library(bibdplan)
#<<

cat("##OUT1\n")
#>> CODE1
set.seed(2026)
prm <- bibd_parameters(v = 7, k = 3)
prm
d <- make_design(v = 7, k = 3, n_units = 14, type = "bibd_position")
sapply(1:3, function(p) tabulate(d[, p], 7))   # uses of each tool by position
#<<
cat("##END\n")

cat("##OUT2\n")
#>> CODE2
pb <- pair_precision(d, v = 7, m = 6)
c(mean = pb$mean, worst = pb$max)
rnd <- replicate(1000, {
  pr <- pair_precision(make_design(7, 3, 14, "random"), v = 7, m = 6)
  c(mean = pr$mean, worst = pr$max)
})
apply(rnd, 1, median)
#<<
cat("##END\n")

cat("##OUT3\n")
#>> CODE3
sapply(c(7, 14, 21), function(n)
  power_exact(make_design(7, 3, n, "bibd_position"), v = 7,
              f = 0.25, rho = 0.4, m = 6))
efficiency_vs_between(prm, rho = 0.4)
#<<
cat("##END\n")

cat("##OUT4\n")
#>> CODE4
set.seed(7)
rec <- recommend(v = 7, k_max = 3, n_units = 14, m = 6, f = 0.25,
                 rho = 0.4, delta = 2, gamma = 0, nsim = 300)
print(rec[, c("design", "power", "rel_bias", "coverage",
              "worst_pair_var", "recommended")], digits = 3)
#<<
cat("##END\n")

cat("##OUT5\n")
#>> CODE5
set.seed(11)
tau <- 2.5 * (1:7 - 4) / sqrt(mean((1:7 - 4)^2))  # f = 0.25 with SD 10
scores <- simulate_design(d, v = 7, m = 6, tau = tau, sd_total = 10,
                          rho = 0.4, delta = 2)
a <- analyse(scores, v = 7)
a$p_value
round(a$adjusted_means, 2)
#<<
cat("##END\n")

tut <- c(rmean = median(rnd["mean", ]), rmax = median(rnd["worst", ]),
         ratio = median(rnd["worst", ]) / pb$max)
writeLines(sprintf("%s=%.6f", names(tut), tut), "key_values_tutorial.txt")
