# Exact variance of tau2 - tau1 under learner fixed effects, from (X'X)^-1, vs formula.
base_design <- rbind(c(1,2,3), c(4,1,5), c(6,7,1), c(2,6,4), c(7,5,2), c(3,4,7), c(5,3,6))
v <- 7; b <- 7; k <- 3; lambda <- 1
for (m in c(1, 12)) {
  rows <- list(); id <- 0
  for (j in 1:b) for (l in 1:m) { id <- id + 1
    rows[[id]] <- data.frame(learner = id, sys = base_design[j, ]) }
  d <- do.call(rbind, rows); d$learner <- factor(d$learner); d$sys <- factor(d$sys)
  X <- model.matrix(~ learner + sys, d)
  V <- solve(crossprod(X))
  exact <- V["sys2", "sys2"]
  formula <- 2 * k / (m * lambda * v)
  n_learn <- b * m; n_arm <- n_learn * k / v
  cat(sprintf("m=%d  exact var=%.5f  formula=%.5f  efficiency vs between=%.4f  E=%.4f\n",
              m, exact, formula, (2 / n_arm) / exact, lambda * v / (3 * k)))
}
