fano <- rbind(c(1,2,3), c(1,4,5), c(1,6,7), c(2,4,6), c(2,5,7), c(3,4,7), c(3,5,6))

test_that("BIBD parameters and check", {
  p <- bibd_parameters(7, 3)
  expect_equal(unname(p[c("b", "r", "lambda")]), c(7, 3, 1))
  expect_equal(p[["E"]], 7 / 9)
  expect_true(is_bibd(fano, 7))
  expect_false(is_bibd(fano[-1, ], 7))
  expect_equal(unname(bibd_parameters(9, 3)[c("b", "r", "lambda")]), c(12, 4, 1))
})

test_that("position-balanced design is a Youden square for the Fano plane", {
  set.seed(1)
  d <- make_design(7, 3, 7, "bibd_position", blocks = fano)
  expect_true(is_bibd(d, 7))
  for (p in 1:3) expect_equal(sort(d[, p]), 1:7)
})

test_that("all-orders design uses each block in the 6 orders", {
  d <- make_design(7, 3, 42, "bibd_allorders", blocks = fano)
  expect_equal(nrow(unique(d)), 42)
  expect_true(is_bibd(t(apply(d, 1, sort)), 7))
})

test_that("exact pair precision of a BIBD matches 2k/(lambda* v)", {
  set.seed(2)
  d <- make_design(7, 3, 14, "bibd_position", blocks = fano)
  pp <- pair_precision(d, 7)
  expect_equal(pp$max, 2 * 3 / (2 * 1 * 7), tolerance = 1e-8)
  expect_equal(pp$mean, pp$max, tolerance = 1e-8)
  expect_equal(pp$not_estimable, 0)
})

test_that("generic exact power equals the BIBD closed form", {
  set.seed(3)
  d <- make_design(7, 3, 21, "bibd_position", blocks = fano)
  par <- bibd_parameters(7, 3)
  for (f in c(0.2, 0.4)) for (rho in c(0.2, 0.6))
    expect_equal(power_exact(d, 7, f, rho), power_bibd(par, 21, f, rho), tolerance = 1e-8)
})

test_that("efficiency against between-learner design is exact", {
  # per observation: BIBD with n learners x k obs vs n*k learners x 1 obs
  set.seed(4)
  d <- make_design(7, 3, 21, "bibd_position", blocks = fano)
  rho <- 0.3
  v_bibd <- pair_precision(d, 7)$max * (1 - rho)
  between <- matrix(rep(1:7, 9), ncol = 1)            # 63 learners, 9 per system
  v_between <- pair_precision(between, 7)$max
  expect_equal(v_between / v_bibd, efficiency_vs_between(bibd_parameters(7, 3), rho), tolerance = 1e-8)
})

test_that("random allocation with few units can leave pairs non-estimable", {
  set.seed(5)
  bad <- 0
  for (i in 1:200) bad <- bad + (pair_precision(t(replicate(7, sample(7, 3))), 7)$not_estimable > 0)
  expect_gt(bad, 0)
})

test_that("simulation and analysis run and recover a null", {
  set.seed(6)
  d <- make_design(7, 3, 42, "bibd_allorders", blocks = fano)
  p <- replicate(200, analyse(simulate_design(d, 7, tau = rep(0, 7)), 7)$p_value)
  expect_lt(abs(mean(p < 0.05) - 0.05), 0.04)
})

test_that("recommend returns one recommended feasible design", {
  set.seed(7)
  r <- recommend(7, 3, 42, nsim = 30)
  expect_true(all(c("between", "bibd_position", "random") %in% r$design))
  expect_equal(sum(r$recommended), 1)
})
