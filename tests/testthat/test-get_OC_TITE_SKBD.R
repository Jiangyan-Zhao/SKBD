test_that("get_OC_TITE_SKBD returns core summary outputs", {
  out <- get_OC_TITE_SKBD(
    target_prob = 0.2,
    tox_prob = c(0.05, 0.15, 0.25),
    n_cohort = 2,
    cohort_size = 3,
    n_trial = 4,
    seed = 2,
    tau = 1,
    accrual = 1,
    shared = FALSE,
    light_return = TRUE,
    dist_DLT = "uniform",
    dist_enter = "uniform"
  )

  expect_true(all(c("PCS", "PCA", "Y", "N", "dose_select", "duration_mean") %in% names(out)))
  expect_equal(dim(out$Y), c(4, 3))
  expect_equal(dim(out$N), c(4, 3))
})

test_that("get_OC_TITE_SKBD returns paths when light_return = FALSE", {
  out <- get_OC_TITE_SKBD(
    target_prob = 0.25,
    tox_prob = c(0.1, 0.2, 0.35),
    n_cohort = 2,
    cohort_size = 3,
    n_trial = 3,
    seed = 3,
    tau = 1,
    accrual = 1,
    light_return = FALSE,
    dist_DLT = "uniform",
    dist_enter = "exp"
  )

  expect_true(all(c("dose_Paths", "DLT_Paths") %in% names(out)))
  expect_equal(dim(out$dose_Paths), c(3, 6))
  expect_equal(dim(out$DLT_Paths), c(3, 6))
})

test_that("get_OC_TITE_SKBD validates prior_p length", {
  expect_error(
    get_OC_TITE_SKBD(
      target_prob = 0.2,
      tox_prob = c(0.05, 0.15, 0.25),
      n_cohort = 2,
      cohort_size = 3,
      n_trial = 2,
      tau = 1,
      accrual = 1,
      prior_p = c(0.2, 0.3)
    ),
    "prior_p"
  )
})

test_that("TITE-SKBD supports scalar and dose-specific priors", {
  args <- list(
    target_prob = 0.3,
    tox_prob = c(0.1, 0.2, 0.3, 0.4, 0.5),
    n_cohort = 10,
    cohort_size = 3,
    n_trial = 20,
    seed = 6
  )
  
  out1 <- do.call(get_OC_TITE_SKBD, args)
  
  out2 <- do.call(
    get_OC_TITE_SKBD,
    c(args, list(pri_alpha = 1, pri_beta = 1))
  )
  
  out3 <- do.call(
    get_OC_TITE_SKBD,
    c(args, list(pri_alpha = rep(1, 5), pri_beta = rep(1, 5)))
  )
  
  expect_equal(out1, out2)
  expect_equal(out1, out3)
  
  expect_error(
    do.call(get_OC_TITE_SKBD, c(args, list(pri_alpha = c(1, 2)))),
    "pri_alpha"
  )
})

test_that("TITE-SKBD returns consistent operating characteristics", {
  out <- get_OC_TITE_SKBD(
    target_prob = 0.3,
    tox_prob = c(0.1, 0.2, 0.3, 0.4, 0.5),
    n_cohort = 10,
    cohort_size = 3,
    n_trial = 20
  )
  
  expect_equal(sum(out$select_percent), 100)
  
  expect_true(all(out$Y <= out$N))
  expect_true(all(rowSums(out$N) <= 30))
  
  expect_equal(
    out$earlystop_percent,
    mean(rowSums(out$N) < 30) * 100
  )
  
  expect_equal(
    out$above_MTD,
    sum(out$N[, 4:5]) / sum(out$N) * 100
  )
  
  expect_equal(
    out$ROD60,
    mean(rowSums(out$N[, 4:5]) > 0.6 * rowSums(out$N)) * 100
  )
  
  expect_true(out$ROD80 <= out$ROD60)
  expect_true(out$duration_mean >= 3)
  
  expect_true(out$MTD_elimination_percent >= 0)
  expect_true(out$MTD_elimination_percent <= 100)
  
  expect_true(out$above_MTD_elimination_percent >= 0)
  expect_true(out$above_MTD_elimination_percent <= 100)
})

test_that("light_return does not affect simulation results", {
  args <- list(
    target_prob = 0.3,
    tox_prob = c(0.1, 0.2, 0.3, 0.4, 0.5),
    n_cohort = 10,
    cohort_size = 3,
    n_trial = 20,
    seed = 6
  )
  
  out1 <- do.call(
    get_OC_TITE_SKBD,
    c(args, list(light_return = TRUE))
  )
  
  out2 <- do.call(
    get_OC_TITE_SKBD,
    c(args, list(light_return = FALSE))
  )
  
  expect_equal(out1, out2[names(out1)])
})

test_that("final safety assessment excludes overly toxic doses", {
  out <- get_OC_TITE_SKBD(
    target_prob = 0.3,
    tox_prob = c(0.5, 0.6, 0.7),
    n_cohort = 1,
    cohort_size = 3,
    pri_alpha = 100,
    pri_beta = 1,
    n_trial = 5
  )
  
  expect_true(all(out$dose_select == -1))
  expect_equal(out$earlystop_percent, 0)
  expect_true(out$duration_mean >= 3)
})

test_that("TITE-SKBD supports single-patient cohorts", {
  out <- get_OC_TITE_SKBD(
    target_prob = 0.3,
    tox_prob = c(0.05, 0.15, 0.3),
    n_cohort = 6,
    cohort_size = 1,
    pri_alpha = 1,
    pri_beta = 100,
    n_trial = 5
  )
  
  expect_true(all(rowSums(out$N) == 6))
  expect_true(is.finite(out$duration_mean))
})