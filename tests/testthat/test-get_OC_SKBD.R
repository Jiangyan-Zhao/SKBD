test_that("get_OC_SKBD returns core summary fields", {
  out <- get_OC_SKBD(
    target_prob = 0.3,
    tox_prob = c(0.05, 0.15, 0.3),
    n_cohort = 2,
    cohort_size = 3,
    n_trial = 6,
    seed = 1,
    shared = FALSE,
    light_return = TRUE
  )

  expect_true(all(c("PCS", "PCA", "Y", "N", "dose_select", "select_percent") %in% names(out)))
  expect_equal(dim(out$Y), c(6, 3))
  expect_equal(dim(out$N), c(6, 3))
  expect_equal(length(out$dose_select), 6)
})

test_that("get_OC_SKBD returns paths when light_return = FALSE", {
  out <- get_OC_SKBD(
    target_prob = 0.25,
    tox_prob = c(0.05, 0.2, 0.35),
    n_cohort = 2,
    cohort_size = 3,
    n_trial = 4,
    seed = 7,
    shared = TRUE,
    light_return = FALSE
  )

  expect_true(all(c("dose_Paths", "DLT_Paths") %in% names(out)))
  expect_equal(dim(out$dose_Paths), c(4, 6))
  expect_equal(dim(out$DLT_Paths), c(4, 6))
})

test_that("get_OC_SKBD validates invalid start_dose", {
  expect_error(
    get_OC_SKBD(
      target_prob = 0.3,
      tox_prob = c(0.05, 0.15, 0.3),
      n_cohort = 2,
      cohort_size = 3,
      start_dose = 0,
      n_trial = 2
    ),
    "start_dose"
  )
})

test_that("OC simulation returns main summaries", {
  out <- get_OC_SKBD(
    target_prob = 0.30,
    tox_prob = c(0.05, 0.12, 0.30, 0.45, 0.60),
    n_cohort = 3,
    cohort_size = 3,
    n_trial = 5,
    seed = 1
  )
  expect_true(all(c("PCS", "PCA", "above_MTD", "ROD60", "ROD80") %in% names(out)))
})

test_that("get_OC_SKBD expands scalar prior shapes across doses", {
  args <- list(
    target_prob = 0.30, tox_prob = c(0.05, 0.15, 0.30),
    n_cohort = 3, cohort_size = 3, n_trial = 6, light_return = FALSE
  )

  expect_identical(
    do.call(get_OC_SKBD, args),
    do.call(get_OC_SKBD, c(args, list(pri_alpha = rep(1, 3), pri_beta = rep(1, 3))))
  )
  expect_identical(
    do.call(get_OC_SKBD, c(args, list(pri_alpha = 0.5, pri_beta = 2))),
    do.call(get_OC_SKBD, c(args, list(pri_alpha = rep(0.5, 3), pri_beta = rep(2, 3))))
  )
})

test_that("get_OC_SKBD uses the prior shapes for the current dose", {
  alpha_prior <- get_OC_SKBD(
    target_prob = 0.30, tox_prob = rep(0, 3),
    n_cohort = 2, cohort_size = 3, start_dose = 2, n_trial = 1,
    pri_alpha = c(1, 100, 1), pri_beta = 1
  )
  expect_equal(as.numeric(alpha_prior$N), c(3, 3, 0))

  beta_prior <- get_OC_SKBD(
    target_prob = 0.30, tox_prob = rep(1, 3),
    n_cohort = 2, cohort_size = 3, start_dose = 2, n_trial = 1,
    pri_alpha = 1, pri_beta = c(1, 100, 1), shared = FALSE
  )
  expect_equal(as.numeric(beta_prior$N), c(0, 3, 3))
})

test_that("get_OC_SKBD rejects invalid prior shapes", {
  expect_error(
    get_OC_SKBD(0.30, c(0.05, 0.15, 0.30), 2, 3, pri_alpha = c(1, 1)),
    "pri_alpha"
  )
  expect_error(
    get_OC_SKBD(0.30, c(0.05, 0.15, 0.30), 2, 3, pri_beta = c(1, 0, 1)),
    "pri_beta"
  )
  expect_error(
    get_OC_SKBD(0.30, c(0.05, 0.15, 0.30), 2, 3, pri_beta = Inf),
    "pri_beta"
  )
})
