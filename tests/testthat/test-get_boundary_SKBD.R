test_that("get_boundary_SKBD returns expected structure", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  d <- 3
  
  out <- get_boundary_SKBD(
    target_prob = 0.3,
    d = d,
    y = y,
    n = n,
    table_type = "baseline"
  )
  
  expect_type(out, "list")
  
  expect_true(
    all(
      c(
        "boundary_tab",
        "full_boundary_tab",
        "decision_table",
        "weight",
        "meta"
      ) %in% names(out)
    )
  )
  
  expect_equal(length(out$weight), length(y))
  
  ## ESS-calibrated weights must satisfy
  ## sum_s w_ds * n_s = n_d
  expect_equal(
    sum(out$weight * n),
    n[d],
    tolerance = 1e-8
  )
})


test_that("ESS-calibrated weights preserve current-dose sample size", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  d <- 3
  
  out <- get_boundary_SKBD(
    target_prob = 0.3,
    d = d,
    y = y,
    n = n,
    table_type = "baseline"
  )
  
  ## Data ESS is anchored at the current-dose sample size
  expect_equal(
    sum(out$weight * n),
    n[d],
    tolerance = 1e-8
  )
  
  ## Untreated doses should not contribute
  expect_equal(
    out$weight[n == 0],
    rep(0, sum(n == 0)),
    tolerance = 1e-8
  )
})


test_that("continue table can hide past columns", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  
  out <- get_boundary_SKBD(
    target_prob = 0.3,
    d = 3,
    y = y,
    n = n,
    table_type = "continue",
    show_past = FALSE,
    start_from = "next"
  )
  
  expect_equal(out$meta$table_type, "continue")
  expect_false(out$meta$show_past)
  expect_equal(out$meta$start_from, "next")
  
  expect_true(ncol(out$full_boundary_tab) > 0)
  
  ## The first displayed column should be n[d] + 1
  expect_equal(
    out$meta$start_n,
    n[3] + 1
  )
})


test_that("continue table start_from current starts at current n", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  
  out <- get_boundary_SKBD(
    target_prob = 0.3,
    d = 3,
    y = y,
    n = n,
    table_type = "continue",
    show_past = FALSE,
    start_from = "current"
  )
  
  expect_equal(
    out$meta$start_n,
    n[3]
  )
})


test_that("shared = FALSE only uses current-dose data", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  d <- 3
  
  out <- get_boundary_SKBD(
    target_prob = 0.3,
    d = d,
    y = y,
    n = n,
    shared = FALSE
  )
  
  ## No borrowing: identity kernel
  expect_equal(
    out$weight,
    c(0, 0, 1, 0, 0),
    tolerance = 1e-8
  )
  
  ## ESS condition still holds
  expect_equal(
    sum(out$weight * n),
    n[d],
    tolerance = 1e-8
  )
})


test_that("baseline and continue agree at the currently observed state", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  d <- 3
  
  out_baseline <- get_boundary_SKBD(
    target_prob = 0.3,
    d = d,
    y = y,
    n = n,
    table_type = "baseline"
  )
  
  out_continue <- get_boundary_SKBD(
    target_prob = 0.3,
    d = d,
    y = y,
    n = n,
    table_type = "continue"
  )
  
  ## Baseline table evaluated at the actually observed (y_d, n_d)
  ## must equal the first/current state of the continue table.
  decision_baseline <-
    out_baseline$decision_table[y[d] + 1, n[d]]
  
  decision_continue <-
    out_continue$decision_table[y[d] + 1, n[d]]
  
  expect_equal(
    decision_baseline,
    decision_continue
  )
})


test_that("returned weights are identical for baseline and continue modes", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  d <- 3
  
  out_baseline <- get_boundary_SKBD(
    target_prob = 0.3,
    d = d,
    y = y,
    n = n,
    table_type = "baseline"
  )
  
  out_continue <- get_boundary_SKBD(
    target_prob = 0.3,
    d = d,
    y = y,
    n = n,
    table_type = "continue"
  )
  
  ## Returned weight refers to the currently observed interim state,
  ## not to any particular hypothetical table column.
  expect_equal(
    out_baseline$weight,
    out_continue$weight,
    tolerance = 1e-8
  )
})


test_that("baseline sets first-column boundaries to NA when higher dose already treated", {
  
  y <- c(0, 1, 0)
  n <- c(3, 3, 3)
  
  out <- get_boundary_SKBD(
    target_prob = 0.3,
    d = 2,
    y = y,
    n = n,
    table_type = "baseline"
  )
  
  expect_true(
    all(
      is.na(
        out$full_boundary_tab[2:4, 1]
      )
    )
  )
})


test_that("extra_safe at lowest dose returns stop boundary and cutoff", {
  
  y <- c(0, 1, 0)
  n <- c(3, 3, 0)
  
  out <- get_boundary_SKBD(
    target_prob = 0.3,
    d = 1,
    y = y,
    n = n,
    table_type = "continue",
    extra_safe = TRUE,
    cutoff_elimin = 0.95,
    offset = 0.05
  )
  
  expect_true(
    all(
      c(
        "cutoff",
        "stop_boundary",
        "target_prob"
      ) %in% names(out)
    )
  )
  
  expect_equal(
    out$cutoff,
    0.90
  )
  
  expect_equal(
    nrow(out$stop_boundary),
    2
  )
})


test_that("constant dose_set errors", {
  
  y <- c(0, 1, 2)
  n <- c(3, 3, 3)
  
  expect_error(
    get_boundary_SKBD(
      target_prob = 0.3,
      d = 2,
      y = y,
      n = n,
      dose_set = c(1, 1, 1)
    ),
    "dose_set must have at least two distinct values"
  )
})


test_that("boundary table has expected dimensions and components", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  
  out <- get_boundary_SKBD(
    target_prob = 0.30,
    d = 3,
    y = y,
    n = n
  )
  
  expect_true(
    all(
      c(
        "boundary_tab",
        "full_boundary_tab",
        "decision_table",
        "weight"
      ) %in% names(out)
    )
  )
  
  ## Four rows:
  ## n, escalation, de-escalation, elimination
  expect_equal(
    nrow(out$boundary_tab),
    4
  )
  
  expect_equal(
    nrow(out$full_boundary_tab),
    4
  )
})


test_that("current-dose ESS equals n[d] for different borrowing strengths", {
  
  y <- c(0, 1, 2, 2, 0)
  n <- c(3, 6, 9, 3, 0)
  d <- 3
  
  borrowing_settings <- list(
    c(0.2, 0.8),
    c(0.2, 0.7),
    c(0.8, 0.8)
  )
  
  for (setting in borrowing_settings) {
    
    out <- get_boundary_SKBD(
      target_prob = 0.3,
      d = d,
      y = y,
      n = n,
      k_left = setting[1],
      k_right = setting[2]
    )
    
    expect_equal(
      sum(out$weight * n),
      n[d],
      tolerance = 1e-8
    )
  }
})