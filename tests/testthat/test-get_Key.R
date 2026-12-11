test_that("get_Key handles boundary keys correctly", {
  for (phi in c(0.1, 0.2, 0.3, 0.9)) {
    keys <- get_Key(phi)
    
    expect_equal(min(keys), 0)
    expect_equal(max(keys), 1)
    expect_true(all(diff(keys) > 0))
  }
})