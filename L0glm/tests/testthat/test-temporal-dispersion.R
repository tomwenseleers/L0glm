test_that("two temporal orders fit the interior lag-one moments exactly", {
  set.seed(148)
  y <- matrix(rpois(6000L, 200), 1000L)
  ans <- temporalDispersion(y, order = c(4L, 8L), method = "moment",
                            correlation = "lag1", ncores = 1L)
  d <- ans$pooled_by_order
  b <- ans$pooled
  expect_lt(abs(b[["correlation"]]), 0.5)
  predicted <- b[["dispersion"]] - 2 * d$order / (d$order + 1) * b[["lag1"]]
  expect_equal(predicted, d$moment, tolerance = 1e-12)
  expect_lt(b[["relative_error"]], 1e-12)
})

test_that("two temporal orders retain the nonnegative endpoint constraint", {
  y <- matrix((seq_len(50L) / 50)^4)
  ans <- temporalDispersion(y, gaussian(), order = c(4L, 8L), method = "moment",
    correlation = "lag1", minimum_mean = 0, ncores = 1L)
  d <- ans$pooled_by_order
  t <- 1 / (2 * (d$order + 1))
  endpoint <- sum(d$cells * t * d$moment) / sum(d$cells * t^2)
  expect_equal(ans$pooled[["correlation"]], 0.5, tolerance = 1e-12)
  expect_equal(ans$pooled[["long_run"]] / endpoint, 1, tolerance = 1e-12)
  expect_equal(ans$pooled[["dispersion"]] / endpoint, 0.5, tolerance = 1e-12)
})
