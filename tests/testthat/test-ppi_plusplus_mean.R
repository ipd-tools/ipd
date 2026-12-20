sim_mean <- function(n, N) {
  f_l <- matrix(sin(seq_len(n)), ncol = 1)
  list(
    Y_l = f_l + matrix(cos(3 * seq_len(n)) / 2, ncol = 1),
    f_l = f_l,
    f_u = matrix(sin(seq_len(N) + 0.3), ncol = 1)
  )
}

test_that("ppi_plusplus_mean() accepts samples of different sizes", {
  d <- sim_mean(40, 300)

  ci <- ppi_plusplus_mean(d$Y_l, d$f_l, d$f_u)
  est <- ppi_plusplus_mean_est(d$Y_l, d$f_l, d$f_u)

  # the interval is centered at the point estimate with the same tuning
  expect_equal(mean(ci), as.numeric(est))
})

test_that("ppi_plusplus_mean() tunes lhat with the sample weights", {
  # equal sizes, so misplaced weights do not raise an error; the trend makes
  # the weighted mean differ from the unweighted one
  d <- sim_mean(60, 60)
  trend <- seq(0, 6, length.out = 60)
  d <- lapply(d, function(x) x + trend)
  w_l <- seq(0.2, 1.8, length.out = 60)
  w_u <- seq(1.8, 0.2, length.out = 60)

  ci <- ppi_plusplus_mean(d$Y_l, d$f_l, d$f_u, w_l = w_l, w_u = w_u)
  est <- ppi_plusplus_mean_est(d$Y_l, d$f_l, d$f_u, w_l = w_l, w_u = w_u)

  expect_equal(mean(ci), as.numeric(est))
})
