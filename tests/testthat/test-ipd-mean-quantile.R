set.seed(2026)

n <- c(150, 600)
y <- rnorm(sum(n), 1)
dat <- data.frame(
  Y = y,
  f = 0.3 + 0.8 * y + rnorm(sum(n), sd = 0.5),
  x = rnorm(sum(n)),
  set_label = rep(c("labeled", "unlabeled"), n)
)

lab <- dat$set_label == "labeled"
Y_l <- matrix(dat$Y[lab])
f_l <- matrix(dat$f[lab])
f_u <- matrix(dat$f[!lab])

run <- function(method, model, ...) {
  ipd(Y - f ~ 1,
    method = method, model = model, data = dat, label = "set_label", ...
  )
}

test_that("ipd() returns the PPI and PPI++ mean", {
  fit <- run("ppi", "mean")
  expect_equal(fit@coefficients[[1]], mean(f_u) + mean(Y_l - f_l))
  v <- function(x) mean((x - mean(x))^2) / length(x)
  expect_equal(fit@se[[1]], sqrt(v(f_u) + v(Y_l - f_l)))
  expect_equal(c(fit@ci), c(ppi_mean(Y_l, f_l, f_u)))

  fit <- run("ppi_plusplus", "mean", alpha = 0.1)
  expect_equal(c(fit@ci), c(ppi_plusplus_mean(Y_l, f_l, f_u, alpha = 0.1)))
})

test_that("ipd() returns the PPI and PPI++ quantile", {
  est <- ppi_plusplus_quantile_est(Y_l, f_l, f_u, q = 0.25)

  fit <- run("ppi", "quantile", q = 0.25, alpha = 0.1)
  expect_equal(fit@coefficients[[1]], est)
  expect_equal(c(fit@ci), ppi_quantile(Y_l, f_l, f_u, q = 0.25, alpha = 0.1))
  expect_true(is.na(fit@se))

  fit <- run("ppi_plusplus", "quantile", q = 0.25)
  expect_equal(fit@coefficients[[1]], est)
  expect_equal(c(fit@ci), ppi_plusplus_quantile(Y_l, f_l, f_u, q = 0.25))

  expect_error(
    run("ppi", "quantile", q = 0.25, alternative = "larger"), "two-sided"
  )
})

test_that("ipd() returns the PSPA mean and quantile", {
  fit <- run("pspa", "mean")
  ref <- pspa_mean(Y_l, f_l, f_u)
  expect_equal(fit@coefficients[[1]], ref$est)
  expect_equal(fit@se[[1]], ref$se)

  fit <- run("pspa", "quantile", q = 0.25)
  ref <- pspa_quantile(Y_l, f_l, f_u, q = 0.25)
  expect_equal(fit@coefficients[[1]], ref$est)
  expect_equal(fit@se[[1]], ref$se)
})

test_that("methods work for models without features", {
  for (model in c("mean", "quantile")) {
    fit <- if (model == "mean") run("ppi", model) else run("ppi", model, q = 0.5)
    expect_output(print(fit), "Intercept")
    expect_output(print(summary(fit)), "Intercept")
    expect_equal(nrow(tidy(fit)), 1)
    expect_equal(augment(fit)$.fitted[1], fit@coefficients[[1]])
  }
})

test_that("features are refused for the mean and quantile", {
  expect_error(
    ipd(Y - f ~ x,
      method = "ppi", model = "mean", data = dat, label = "set_label"
    ),
    "takes no features"
  )
})
