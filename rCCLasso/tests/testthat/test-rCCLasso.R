
make_test_composition <- function(n = 50, p = 5, seed = 123) {
  set.seed(seed)

  x <- matrix(
    stats::rexp(n * p),
    nrow = n,
    ncol = p
  )

  x / rowSums(x)
}


test_that("rCCLasso returns the expected output structure", {
  x <- make_test_composition()

  fit <- rCCLasso(
    comp.data = x,
    n_runs = 2,
    seed = 123,
    fdr = TRUE
  )

  expect_type(fit, "list")
  expect_named(fit, c("corr", "p_vals","lambda"))
  expect_true(is.matrix(fit$corr))
  expect_true(is.matrix(fit$p_vals))
})


test_that("output matrices have the expected dimensions", {
  x <- make_test_composition(p = 5)

  fit <- rCCLasso(
    comp.data = x,
    n_runs = 2,
    seed = 123
  )

  expect_equal(dim(fit$corr), c(5, 5))
  expect_equal(dim(fit$p_vals), c(5, 5))
})


test_that("output matrices are symmetric", {
  x <- make_test_composition()

  fit <- rCCLasso(
    comp.data = x,
    n_runs = 2,
    seed = 123
  )

  expect_equal(fit$corr, t(fit$corr), tolerance = 1e-8)
  expect_equal(fit$p_vals, t(fit$p_vals), tolerance = 1e-8)
})


test_that("p-values are valid", {
  x <- make_test_composition()

  fit <- rCCLasso(
    comp.data = x,
    n_runs = 2,
    seed = 123
  )

  expect_true(all(fit$p_vals >= 0, na.rm = TRUE))
  expect_true(all(fit$p_vals <= 1, na.rm = TRUE))
})


test_that("results are reproducible with the same seed", {
  x <- make_test_composition()

  fit1 <- rCCLasso(
    comp.data = x,
    n_runs = 2,
    seed = 1234
  )

  fit2 <- rCCLasso(
    comp.data = x,
    n_runs = 2,
    seed = 1234
  )

  expect_equal(fit1$corr, fit2$corr)
  expect_equal(fit1$p_vals, fit2$p_vals)
})
