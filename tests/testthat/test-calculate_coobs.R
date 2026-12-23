test_that("Input classes", {
  expect_error(calculate_coobs(mraster = mrastersmall[[1:2]], existing = existing, cores = "A"), "'cores' must be a numeric value >= 1")
  expect_error(calculate_coobs(mraster = mrastersmall[[1:2]], existing = existing, cores = 0), "'cores' must be a numeric value >= 1")
})

test_that("Single-core execution works without parallel packages", {
  skip_on_cran()

  o <- calculate_coobs(mraster = mrastersmall[[1:2]], existing = existing, cores = 1)

  expect_equal(nrow(o), 110L)
  expect_equal(ncol(o), 141L)
  expect_equal(nlyr(o), 2L)

  expect_named(o, c("COOB", "COOBclass"))

  expect_s4_class(o, "SpatRaster")
})

test_that("Total outputs", {
  skip_on_cran()
  skip_if_not_installed("doSNOW")
  skip_if_not_installed("snow")
  skip_if_not_installed("foreach")

  o <- calculate_coobs(mraster = mrastersmall[[1:2]], existing = existing, plot = TRUE, cores = 4)

  expect_equal(nrow(o), 110L)
  expect_equal(ncol(o), 141L)
  expect_equal(nlyr(o), 2L)

  expect_named(o, c("COOB", "COOBclass"))

  expect_s4_class(o, "SpatRaster")
})
