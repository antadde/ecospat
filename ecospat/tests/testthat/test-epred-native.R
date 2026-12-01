test_that("Epred preserves threshold boundaries, missing values and aggregation", {
  x <- matrix(c(-Inf, .49, .5, .51, Inf, NA, NaN,
                Inf, .5, .49, .51, -Inf, .7, .2), 7,
              dimnames = list(letters[1:7], c("GLM", "RF")))
  binary <- matrix(c(0, 0, 1, 1, 1, NA, NaN,
                     1, 1, 0, 1, 0, 1, 0), 7,
                   dimnames = list(paste0("data", 1:7), colnames(x)))
  expected <- cbind(binary * 1000,
                    E = round((binary[, 1] + 3 * binary[, 2]) / 4 * 1000))
  expect_identical(ecospat.Epred(x, w = c(1, 3), th = .5), expected)
  expect_identical(ecospat.Epred(x, th = .5),
                   cbind(binary * 1000, E = round(rowSums(binary) / 2 * 1000)))
  expect_identical(ecospat.Epred(x, w = c(1, 3), th = 0),
                   cbind(x, E = round((x[, 1] + 3 * x[, 2]) / 4)))
  expect_identical(ecospat.Epred(x), cbind(x, E = round(rowSums(x) / 2)))
  scaled <- matrix(c(-100, 0, 500, 1000, 500, 501), 3)
  colnames(scaled) <- c("a", "b")
  expect_equal(unname(ecospat.Epred(scaled, th = 500)[, 1:2]),
               matrix(c(0, 0, 1000, 1000, 1000, 1000), 3))
  expect_error(ecospat.Epred(1:3, w = 1, th = .5), "dim")
  expect_error(ecospat.Epred(1:3, w = 1, th = 0), "dim")
  expect_error(ecospat.Epred(matrix(1:2, 1), th = .5), "dim")
  expect_error(ecospat.Epred(matrix(1:4, 2), th = NA), "missing value")
})

test_that("Epred agrees with the actual biomod2 numeric transformation", {
  skip_if_not_installed("biomod2")
  x <- matrix(c(-Inf, -.5, 0, .5, Inf, NA, NaN,
                 .5, 0, .7, Inf, -Inf, NaN, NA), 7,
              dimnames = list(letters[1:7], c("a", "b")))
  for (threshold in c(-1, .5, 500, -Inf, Inf)) {
    binary <- apply(x, 2, function(z)
      biomod2::bm_BinaryTransformation(z, threshold))
    for (weights in list(c(1, 1), c(1, 3))) {
      expected <- round(cbind(binary,
        E = apply(binary, 1, function(z) sum(z * weights) / sum(weights))) * 1000)
      expect_identical(ecospat.Epred(x, weights, threshold), expected)
    }
  }
  single <- matrix(c(.2, .5, .8), ncol = 1,
                   dimnames = list(letters[1:3], "a"))
  binary <- apply(single, 2, function(z) biomod2::bm_BinaryTransformation(z, .5))
  expect_identical(ecospat.Epred(single, th = .5),
                   round(cbind(binary, E = binary[, 1]) * 1000))
})
