boyce.coverage.fixtures <- list(
  both = list(fit = c(0, .25, .5, .75, 1), obs = c(.25, .75, 1),
    ratio = round(c(0, 0, 5 / 3), 10), omitted = c(2L, 2L)),
  presence = list(fit = c(0, .5, 1), obs = c(.25, 1),
    ratio = c(0, 0, 1.5), omitted = c(0L, 1L)),
  background = list(fit = c(0, .25, .5, .75, 1), obs = 1,
    ratio = c(0, 0, 5), omitted = c(2L, 0L)),
  covered = list(fit = c(0, .5, 1), obs = 1,
    ratio = c(0, 0, 3), omitted = c(0L, 0L), score = 1),
  closed_endpoints = list(fit = c(0, .125, .4375, .5625, .875, 1),
    obs = c(.125, 1), ratio = c(1.5, 0, 1.5), omitted = c(0L, 0L), score = 0)
)

# Assert every warning, including its counts, rather than suppressing extras.
boyce.coverage.capture <- function(fixture, scale = 1, plot = FALSE, method = "spearman") {
  messages <- character()
  result <- withCallingHandlers(ecospat::ecospat.boyce(fixture$fit * scale,
    fixture$obs * scale, window.w = .125 * scale, res = 2,
    PEplot = plot, method = method), warning = function(w) {
      messages <<- c(messages, conditionMessage(w));invokeRestart("muffleWarning")
    })
  expected <- if (any(fixture$omitted)) sprintf(
    "Boyce index is undefined: moving windows leave %d fit and %d obs values uncovered; increase res or window.w",
    fixture$omitted[1], fixture$omitted[2]) else character()
  expect_identical(messages, expected)
  result
}

test_that("moving coverage uses actual values and closed endpoints on both scales", {
  for (fixture in boyce.coverage.fixtures) for (scale in c(1, 1000)) {
    result <- boyce.coverage.capture(fixture, scale)
    expect_equal(result$F.ratio, fixture$ratio)
    expect_equal(result$HS, c(.0625, .5, .9375) * scale)
    if (any(fixture$omitted)) expect_true(is.na(result$cor)) else
      expect_equal(result$cor, fixture$score)
  }
})

test_that("coverage invalidation applies to each method and preserves plotted diagnostics", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (method in c("spearman", "pearson", "kendall")) {
    numerical <- boyce.coverage.capture(boyce.coverage.fixtures$both, method = method)
    plotted <- boyce.coverage.capture(boyce.coverage.fixtures$both, plot = TRUE, method = method)
    expect_identical(plotted, numerical)
    expect_true(is.na(numerical$cor))
  }
  empty <- list(fit = c(0, .25, .5, .75, 1), obs = numeric(), omitted = c(2L, 0L))
  result <- boyce.coverage.capture(empty, plot = TRUE)
  expect_length(result$F.ratio, 0)
  expect_length(result$HS, 0)
  expect_true(is.na(result$cor))
})

test_that("touching, overlapping, full-range and constant windows preserve behavior", {
  fit <- c(0, .25, .5, .75, 1)
  expect_no_warning(touch <- ecospat::ecospat.boyce(fit, 1,
    window.w = .25, res = 3, PEplot = FALSE))
  expect_equal(touch$F.ratio, c(0, 0, 0, 2.5))
  expect_equal(touch$cor, 1)
  expect_no_warning(overlap <- ecospat::ecospat.boyce(fit, 1,
    window.w = .5, res = 2, PEplot = FALSE))
  expect_equal(overlap$F.ratio, round(c(0, 0, 5 / 3), 10))
  expect_equal(overlap$cor, 1)
  expect_no_warning(full <- ecospat::ecospat.boyce(fit, 1,
    window.w = 1, res = 2, PEplot = FALSE))
  expect_identical(full, list(F.ratio = 1, cor = NA_real_, HS = .5))
  expect_no_warning(constant <- ecospat::ecospat.boyce(rep(.5, 4), .5, PEplot = FALSE))
  expect_identical(constant, list(F.ratio = 1, cor = NA_real_, HS = .5))
  # Decimal grid arithmetic may make tiny geometric gaps; these values lie
  # on actual covered boundaries. Nominal spacing alone must not warn.
  expect_no_warning(decimal <- ecospat::ecospat.boyce(c(0, .1, .2, .3, .4),
    .4, window.w = .1, res = 3, PEplot = FALSE))
  expect_equal(decimal$cor, 1)
})
