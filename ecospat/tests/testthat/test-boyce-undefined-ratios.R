# Literal counts are independent of ecospat's interval implementation.
boyce.undefined.fixtures <- list(
  gap = list(fit = c(0, .25, .75, 1), obs = c(.25, .5),
    args = list(nclass = 4), ratio = c(0, 2, Inf, 0),
    hs = c(.125, .375, .625, .875), outside = FALSE, undefined = TRUE),
  empty = list(fit = c(0, 1), obs = 1,
    args = list(nclass = 4), ratio = c(0, 2), hs = c(.125, .875),
    outside = FALSE, undefined = FALSE, score = 1),
  outside_supported_fixed = list(fit = c(.25, .5, .75), obs = c(0, 1),
    args = list(nclass = 2), ratio = c(1.5, .75), hs = c(.25, .75),
    outside = TRUE, undefined = FALSE, score = -1),
  outside_supported_moving = list(fit = c(.25, .75), obs = c(0, 1),
    args = list(window.w = .75, res = 2), ratio = c(.5, 0, .5),
    hs = c(.375, .5, .625), outside = TRUE, undefined = FALSE, score = 0),
  moving_gap = list(fit = c(0, 1), obs = .5,
    args = list(window.w = .25, res = 3), ratio = c(0, Inf, Inf, 0),
    hs = c(.125, .375, .625, .875), outside = FALSE, undefined = TRUE),
  no_finite = list(fit = c(.25, .75), obs = c(0, 1),
    args = list(window.w = .125, res = 2), ratio = c(Inf, Inf),
    hs = c(.0625, .9375), outside = TRUE, undefined = TRUE, coverage = TRUE)
)

# Capture every warning and assert its complete text and order. Unexpected
# warnings remain failures; expected warnings are not hidden from assertions.
boyce.undefined.check <- function(fixture, method, duplicate, plot) {
  messages <- character()
  result <- withCallingHandlers(do.call(ecospat::ecospat.boyce,
    c(list(fit = fixture$fit, obs = fixture$obs, method = method,
      rm.duplicate = duplicate, PEplot = plot), fixture$args)),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expected <- c(
    if (fixture$outside) "Presence suitability values fall outside the background range; observations and the combined suitability domain are retained",
    if (isTRUE(fixture$coverage)) "Boyce index is undefined: moving windows leave 2 fit and 0 obs values uncovered; increase res or window.w",
    if (fixture$undefined) "Boyce index is undefined: positive presence frequency with zero expected frequency")
  expect_identical(messages, if (length(expected)) expected else character())
  expect_equal(result$F.ratio, fixture$ratio)
  expect_equal(result$HS, fixture$hs)
  if (fixture$undefined) expect_true(is.na(result$cor)) else
    expect_equal(result$cor, fixture$score)
  expect_identical(names(result), c("F.ratio", "cor", "HS"))
  result
}

test_that("Boyce distinguishes all P/E cases without losing diagnostics", {
  for (fixture in boyce.undefined.fixtures) {
    for (method in c("spearman", "pearson", "kendall")) {
      for (duplicate in c(TRUE, FALSE)) {
        boyce.undefined.check(fixture, method, duplicate, FALSE)
      }
    }
  }
})

test_that("infinite Boyce diagnostics plot with and without finite points", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (name in names(boyce.undefined.fixtures)) {
    for (method in c("spearman", "pearson", "kendall")) {
      for (duplicate in c(TRUE, FALSE)) {
        fixture <- boyce.undefined.fixtures[[name]]
        plotted <- boyce.undefined.check(fixture, method, duplicate, TRUE)
        unplotted <- boyce.undefined.check(fixture, method, duplicate, FALSE)
        expect_identical(plotted, unplotted)
      }
    }
  }
})

test_that("the P14A artificial positive score is explicitly undefined", {
  fixture <- list(fit = seq(0, 1, .1), obs = c(2, 3), args = list(),
    outside = TRUE, undefined = TRUE)
  # Integer units of .001: starts are 29*j, width is 100; this avoids
  # borrowing the production's floating-point interval construction.
  starts <- (0:100) * 29
  background <- vapply(starts, function(x)
    sum((0:10) * 100 >= x & (0:10) * 100 <= x + 100), integer(1))
  presence <- vapply(starts, function(x)
    sum(c(2000, 3000) >= x & c(2000, 3000) <= x + 100), integer(1))
  keep <- background > 0 | presence > 0
  fixture$ratio <- round((presence[keep] / 2) / (background[keep] / 11), 10)
  fixture$hs <- (starts[keep] + 50) / 1000
  for (method in c("spearman", "pearson", "kendall")) {
    for (duplicate in c(TRUE, FALSE)) {
      boyce.undefined.check(fixture, method, duplicate, FALSE)
    }
  }
})
