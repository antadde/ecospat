boyce.plot.fixtures <- list(
  constant_prediction = list(fit = rep(.5, 4), obs = rep(.5, 2),
    args = list(), ratio = 1, hs = .5, score = NA_real_),
  empty_fixed = list(fit = c(0, .5, 1), obs = numeric(),
    args = list(nclass = 2), ratio = numeric(), hs = numeric(), score = NA_real_),
  empty_moving = list(fit = c(0, .5, 1), obs = numeric(),
    args = list(window.w = .25, res = 3), ratio = numeric(), hs = numeric(), score = NA_real_),
  constant_fixed_curve = list(fit = c(0, .25, .5, .75, 1),
    obs = c(0, .25, .5, .75, 1), args = list(nclass = 2),
    ratio = c(1, 1), hs = c(.25, .75), score = NA_real_, constant = TRUE),
  constant_moving_curve = list(fit = c(0, .25, .5, .75, 1),
    obs = c(0, .25, .5, .75, 1), args = list(window.w = .5, res = 2),
    ratio = c(1, 1, 1), hs = c(.25, .5, .75), score = NA_real_, constant = TRUE),
  single_fixed = list(fit = c(0, 1), obs = 1, args = list(nclass = 1),
    ratio = 1, hs = .5, score = NA_real_),
  ordinary = list(fit = c(0, .25, .5, .75, 1), obs = c(.5, 1),
    args = list(nclass = 2), ratio = round(c(0, 5 / 3), 10),
    hs = c(.25, .75), score = 1),
  infinite_with_finite = list(fit = c(0, .25, .75, 1), obs = c(.25, .5),
    args = list(nclass = 4), ratio = c(0, 2, Inf, 0),
    hs = c(.125, .375, .625, .875), score = NA_real_, infinite = TRUE),
  infinite_only = list(fit = c(.25, .75), obs = c(0, 1),
    args = list(window.w = .125, res = 2), ratio = c(Inf, Inf),
    hs = c(.0625, .9375), score = NA_real_, infinite = TRUE, outside = TRUE, coverage = TRUE)
)

# All warnings are compared, so numerical warnings remain part of the contract.
boyce.plot.capture <- function(fixture, method, duplicate, plot) {
  messages <- character()
  value <- withCallingHandlers(do.call(ecospat::ecospat.boyce,
    c(list(fit = fixture$fit, obs = fixture$obs, method = method,
      rm.duplicate = duplicate, PEplot = plot), fixture$args)), warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expected <- c(
    if (isTRUE(fixture$outside)) "Presence suitability values fall outside the background range; observations and the combined suitability domain are retained",
    if (isTRUE(fixture$coverage)) "Boyce index is undefined: moving windows leave 2 fit and 0 obs values uncovered; increase res or window.w",
    if (isTRUE(fixture$infinite)) "Boyce index is undefined: positive presence frequency with zero expected frequency",
    if (isTRUE(fixture$constant) && !duplicate) "the standard deviation is zero")
  expect_identical(messages, if (length(expected)) expected else character())
  list(value = value, warnings = messages)
}

for (name in names(boyce.plot.fixtures)) {
  test_that(paste("Boyce plotting preserves diagnostics and warnings for", name), {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    fixture <- boyce.plot.fixtures[[name]]
    for (method in c("spearman", "pearson", "kendall")) {
      for (duplicate in c(TRUE, FALSE)) {
        numerical <- boyce.plot.capture(fixture, method, duplicate, FALSE)
        expect_equal(numerical$value$F.ratio, fixture$ratio)
        expect_equal(numerical$value$HS, fixture$hs)
        expect_equal(numerical$value$cor, fixture$score)
        plotted <- boyce.plot.capture(fixture, method, duplicate, TRUE)
        expect_identical(plotted, numerical)
      }
    }
  })
}

test_that("Boyce plotting does not inherit caller or global selection indices", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  had.r <- exists("r", envir = .GlobalEnv, inherits = FALSE)
  if (had.r) saved.r <- get("r", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had.r) assign("r", saved.r, envir = .GlobalEnv) else
      if (exists("r", envir = .GlobalEnv, inherits = FALSE)) rm("r", envir = .GlobalEnv)
  }, add = TRUE)
  call.with.r <- function(fixture, plot) {
    r <- new.env(parent = emptyenv())
    boyce.plot.capture(fixture, "spearman", TRUE, plot)
  }
  for (state in c("absent", "empty", "invalid", "out_of_bounds")) {
    if (exists("r", envir = .GlobalEnv, inherits = FALSE)) rm("r", envir = .GlobalEnv)
    if (state != "absent") assign("r", switch(state,
      empty = integer(), invalid = new.env(parent = emptyenv()),
      out_of_bounds = 9999L), envir = .GlobalEnv)
    for (name in c("constant_prediction", "empty_fixed", "single_fixed", "ordinary")) {
      fixture <- boyce.plot.fixtures[[name]]
      expect_identical(call.with.r(fixture, TRUE), call.with.r(fixture, FALSE))
    }
  }
})
