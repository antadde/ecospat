# Small fixtures exercise recovery without fitting any engine.
recovery.data <- list(response = rep(c(0, 1), 4),
  predictors = data.frame(d = 1:8, b = (1:8)^2, a = sin(1:8), c = cos(1:8),
                          row.names = paste0("obs", c(8, 2, 7, 1, 6, 3, 5, 4))),
  species = "partial")
recovery.folds <- matrix(TRUE, 8, 2,
  dimnames = list(rownames(recovery.data$predictors), c("RUN9", "RUN2")))
recovery.folds[1:2, 1] <- FALSE
recovery.folds[3:4, 2] <- FALSE

recovery.mocks <- function(fitting = identity,
                           prediction = function(object, newdata) seq_len(nrow(newdata)) / 10,
                           .env = parent.frame()) {
  calls <- setNames(integer(4), c("GLM", "GAM", "RF", "GBM"))
  engine <- function(algorithm) function(formula, data, ...) {
    calls[algorithm] <<- calls[algorithm] + 1L
    fitting(list(algorithm = algorithm, index = unname(calls[algorithm]),
                 converged = TRUE, n.trees = 2500, rows = rownames(data)))
  }
  local_mocked_bindings(glm = engine("GLM"), predict = function(object, newdata, type, ...) {
    p <- prediction(object, newdata)
    if (object$algorithm == "RF") cbind("0" = 1 - p, "1" = p) else p
  }, .package = "stats", .env = .env)
  local_mocked_bindings(gam = engine("GAM"), .package = "mgcv", .env = .env)
  local_mocked_bindings(randomForest = engine("RF"), .package = "randomForest", .env = .env)
  local_mocked_bindings(gbm = engine("GBM"), gbm.perf = function(...) 7L,
                        .package = "gbm", .env = .env)
}

recovery.model <- function(models = "GLM", pairs = 6L, ...) {
  folder <- tempfile("esm-recovery-")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  ecospat.ESM.Modeling(recovery.data, DataSplitTable = recovery.folds,
    models = models, which.biva = pairs, weighting.score = "AUC",
    modeling.id = "recovery", outdir = folder, ...)
}

test_that("failed validation and Full runs keep their exact slots and identities", {
  for (failed in c(1L, 3L)) {
    recovery.mocks(fitting = function(fit) {
      if (fit$index == failed) stop("controlled fit failure")
      fit
    })
    warnings <- capture_warnings(m <- recovery.model())
    run <- c("RUN9", "RUN2", "Full")[failed]
    expect_length(warnings, 1L)
    expect_match(warnings, paste0("GLM pair 6, run ", run, " .*controlled fit failure"))
    expect_identical(m$failures, data.frame(algorithm = "GLM", pair.id = "6", run = run,
      stage = "fitting", reason = "controlled fit failure"))
    expect_named(m, c("backend", "modeling.id", "models", "calib.lines", "NbRunEval", "data",
                      "which.biva", "pairs", "mymodels", "predictions", "case.weights",
                      "weighting.score", "wd", "failures"))
    expect_named(m$mymodels, "6")
    expect_named(m$mymodels[["6"]], c("RUN9", "RUN2", "Full"))
    expect_null(m$mymodels[["6"]][[run]])
    expect_identical(m$calib.lines, cbind(recovery.folds, Full = TRUE))
    expect_identical(rownames(m$predictions[["6"]]), rownames(recovery.data$predictors))
    expect_identical(m$pairs[, "6"], c("a", "c"))
    expect_true(all(is.na(m$predictions[["6"]][, run])))
    for (other in setdiff(colnames(m$calib.lines), run)) {
      expect_identical(unname(m$predictions[["6"]][, other]), (1:8) / 10)
      expect_identical(m$mymodels[["6"]][[other]]$rows,
                       rownames(recovery.data$predictors)[m$calib.lines[, other]])
    }
    path <- tempfile(fileext = ".rds")
    saveRDS(m, path)
    expect_identical(readRDS(path), m)
    unlink(path)
  }
})

test_that("a wholly failed pair preserves nonconsecutive requested pair identities", {
  recovery.mocks(fitting = function(fit) {
    if (fit$index <= 3) stop("pair failed")
    fit
  })
  expect_warning(m <- recovery.model(pairs = c(6L, 2L)), "3 model run\\(s\\) unavailable")
  expect_identical(colnames(m$pairs), c("6", "2"))
  expect_named(m$mymodels, c("6", "2"))
  expect_true(all(vapply(m$mymodels[["6"]], is.null, logical(1))))
  expect_true(all(is.na(m$predictions[["6"]])))
  expect_identical(m$failures$pair.id, rep("6", 3))
  expect_false(any(m$failures$pair.id %in% c("1", "3", "4", "5")))
  expect_equal(unname(m$predictions[["2"]]), matrix(rep((1:8) / 10, 3), 8))
})

test_that("a failed algorithm does not discard surviving engines or reorder identities", {
  recovery.mocks(fitting = function(fit) {
    if (fit$algorithm == "GLM") stop("algorithm failed")
    fit
  })
  algorithms <- c("RF", "GLM", "GBM", "GAM")
  expect_warning(m <- recovery.model(models = algorithms), "3 model run")
  expect_identical(m$models, algorithms)
  expect_named(m$mymodels, paste0(algorithms, ".6"))
  expect_identical(m$failures$algorithm, rep("GLM", 3))
  expect_true(all(is.na(m$predictions$GLM.6)))
  for (algorithm in setdiff(algorithms, "GLM")) {
    expect_equal(unname(m$predictions[[paste0(algorithm, ".6")]]),
                 matrix(rep((1:8) / 10, 3), 8))
  }
  expect_identical(m$mymodels$GBM.6$Full$n.trees_optim, 7L)
})

test_that("total failure errors summarize identities and failure stages", {
  for (algorithm in c("GLM", "GAM", "RF", "GBM")) {
    recovery.mocks(fitting = function(fit) stop("engine failed"))
    expect_error(recovery.model(models = algorithm),
      paste0("No usable native ESM models: all 3 model runs failed; ", algorithm,
             " pair 6, run RUN9 \\(fitting\\): engine failed"))
  }
  recovery.mocks(prediction = function(...) stop("prediction failed"))
  expect_error(recovery.model(), "all 3 model runs failed.*\\(prediction\\): prediction failed")
})

test_that("prediction errors retain fitted models and leave entire columns NA", {
  recovery.mocks(prediction = function(object, newdata) {
    if (object$index == 1) stop("prediction failed")
    seq_len(nrow(newdata)) / 10
  })
  expect_warning(m <- recovery.model(), "RUN9 \\(prediction\\): prediction failed")
  expect_identical(m$failures$stage, "prediction")
  expect_identical(m$mymodels[["6"]]$RUN9$converged, TRUE)
  expect_true(all(is.na(m$predictions[["6"]][, "RUN9"])))
  expect_identical(unname(m$predictions[["6"]][, "Full"]), (1:8) / 10)
})

test_that("GLM and GAM nonconvergence is distinguished from fitting errors", {
  for (algorithm in c("GLM", "GAM")) {
    recovery.mocks(fitting = function(fit) {
      if (fit$index == 1) fit$converged <- FALSE
      fit
    })
    expect_warning(m <- recovery.model(models = algorithm), "RUN9 \\(convergence\\): fit did not converge")
    expect_identical(m$failures$stage, "convergence")
    expect_null(m$mymodels[["6"]]$RUN9)
    expect_true(all(is.na(m$predictions[["6"]][, "RUN9"])))
    expect_false(is.null(m$mymodels[["6"]]$Full))
  }
})

test_that("invalid predictions cannot be recycled, filtered, clipped or replaced", {
  invalid <- list(short = 0.2, long = rep(0.2, 9), missing = c(NA_real_, rep(.2, 7)),
    nan = c(NaN, rep(.2, 7)), infinite = c(Inf, rep(.2, 7)),
    negative = c(-.01, rep(.2, 7)), above.one = c(1.01, rep(.2, 7)),
    matrix = matrix(.2, 8, 1), nonnumeric = rep("0.2", 8))
  for (bad in invalid) {
    recovery.mocks(prediction = function(object, newdata) {
      if (object$index == 1) bad else seq_len(nrow(newdata)) / 10
    })
    expect_warning(m <- recovery.model(), "RUN9 \\(prediction\\)")
    expect_identical(m$failures$stage, "prediction")
    expect_true(all(is.na(m$predictions[["6"]][, "RUN9"])))
    expect_false(is.null(m$mymodels[["6"]]$RUN9))
    expect_identical(unname(m$predictions[["6"]][, "RUN2"]), (1:8) / 10)
  }
})

test_that("warnings and constant probabilities do not become failures", {
  for (constant in c(0, .5, 1)) {
    recovery.mocks(fitting = function(fit) {
      if (fit$index == 1) warning("ordinary fitting warning")
      fit
    }, prediction = function(object, newdata) rep(constant, nrow(newdata)))
    expect_warning(m <- recovery.model(), "ordinary fitting warning")
    expect_identical(nrow(m$failures), 0L)
    expect_identical(names(m$failures), c("algorithm", "pair.id", "run", "stage", "reason"))
    expect_true(all(m$predictions[["6"]] == constant))
  }
})

test_that("recovery does not retry fits, reset RNG or change successful predictions", {
  set.seed(123)
  expected <- runif(3)
  expected.state <- .Random.seed
  recovery.mocks(fitting = function(fit) {
    fit$draw <- runif(1)
    if (fit$index == 1) stop("after RNG draw")
    fit
  }, prediction = function(object, newdata) rep(object$draw, nrow(newdata)))
  set.seed(123)
  expect_warning(m <- recovery.model(), "after RNG draw")
  expect_identical(.Random.seed, expected.state)
  expect_identical(m$mymodels[["6"]]$RUN2$draw, expected[2])
  expect_identical(m$mymodels[["6"]]$Full$draw, expected[3])
  expect_true(all(m$predictions[["6"]][, "Full"] == expected[3]))
})

test_that("global input and invalid calibration errors are not recovered", {
  recovery.mocks()
  bad <- recovery.folds
  bad[, 1] <- recovery.data$response == 1
  expect_error(ecospat.ESM.Modeling(recovery.data, DataSplitTable = bad,
    models = "GLM", which.biva = 6L, weighting.score = "AUC"),
    "calibration requires both response classes")
  bad <- recovery.data
  bad$predictors[1, 1] <- NA_real_
  expect_error(ecospat.ESM.Modeling(bad, DataSplitTable = recovery.folds,
    models = "GLM", weighting.score = "AUC"), "complete, finite numeric predictors")
})


test_that("one-dimensional prediction arrays retain the existing GAM contract", {
  recovery.mocks(prediction = function(object, newdata) array((1:8) / 10, dim = 8L))
  expect_no_warning(m <- recovery.model(models = "GAM"))
  expect_identical(nrow(m$failures), 0L)
  expect_identical(unname(m$predictions[["6"]][, "Full"]), (1:8) / 10)
})

test_that("mixed native fitting errors preserve surviving algorithms and failure identities", {
  data <- list(response = rep(c(0, 1), 15),
               predictors = data.frame(x = 1:30, y = sin(1:30), z = cos(1:30)), species = "failure")
  folds <- matrix(TRUE, 30, 1, dimnames = list(NULL, "calibration"))
  local_mocked_bindings(gam = function(...) stop("fitting failure"), .package = "mgcv")
  warnings <- capture_warnings(partial <- ecospat.ESM.Modeling(data, DataSplitTable = folds,
    models = c("GAM", "GLM"), weighting.score = "AUC", which.biva = 2L))
  expect_true(any(grepl("GAM pair 2, run calibration.*fitting failure", warnings)))
  expect_identical(partial$failures, data.frame(algorithm = rep("GAM", 2), pair.id = rep("2", 2),
    run = c("calibration", "Full"), stage = rep("fitting", 2), reason = rep("fitting failure", 2)))
  expect_true(all(is.na(partial$predictions$GAM.2)))
  expect_true(all(is.finite(partial$predictions$GLM.2)))
})
