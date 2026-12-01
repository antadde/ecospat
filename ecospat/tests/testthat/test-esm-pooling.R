pooling_example <- function(algorithms = "GLM", pairs = c("6", "2")) {
  ids <- letters[1:5]
  folds <- matrix(c(FALSE, FALSE, FALSE, TRUE, TRUE,
                    FALSE, TRUE, TRUE, FALSE, TRUE), 5, 2,
                  dimnames = list(ids, c("first", "second")))
  predictions <- cbind(first = c(.9, .4, .8, 1, 1),
                       second = c(.1, 1, 1, .2, 1), Full = 1)
  rownames(predictions) <- ids
  keys <- if (length(algorithms) == 1) pairs else
    unlist(lapply(algorithms, function(a) paste(a, pairs, sep = ".")))
  models <- list(backend = "native", models = algorithms, NbRunEval = 2L,
    calib.lines = cbind(folds, Full = TRUE),
    data = list(predictors = data.frame(x = 1:5, row.names = ids)),
    pairs = matrix(rep(c("x", "y"), length(pairs)), 2, dimnames = list(NULL, pairs)),
    predictions = setNames(rep(list(predictions), length(keys)), keys))
  fit <- data.frame(resp = c(1, 1, 0, 0, 1), row.names = ids)
  for (a in algorithms) {
    fit[[paste0("RUN1_", a, "_ESM")]] <- predictions[, 1] * 1000
    fit[[paste0("RUN2_", a, "_ESM")]] <- predictions[, 2] * 1000
    fit[[paste0("Full_", a, "_ESM")]] <- 1000
  }
  ensemble <- list(ESM.fit = fit,
    bivariate.evaluations = data.frame(RUN = c("first", "second", "Full")),
    weights.EF = data.frame(algorithm = algorithms, weight = seq_along(algorithms)))
  list(models = models, ensemble = ensemble)
}

test_that("pooling averages held-out predictions once per observation", {
  x <- pooling_example()
  ordinary <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC")
  pooled <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble,
                                         c("AUC", "SomersD", "MaxTSS", "MaxKappa"), TRUE)
  expect_named(ordinary, c("ESM.evaluations", "ESM.fit"))
  expect_equal(pooled$ESM.fit, ordinary$ESM.fit)
  expect_equal(unname(pooled$ESM.fit[, 2]), c(.5, .4, .8, .2))
  expect_identical(rownames(pooled$ESM.fit), letters[1:4])
  expect_equal(pooled$ESM.evaluations[1, "AUC"], .5)
  expect_equal(pooled$ESM.evaluations[1, "SomersD"], 0)
  expect_equal(pooled$ESM.evaluations[1, "MaxTSS"], .5)
  expect_equal(pooled$ESM.evaluations[1, "MaxKappa"], .5)
  # Run AUCs are 0.5 and 0; their average is not the pooled AUC.
  expect_false(isTRUE(all.equal(pooled$ESM.evaluations[1, "AUC"], .25)))
  expect_named(pooled$ESM.fit.bivariate.models, c("6", "2"))
  expect_equal(pooled$ESM.fit.bivariate.models[[1]], pooled$ESM.fit)
  expect_equal(pooled$ESM.evaluations.bivariate.models[[1]], pooled$ESM.evaluations)

  x$models$NbRunEval <- 1L
  x$models$calib.lines <- x$models$calib.lines[, c("first", "Full"), drop = FALSE]
  x$models$predictions <- lapply(x$models$predictions["6"], function(p) p[, c("first", "Full"), drop = FALSE])
  x$models$pairs <- x$models$pairs[, "6", drop = FALSE]
  x$ensemble$bivariate.evaluations <- data.frame(RUN = c("first", "Full"))
  one <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC", TRUE)
  expect_identical(dim(one$ESM.fit.bivariate.models[[1]]), c(3L, 2L))
  expect_equal(one$ESM.evaluations[1, 1], .5)
})

test_that("pooling matches algorithm, observation, pair and run identities", {
  x <- pooling_example(c("RF", "GLM", "GAM", "GBM"))
  for (i in seq_along(x$models$models)) {
    algorithm <- x$models$models[i]
    columns <- paste0(c("RUN1_", "RUN2_"), algorithm, "_ESM")
    x$ensemble$ESM.fit[, columns] <- x$ensemble$ESM.fit[, columns] + (i - 1) * 10
    for (pair in colnames(x$models$pairs)) {
      key <- paste(algorithm, pair, sep = ".")
      x$models$predictions[[key]] <- x$models$predictions[[key]] + (i - 1) / 100 + as.numeric(pair) / 1000
    }
  }
  reference <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC", TRUE)
  expect_equal(unname(reference$ESM.fit[, "Fit_ensemble"]), c(.52, .42, .82, .22))
  expect_equal(unname(reference$ESM.fit.bivariate.models$`6`[, "Fit_RF"]), c(.506, .406, .806, .206))
  expect_equal(unname(reference$ESM.fit.bivariate.models$`2`[, "Fit_GLM"]), c(.512, .412, .812, .212))
  x$models$calib.lines <- x$models$calib.lines[5:1, c(3, 2, 1)]
  x$models$predictions <- rev(lapply(x$models$predictions, function(p) p[5:1, c(2, 3, 1)]))
  x$ensemble$ESM.fit <- x$ensemble$ESM.fit[5:1, rev(seq_len(ncol(x$ensemble$ESM.fit)))]
  x$ensemble$ESM.fit <- x$ensemble$ESM.fit[, c("resp", setdiff(names(x$ensemble$ESM.fit), "resp"))]
  x$ensemble$weights.EF <- x$ensemble$weights.EF[4:1, ]
  expect_equal(ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC", TRUE), reference)
  expect_identical(colnames(reference$ESM.fit.bivariate.models[[1]]),
    c("resp", "Fit_RF", "resp", "Fit_GLM", "resp", "Fit_GAM", "resp", "Fit_GBM"))
  x$ensemble$ESM.fit <- x$ensemble$ESM.fit[, c("resp", "RUN1_GAM_ESM", "RUN2_GAM_ESM", "Full_GAM_ESM")]
  x$ensemble$weights.EF <- NULL
  selected <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC", TRUE)
  expect_identical(rownames(selected$ESM.evaluations), "GAM")
  expect_named(selected$ESM.fit.bivariate.models, c("6", "2"))
  x$models$predictions$GAM.6 <- x$models$predictions$GAM.6[c(1, 1, 3:5), ]
  expect_error(ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC", TRUE), "observation.*identities")
})

test_that("missing predictions reduce coverage without losing algorithm identities", {
  x <- pooling_example(c("GLM", "RF"))
  x$ensemble$ESM.fit[, c("RUN1_RF_ESM", "RUN2_RF_ESM")] <- NA_real_
  x$models$predictions$RF.6[,] <- NA_real_
  warnings <- capture_warnings(pooled <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC", TRUE))
  expect_true(any(grepl("RF.*coverage", warnings)))
  expect_true(any(grepl("RF.*undefined auc", warnings)))
  expect_true(is.na(pooled$ESM.evaluations["RF", "AUC"]))
  expect_true(all(is.na(pooled$ESM.fit[, "Fit_RF"])))
  expect_equal(pooled$ESM.fit[, "Fit_ensemble"], pooled$ESM.fit[, "Fit_GLM"])
  expect_true(all(is.na(pooled$ESM.fit.bivariate.models$`6`[, "Fit_RF"])))
  x$ensemble$ESM.fit[, c("RUN1_GLM_ESM", "RUN2_GLM_ESM")] <- NA_real_
  expect_error(suppressWarnings(ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC")), "No usable held-out")
  x$models$calib.lines[,] <- TRUE
  expect_error(ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC"), "no observations were held out")
})

test_that("pooling validates metrics and handles undefined evaluations separately", {
  x <- pooling_example()
  expect_error(ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, c("AUC", "bad")), "Unsupported metrics")
  x$ensemble$ESM.fit$resp <- 1
  warnings <- capture_warnings(result <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble,
    c("AUC", "SomersD", "MaxTSS", "MaxKappa")))
  expect_length(warnings, 4)
  expect_true(all(is.na(result$ESM.evaluations)))
  expect_equal(unname(result$ESM.fit[, 2]), c(.5, .4, .8, .2))

  # A larger prediction gradient gives Boyce enough distinct suitability values.
  ids <- as.character(1:40)
  x$models$data$predictors <- data.frame(x = 1:40, row.names = ids)
  x$models$calib.lines <- matrix(FALSE, 40, 1, dimnames = list(ids, "run"))
  x$models$NbRunEval <- 1L
  x$ensemble$ESM.fit <- data.frame(resp = rep(0:1, each = 20), RUN1_GLM_ESM = seq(10, 990, length.out = 40))
  rownames(x$ensemble$ESM.fit) <- ids
  x$ensemble$bivariate.evaluations <- data.frame(RUN = "run")
  result <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble)
  expected <- .ecospat.evaluationScores(cbind(resp = rep(0:1, each = 20), prediction = seq(.01, .99, length.out = 40)),
    c("auc", "somersd", "boyce", "maxtss", "maxkappa"))
  expect_equal(unname(result$ESM.evaluations), unname(expected))
  x$ensemble$ESM.fit$RUN1_GLM_ESM <- 500
  warnings <- capture_warnings(constant <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble))
  expect_true(any(grepl("undefined boyce", warnings)))
  expect_true(is.na(constant$ESM.evaluations[1, "Boyce"]))
  expect_equal(constant$ESM.evaluations[1, "AUC"], .5)
})

test_that("individual pooling preserves rounding and tolerates unavailable pairs", {
  x <- pooling_example()
  x$models$predictions$`6`[, "first"] <- x$models$predictions$`6`[, "first"] + .0004
  x$models$predictions$`2` <- NULL
  warnings <- capture_warnings(result <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC", TRUE))
  expect_true(any(grepl("GLM pair 2.*coverage", warnings)))
  expect_equal(unname(result$ESM.fit.bivariate.models$`6`[, 2]), c(.5, .4, .8, .2))
  expect_true(all(is.na(result$ESM.fit.bivariate.models$`2`[, 2])))
  x$models$predictions <- list()
  expect_error(suppressWarnings(ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC", TRUE)),
    "No usable held-out predictions for individual models")

  x <- pooling_example(c("GLM", "RF"))
  x$ensemble$ESM.fit <- x$ensemble$ESM.fit[, !grepl("RF", names(x$ensemble$ESM.fit))]
  warnings <- capture_warnings(result <- ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC"))
  expect_true(any(grepl("RF.*coverage", warnings)))
  expect_identical(rownames(result$ESM.evaluations), c("GLM", "RF", "ensemble"))
  expect_equal(result$ESM.fit[, "Fit_GLM"], result$ESM.fit[, "Fit_ensemble"])
  x$ensemble$weights.EF$weight <- 0
  expect_error(suppressWarnings(ecospat.ESM.EnsembleEvaluation(x$models, x$ensemble, "AUC")),
    "positive finite ensemble weights")
})

test_that("pooling respects ensemble selection when unused predictions remain", {
  x <- pooling_example(c("GLM", "RF"))
  x$models$predictions <- lapply(x$models$predictions, function(p) {
    p[c("d", "e"), "first"] <- c(.3, .7)
    p[c("b", "c", "e"), "second"] <- c(.7, .3, .6)
    p
  })
  # Ensemble construction requires the fitted slots as well as stored predictions.
  x$models$mymodels <- setNames(lapply(names(x$models$predictions), function(key)
    setNames(lapply(colnames(x$models$calib.lines), function(run)
      structure(list(converged = TRUE), class = if (startsWith(key, "GLM")) "glm" else "randomForest")),
      colnames(x$models$calib.lines))), names(x$models$predictions))
  x$models$data$response <- x$ensemble$ESM.fit$resp
  x$models$data$species <- "pooling"
  x$models$wd <- tempfile("ecospat-pooling-selection-")
  dir.create(x$models$wd)
  on.exit(unlink(x$models$wd, recursive = TRUE), add = TRUE)
  warnings <- capture_warnings(selected <- ecospat.ESM.EnsembleModeling(
    x$models, "AUC", threshold = 0, models = "GLM", pooled.evaluation = FALSE))
  expect_true(all(warnings == "the standard deviation is zero"))
  expect_null(selected$weights.EF)
  expect_identical(unique(selected$ESM.evaluations$technique), "GLM")
  expect_false(any(grepl("RF", names(selected$ESM.fit))))
  expect_true(all(c("RF.6", "RF.2") %in% names(x$models$predictions)))
  reference <- ecospat.ESM.EnsembleEvaluation(x$models, selected, "AUC", TRUE)

  selected$ESM.fit$RUN1_RF_ESM <- 1000
  selected$ESM.fit$RUN2_RF_ESM <- 0
  selected$ESM.fit$Full_RF_ESM <- 1000
  ordinary <- ecospat.ESM.EnsembleEvaluation(x$models, selected, "AUC")
  individual <- ecospat.ESM.EnsembleEvaluation(x$models, selected, "AUC", TRUE)
  expect_equal(ordinary, reference[c("ESM.evaluations", "ESM.fit")])
  expect_equal(individual, reference)
  expect_identical(rownames(individual$ESM.evaluations), "GLM")
  expect_identical(colnames(individual$ESM.fit), c("resp", "Fit_GLM"))
  expect_named(individual$ESM.fit.bivariate.models, c("6", "2"))
  selected$ESM.fit[1, c("RUN1_GLM_ESM", "RUN2_GLM_ESM")] <- NA_real_
  warnings <- capture_warnings(missing <- ecospat.ESM.EnsembleEvaluation(x$models, selected, "AUC", TRUE))
  expect_true(any(grepl("GLM.*coverage", warnings)))
  expect_identical(colnames(missing$ESM.fit), c("resp", "Fit_GLM"))
  expect_true(is.na(missing$ESM.fit["a", "Fit_GLM"]))
  expect_equal(missing$ESM.fit.bivariate.models, reference$ESM.fit.bivariate.models)
})

test_that("retired pooling inputs are rejected before evaluation or side effects", {
  x <- pooling_example()
  if (!methods::isClass("ecospatRetiredPooling"))
    methods::setClass("ecospatRetiredPooling", slots = c(value = "character"))
  retired <- methods::new("ecospatRetiredPooling", value = "legacy")
  legacy <- x$models
  legacy$backend <- NULL
  folder <- tempfile("ecospat-rejected-pooling-")
  dir.create(folder)
  original <- getwd()
  on.exit({setwd(original); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  set.seed(1754)
  seed <- .Random.seed
  unchanged <- x
  for (bad in list(retired, legacy, NULL, "legacy")) {
    expect_error(ecospat.ESM.EnsembleEvaluation(bad, stop("ensemble forced"),
      metrics = stop("metrics forced"), EachSmallModels = stop("flag forced")),
      "requires native modeling and ensemble output lists")
    expect_identical(.Random.seed, seed)
    expect_identical(list.files(all.files = TRUE, no.. = TRUE), character())
    expect_identical(normalizePath(getwd(), winslash = "/", mustWork = TRUE),
                     normalizePath(folder, winslash = "/", mustWork = TRUE))
  }
  expect_error(ecospat.ESM.EnsembleEvaluation(x$models, retired), "legacy S4/biomod2")
  expect_identical(x, unchanged)
  expect_identical(.Random.seed, seed)
  expect_identical(names(formals(ecospat.ESM.EnsembleEvaluation)),
    c("ESM.modeling.output", "ESM.EnsembleModeling.output", "metrics", "EachSmallModels"))
})

test_that("generic pooling remains independent of native ESM object validation", {
  # Two held-out values for site a average to .5. Four retained sites give
  # two correctly ranked presence/absence pairs out of four, hence AUC = .5.
  calib <- matrix(c(FALSE, FALSE, FALSE, TRUE, TRUE,
                    FALSE, TRUE, TRUE, FALSE, TRUE), 5, 2)
  fit <- matrix(c(.9, .4, .8, 1, 1, .1, 1, 1, .2, 1), 5, 2)
  set.seed(1755)
  seed <- .Random.seed
  result <- ecospat.poolingEvaluation(list(fit), calib, c(1, 1, 0, 0, 1),
                                     AlgoName = "plain", metrics = c("AUC", "SomersD"))
  expect_named(result, c("evaluations", "fit"))
  expect_equal(unname(result$fit), cbind(c(1, 1, 0, 0), c(.5, .4, .8, .2)))
  expect_identical(colnames(result$fit), c("resp", "Fit_plain"))
  expect_equal(unname(result$evaluations), matrix(c(.5, 0), 1))
  expect_identical(rownames(result$evaluations), "plain")
  expect_identical(.Random.seed, seed)
})
