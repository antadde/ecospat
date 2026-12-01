mixed_contribution_models <- function(folder) {
  response <- rep(c(0, 0, 1, 1), 2)
  predictors <- data.frame(a = seq(-1, 1, length.out = 8), b = 8:1, c = 1:8, d = rep(1:4, 2))
  pairs <- combn(names(predictors), 2)
  colnames(pairs) <- as.character(1:6)
  keys <- as.vector(t(outer(c("GLM", "RF"), 1:6, paste, sep = ".")))
  predictions <- setNames(lapply(keys, function(key) {
    p <- if (key == "GLM.1") rep(.5, 8) else rep(c(.1, .2, .7, .9), 2)
    matrix(p, 8, 2, dimnames = list(rownames(predictors), c("RUN1", "Full")))
  }), keys)
  fits <- setNames(lapply(keys, function(key) setNames(lapply(c("RUN1", "Full"), function(run)
    structure(list(key = key, converged = TRUE),
      class = if (startsWith(key, "GLM")) "glm" else "randomForest")), c("RUN1", "Full"))), keys)
  list(backend = "native", models = c("GLM", "RF"), modeling.id = "zeros",
    data = list(response = response, predictors = predictors, species = "zeros"),
    pairs = pairs, which.biva = 1:6, NbRunEval = 1,
    calib.lines = cbind(RUN1 = rep(c(TRUE, FALSE), each = 4), Full = TRUE),
    predictions = predictions, mymodels = fits, weighting.score = "AUC", wd = folder)
}

test_that("native mixed outputs retain historical evaluated zero counts", {
  folder <- tempfile("ecospat-mixed-contributions-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  models <- mixed_contribution_models(folder)
  warnings <- capture_warnings(ensemble <- ecospat.ESM.EnsembleModeling(models, threshold = .5, pooled.evaluation = FALSE))
  expect_true(any(grepl("excluded by the AUC threshold: 1", warnings)))
  expect_true(all(grepl("excluded by the AUC threshold|standard deviation is zero", warnings)))
  expected.weights <- setNames(c(0, rep(1, 11)),
    c(paste0("GLM.ESM.BIOMOD.", 1:6), paste0("RF.ESM.BIOMOD.", 1:6)))
  expect_identical(ensemble$weights, expected.weights)
  expect_equal(subset(ensemble$bivariate.evaluations, algorithm == "GLM" & pair.id == 1 & RUN == "RUN1")$validation, .5)
  expect_equal(ensemble$weights.EF$x, c(1, 1))
  # ab has zero weight: containing-a mean = (0+1+1)/3, excluding-a mean = 1.
  expected <- data.frame(GLM = c(2/3, 2/3, 1.5, 1.5), RF = rep(1, 4),
    EF = c(5/6, 5/6, 1.25, 1.25), row.names = c("a", "b", "c", "d"))
  expect_equal(ecospat.ESM.VarContrib(models, ensemble), expected)
  positive.only <- ensemble
  positive.only$weights <- ensemble$weights[ensemble$weights > 0]
  expect_warning(before <- ecospat.ESM.VarContrib(models, positive.only), "Undefined contributions for GLM")
  expect_true(all(is.na(before$GLM)))
  expect_equal(before$EF, rep(1, 4))
  expect_equal(ensemble$weights[ensemble$weights > 0], positive.only$weights)
  # Known excluded members must not affect any ensemble predictions or scores.
  expected.prediction <- rep(c(100, 200, 700, 900), 2)
  expect_true(all(vapply(ensemble$ESM.fit[, -1], function(x) identical(x, expected.prediction), logical(1))))
  expect_true(all(ensemble$ESM.evaluations$AUC == 1))
  expect_true(all(ensemble$ESM.evaluations$TSS == 1))

  single <- suppressWarnings(ecospat.ESM.EnsembleModeling(models, threshold = .5, models = "GLM"))
  expect_identical(single$weights, expected.weights[2:6])
  expect_equal(ecospat.ESM.VarContrib(models, single), data.frame(GLM = rep(1, 4), row.names = names(models$data$predictors)))
  expect_identical(single$ESM.fit, ensemble$ESM.fit[, names(single$ESM.fit)])
  expect_equal(single$ESM.evaluations, subset(ensemble$ESM.evaluations, technique == "GLM"), ignore_attr = TRUE)

  reordered <- models
  reordered$models <- c("RF", "GLM")
  reordered$pairs <- reordered$pairs[, c("6", "2", "5", "1", "4", "3")]
  reordered$data$predictors <- reordered$data$predictors[c("d", "b", "a", "c")]
  reordered$predictions <- rev(reordered$predictions)
  reverse <- suppressWarnings(ecospat.ESM.EnsembleModeling(reordered, threshold = .5))
  expect_equal(reverse$weights[names(ensemble$weights)], ensemble$weights)
  expect_identical(reverse$ESM.fit[, names(ensemble$ESM.fit)], ensemble$ESM.fit)
  expect_equal(reverse$weights.EF[match(ensemble$weights.EF[, 1], reverse$weights.EF[, 1]), ],
    ensemble$weights.EF, ignore_attr = TRUE)
  reverse$weights <- rev(reverse$weights)
  reverse$weights.EF <- data.frame(Group.1 = c("RF", "GLM"), x = c(3, 1))
  expected$EF <- c(11/12, 11/12, 1.125, 1.125)
  expect_equal(ecospat.ESM.VarContrib(reordered, reverse), expected[c("d", "b", "a", "c"), c("RF", "GLM", "EF")])

  models$predictions$GLM.1 <- models$predictions$GLM.2
  complete <- ecospat.ESM.EnsembleModeling(models, threshold = .5, pooled.evaluation = FALSE)
  expect_equal(unname(complete$weights), rep(1, 12))
  expect_true(all(ecospat.ESM.VarContrib(models, complete) == 1))
  expect_identical(complete$ESM.fit, ensemble$ESM.fit)
  expect_identical(complete$ESM.evaluations, ensemble$ESM.evaluations)
  expect_identical(complete$weights.EF, ensemble$weights.EF)
})

test_that("known evaluated exclusions stay distinct from undefined and unrequested members", {
  folder <- tempfile("ecospat-mixed-states-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  models <- mixed_contribution_models(folder)
  zero <- suppressWarnings(ecospat.ESM.EnsembleModeling(models, "SomersD"))
  expect_equal(subset(zero$bivariate.evaluations, algorithm == "GLM" & pair.id == 1 & RUN == "RUN1")$validation, 0)
  expect_identical(zero$weights[["GLM.ESM.BIOMOD.1"]], 0)
  undefined <- suppressWarnings(ecospat.ESM.EnsembleModeling(models, "Boyce"))
  expect_true(all(is.na(subset(undefined$bivariate.evaluations, algorithm == "GLM" & pair.id == 1)$validation)))
  expect_false("GLM.ESM.BIOMOD.1" %in% names(undefined$weights))
  expect_warning(contributions <- ecospat.ESM.VarContrib(models, undefined), "Undefined contributions for GLM")
  expect_true(all(is.na(contributions$GLM)))
  expect_true(all(is.finite(contributions$RF)))
  expect_equal(contributions$EF, contributions$RF)
  missing <- models
  missing$predictions$GLM.1 <- NULL
  warnings <- capture_warnings(recovered <- ecospat.ESM.EnsembleModeling(missing, "AUC"))
  expect_true(any(grepl("unavailable Full", warnings)))
  expect_false("GLM.ESM.BIOMOD.1" %in% names(recovered$weights))
  expect_true(all(recovered$weights[grepl("^GLM", names(recovered$weights))] > 0))

  models$pairs <- models$pairs[, c("6", "2", "4")]
  models$which.biva <- c(6, 2, 4)
  models$predictions$GLM.6 <- models$predictions$GLM.1
  subset <- suppressWarnings(ecospat.ESM.EnsembleModeling(models, "AUC"))
  expect_named(subset$weights, c(paste0("GLM.ESM.BIOMOD.", c(6, 2, 4)), paste0("RF.ESM.BIOMOD.", c(6, 2, 4))))
  expect_identical(subset$weights[["GLM.ESM.BIOMOD.6"]], 0)
  warnings <- capture_warnings(incomplete <- ecospat.ESM.VarContrib(models, subset))
  expect_length(warnings, 2)
  expect_true(all(is.na(incomplete)))

  models <- mixed_contribution_models(folder)
  models$data$predictors$d <- NULL
  models$pairs <- combn(names(models$data$predictors), 2)
  colnames(models$pairs) <- as.character(1:3)
  models$predictions$GLM.1 <- models$predictions$GLM.2
  models$predictions$GLM.3[,] <- .5
  denominator <- suppressWarnings(ecospat.ESM.EnsembleModeling(models, "AUC"))
  expect_warning(result <- ecospat.ESM.VarContrib(models, denominator), "Undefined contributions for GLM: a")
  expect_true(is.na(result$GLM[1]))
  expect_equal(result$GLM[-1], c(.5, .5))
  expect_equal(result$EF, c(1, .75, .75))
})

test_that("zero storage leaves projection, response and pooling aggregation unchanged", {
  folder <- tempfile("ecospat-mixed-downstream-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  models <- mixed_contribution_models(folder)
  ensemble <- suppressWarnings(ecospat.ESM.EnsembleModeling(models))
  previous <- ensemble
  previous$weights <- ensemble$weights[ensemble$weights > 0]
  calls <- character()
  testthat::local_mocked_bindings(predict = function(object, newdata, type, ...) {
    calls <<- c(calls, object$key)
    p <- if (object$key == "GLM.1") rep(.5, nrow(newdata)) else stats::plogis(newdata[[1]])
    if (type == "prob") cbind("0" = 1 - p, "1" = p) else p
  }, .package = "stats")
  tabular <- ecospat.ESM.Projection(models, models$data$predictors, "zeros-table")
  expect_identical(ecospat.ESM.EnsembleProjection(tabular, ensemble),
    ecospat.ESM.EnsembleProjection(tabular, previous))
  grid <- terra::rast(nrows = 2, ncols = 4, nlyrs = 4)
  terra::values(grid) <- as.matrix(models$data$predictors)
  names(grid) <- names(models$data$predictors)
  spatial <- ecospat.ESM.Projection(models, grid, "zeros-raster")
  expect_equal(terra::values(ecospat.ESM.EnsembleProjection(spatial, ensemble)),
    terra::values(ecospat.ESM.EnsembleProjection(spatial, previous)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  calls <- character()
  curves <- ecospat.ESM.responsePlot(ensemble, models)
  eligible <- calls
  calls <- character()
  expect_identical(ecospat.ESM.responsePlot(previous, models), curves)
  expect_identical(calls, eligible)
  expect_false("GLM.1" %in% eligible)
  warnings <- capture_warnings(pooled <- ecospat.ESM.EnsembleEvaluation(models, ensemble, metrics = "AUC", EachSmallModels = TRUE))
  previous.warnings <- capture_warnings(previous.pooled <- ecospat.ESM.EnsembleEvaluation(models, previous, metrics = "AUC", EachSmallModels = TRUE))
  expect_true(all(grepl("standard deviation is zero", warnings)))
  expect_identical(warnings, previous.warnings)
  expect_identical(pooled, previous.pooled)
})
