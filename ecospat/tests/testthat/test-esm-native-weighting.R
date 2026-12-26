# Deterministic score fixtures still include the fitted-model slots required for deployment.
weighting.fits <- function(models) {
  models$mymodels <- setNames(lapply(names(models$predictions), function(key) {
    algorithm <- if (length(models$models) == 1L) models$models else sub("\\..*", "", key)
    setNames(lapply(seq_len(ncol(models$calib.lines)), function(i)
      structure(list(converged = TRUE), class = switch(algorithm,
        GLM = "glm", GAM = "gam", RF = "randomForest", GBM = "gbm"))), colnames(models$calib.lines))
  }), names(models$predictions))
  models
}

test_that("native metric weighting preserves single-algorithm and ordering identities", {
  data("ecospat_test_niche_inv", package = "ecospat")
  absences <- which(ecospat_test_niche_inv$species_occ == 0)
  rows <- sort(c(absences[round(seq(1, length(absences), length.out = 600))],
                 which(ecospat_test_niche_inv$species_occ == 1)))
  example <- ecospat_test_niche_inv[rows, ]
  input <- list(response = example$species_occ,
                predictors = example[c("aetpet", "gdd", "p", "pet")], species = "weighting")
  folds <- matrix(TRUE, nrow(example), 2)
  folds[which(input$response == 0)[seq(3, 600, 3)], 1] <- FALSE
  folds[which(input$response == 1)[seq(2, 52, 2)], 1] <- FALSE
  folds[which(input$response == 0)[seq(4, 600, 4)], 2] <- FALSE
  folds[which(input$response == 1)[seq(3, 52, 3)], 2] <- FALSE
  folder <- tempfile("ecospat-weighting-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  algorithms <- c("GLM", "GAM", "RF", "GBM")
  set.seed(4827)
  native.models <- ecospat.ESM.Modeling(input, DataSplitTable = folds,
    models = algorithms, which.biva = c(6, 2, 4), weighting.score = "AUC",
    outdir = file.path(folder, "native"))
  for (metric in c("TSS", "Kappa", "Boyce", "SomersD")) {
    native <- ecospat.ESM.EnsembleModeling(native.models,metric, pooled.evaluation = FALSE)
    for (algorithm in algorithms) {
      single <- ecospat.ESM.EnsembleModeling(native.models, metric, models = algorithm, pooled.evaluation = FALSE)
      columns <- names(single$ESM.fit)
      expect_equal(single$ESM.fit, native$ESM.fit[, columns], info = paste(metric, algorithm))
    }
    reordered <- native.models
    reordered$pairs <- reordered$pairs[, c(3, 1, 2), drop = FALSE]
    reversed <- ecospat.ESM.EnsembleModeling(reordered, metric, models = rev(algorithms), pooled.evaluation = FALSE)
    expect_equal(reversed$weights[names(native$weights)], native$weights, info = metric)
    expect_equal(reversed$ESM.fit[, names(native$ESM.fit)], native$ESM.fit, info = metric)
    cutoff <- min(native$weights[native$weights > 0])
    filtered <- suppressWarnings(ecospat.ESM.EnsembleModeling(native.models, metric,
      threshold = cutoff, models = names(which.max(tapply(native$weights,
        sub("\\..*", "", names(native$weights)), max)))))
    expect_true(all(filtered$weights > cutoff), info = metric)
  }
})

test_that("undefined and nonpositive member scores cannot create empty ensembles", {
  folder <- tempfile("ecospat-weighting-scores-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  response <- rep(c(0, 1), 20)
  predictions <- matrix(rep(seq(0.1, 0.9, length.out = 20), each = 2), 40, 3)
  predictions[response == 1, ] <- predictions[response == 1, ] + 0.05
  folds <- cbind(first = rep(c(TRUE, TRUE, FALSE, FALSE), 10),
                 second = rep(c(FALSE, FALSE, TRUE, TRUE), 10), Full = TRUE)
  models <- list(backend = "native", models = "GLM", data = list(response = response, species = "scores"),
    calib.lines = folds, NbRunEval = 2, pairs = matrix(c("x", "y", "x", "z"), 2,
    dimnames = list(NULL, c("2", "6"))), predictions = list("2" = predictions, "6" = predictions), wd = folder)
  models <- weighting.fits(models)
  single.class <- models
  single.class$calib.lines[response == 1, 1] <- TRUE
  for (metric in c("TSS", "Kappa", "Boyce", "SomersD")) {
    expect_match(capture_warnings(available <- ecospat.ESM.EnsembleModeling(single.class, metric)),
                 "undefined", ignore.case = TRUE)
    expect_equal(unique(available$ESM.evaluations$RUN), c("RUN1", "RUN2"))
    expect_true(all(is.na(available$ESM.evaluations$AUC[available$ESM.evaluations$RUN == "RUN1"])))
  }
  models$predictions[["2"]][, 1] <- 0.5
  expect_warning(partial <- ecospat.ESM.EnsembleModeling(models, "Boyce"), "undefined Boyce.*first")
  expect_equal(unname(partial$weights[1]), partial$bivariate.evaluations$validation[2])
  models$predictions[["2"]][, ] <- 0.5
  expect_match(capture_warnings(excluded <- ecospat.ESM.EnsembleModeling(models, "Boyce")),
               "undefined Boyce|excluded by the Boyce threshold")
  expect_named(excluded$weights, "GLM.ESM.BIOMOD.6")
  mixed <- models
  mixed$models <- c("GLM", "RF")
  mixed$predictions <- setNames(rep(models$predictions, 2), c("GLM.2", "GLM.6", "RF.2", "RF.6"))
  mixed <- weighting.fits(mixed)
  mixed$predictions[c("RF.2", "RF.6")] <- lapply(models$predictions, function(x) x * 0 + 0.5)
  expect_error(suppressWarnings(ecospat.ESM.EnsembleModeling(mixed, "SomersD", threshold = -1)),
               "No bivariate RFs")
  for (metric in c("TSS", "Kappa", "Boyce", "SomersD")) {
    expect_error(suppressWarnings(ecospat.ESM.EnsembleModeling(models, metric, threshold = 1)),
                 "No bivariate GLMs", info = metric)
    constant <- models
    constant$predictions <- lapply(models$predictions, function(x) x * 0 + 0.5)
    expect_error(suppressWarnings(ecospat.ESM.EnsembleModeling(constant, metric, threshold = -1)),
                 "No bivariate GLMs", info = metric)
  }
})


test_that("final algorithm weights must also clear the threshold", {
  folder <- tempfile("ecospat-algorithm-weights-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  response <- rep(c(0, 1), 20)
  set.seed(16)
  predictions <- matrix(runif(120) + response * 0.25, 40, 3) / 1.25
  models <- list(backend = "native", models = c("GLM", "RF"),
    data = list(response = response, species = "scores"), NbRunEval = 2,
    calib.lines = cbind(first = rep(c(TRUE, TRUE, FALSE, FALSE), 10),
      second = rep(c(FALSE, FALSE, TRUE, TRUE), 10), Full = TRUE),
    pairs = matrix(c("x", "y"), 2, dimnames = list(NULL, "2")),
    predictions = list(GLM.2 = predictions, RF.2 = predictions), wd = folder)
  models <- weighting.fits(models)
  ensemble <- ecospat.ESM.EnsembleModeling(models, "Kappa")
  # Ensemble Kappa uses the TSS-optimal cutoff rather than the Kappa-optimal cutoff.
  expect_equal(unname(ensemble$weights), c(0.25, 0.25))
  expect_equal(ensemble$weights.EF$x, c(0.2, 0.2))
  expect_warning(expect_error(ecospat.ESM.EnsembleModeling(models, "Kappa", threshold = 0.225),
    "No valid ensemble"), "Algorithm weights excluded")
  models$predictions <- lapply(models$predictions, function(x) x * 0 + 1 - response)
  expect_error(ecospat.ESM.EnsembleModeling(models, "SomersD", threshold = -2), "No bivariate GLMs")
})

test_that("near-zero member scores retain legacy threshold selection", {
  folder <- tempfile("ecospat-small-predictions-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  response <- rep(c(0, 1), 8)
  rows <- rep(c(TRUE, FALSE), each = 8)
  good <- matrix(0.2 + 0.6 * response, 16, 2)
  models <- list(backend = "native", models = "GLM", NbRunEval = 1,
    data = list(response = response, species = "small"),
    calib.lines = cbind(first = rows, Full = TRUE),
    pairs = matrix(c("x", "y", "x", "z"), 2, dimnames = list(NULL, c("2", "6"))),
    predictions = list("2" = good, "6" = good), wd = folder)
  models <- weighting.fits(models)
  # Recorded historical grids, independently scored using full confusion tables.
  # Case 4 probes the median tied optimum at 505, including equality there.
  calibration.values <- list(rep(0, 8), rep(1, 8), response[rows], 1000 * response[rows])
  grids <- list(c(0, 0), c(0, 1), round((0:99) / 99, 3), round((0:99) * 1000 / 99))
  cutoffs <- c(0, .5, .505, 505)
  confusion <- function(obs, pred, threshold) {
    table(observed = factor(obs, levels = 0:1),
          predicted = factor(as.integer(pred >= threshold), levels = 0:1))
  }
  statistic <- function(counts, metric) {
    tn <- counts[1, 1]; fp <- counts[1, 2]
    fn <- counts[2, 1]; tp <- counts[2, 2]
    if (metric == "TSS") return(tp / (tp + fn) + tn / (tn + fp) - 1)
    n <- sum(counts)
    chance <- sum(rowSums(counts) * colSums(counts)) / n^2
    ((tp + tn) / n - chance) / (1 - chance)
  }
  for (case in seq_along(calibration.values)) {
    validation <- if (case == 4L) ifelse(response[!rows] == 1, 505, 504) else response[!rows]
    prediction <- c(calibration.values[[case]], validation)
    models$predictions[["2"]] <- matrix(prediction / 1000, 16, 2)
    for (metric in c("TSS", "Kappa")) {
      grid.scores <- vapply(grids[[case]], function(t)
        statistic(confusion(response[rows], prediction[rows], t), metric), numeric(1))
      cutoff <- median(grids[[case]][grid.scores == max(grid.scores)])
      expect_equal(cutoff, cutoffs[case])
      expect_equal(max(grid.scores), c(0, 0, 1, 1)[case])
      counts <- confusion(response[!rows], validation, cutoff)
      expected.counts <- if (case == 1L) matrix(c(0L, 0L, 4L, 4L), 2) else diag(4L, 2)
      expect_equal(unname(counts), expected.counts, ignore_attr = TRUE)
      expected <- c(max(grid.scores), statistic(counts, metric))
      expect_equal(expected, c(c(0, 0, 1, 1)[case], c(0, 1, 1, 1)[case]))
      native <- suppressWarnings(ecospat.ESM.EnsembleModeling(models, metric))
      expect_equal(unname(unlist(native$bivariate.evaluations[1, c("calibration", "validation")])),
                   round(expected, 3))
      if (requireNamespace("biomod2", quietly = TRUE)) {
        # Optional original direct oracle, with its effective package version recorded.
        reference.metric <- if (metric == "Kappa") "KAPPA" else metric
        calibration.score <- suppressMessages(biomod2::bm_FindOptimStat(reference.metric,
          obs = response[rows], fit = prediction[rows]))
        validation.score <- biomod2::bm_FindOptimStat(reference.metric, obs = response[!rows],
          fit = prediction[!rows], threshold = calibration.score$cutoff)
        expect_equal(calibration.score$cutoff, cutoff)
        expect_equal(unname(unlist(native$bivariate.evaluations[1, c("calibration", "validation")])),
          round(c(calibration.score$best.stat, validation.score$best.stat), 3))
      }
    }
  }
})

test_that("undefined algorithm scores retain their identities", {
  folder <- tempfile("ecospat-undefined-algorithm-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  response <- rep(c(0, 1), 12)
  rows <- rep(c(TRUE, FALSE), each = 12)
  # Each member has Boyce .205. Their mean has the same suitability
  # distribution at presences and in the background: P/E is identically 1.
  members <- matrix(c(500, 200, 200, 200, 300, 900, 600, 900, 800, 900, 700, 500,
                      100, 400, 400, 400, 700, 100, 400, 100, 600, 500, 700, 900), 12, 2) / 1000
  good <- matrix(rep(seq(100, 210, 10) + 600 * response[1:12], 2) / 1000, 24, 2)
  models <- list(backend = "native", models = c("RF", "GLM"), NbRunEval = 1,
    data = list(response = response, species = "undefined"),
    calib.lines = cbind(first = rows, Full = TRUE),
    pairs = matrix(c("x", "y", "x", "z"), 2, dimnames = list(NULL, c("2", "6"))),
    predictions = list(RF.2 = matrix(rep(members[, 1], 2), 24, 2),
      RF.6 = matrix(rep(members[, 2], 2), 24, 2), GLM.2 = good, GLM.6 = good), wd = folder)
  models <- weighting.fits(models)
  average <- rowMeans(round(members * 1000)) / 1000
  expect_equal(average, rep(c(.3, .5, .7), each = 4))
  expect_equal(as.numeric(table(average[response[1:12] == 1])) / 6,
    as.numeric(table(average)) / 12)
  score <- ecospat::ecospat.boyce(average,
    average[response[1:12] == 1], PEplot = FALSE)
  expect_equal(unique(score$F.ratio), 1)
  expect_true(is.na(score$cor))
  for (algorithms in list(c("RF", "GLM"), c("GLM", "RF"))) {
    warnings <- capture_warnings(ensemble <- ecospat.ESM.EnsembleModeling(models, "Boyce", models = algorithms))
    expect_identical(warnings, c(
      "Undefined Boyce algorithm evaluation scores omitted",
      "Algorithm weights excluded by the Boyce threshold or undefined scores: RF",
      "RF: undefined boyce pooled evaluation"))
    expect_true(any(grepl("undefined scores: RF", warnings)))
    expect_equal(ensemble$weights.EF$Group.1, algorithms)
    expect_equal(ensemble$weights.EF$x[algorithms == "RF"], 0)
    expect_gt(ensemble$weights.EF$x[algorithms == "GLM"], 0)
    expect_equal(ensemble$weights[grepl("^RF", names(ensemble$weights))],
      c(RF.ESM.BIOMOD.2 = .205, RF.ESM.BIOMOD.6 = .205))
    expect_true(all(is.na(ensemble$ESM.evaluations$Boyce[ensemble$ESM.evaluations$technique == "RF"])))
    expect_equal(ensemble$ESM.fit$RUN1_EF_ESM, ensemble$ESM.fit$RUN1_GLM_ESM)
    expect_true(all(is.finite(ensemble$ESM.fit$RUN1_EF_ESM)))
  }
})


test_that("the restored RF mean has finite Boyce and participates in the ensemble", {
  folder <- tempfile("ecospat-defined-algorithm-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  response <- rep(c(0, 1), 12)
  rows <- rep(c(TRUE, FALSE), each = 12)
  # P14B restored the high-suitability window: the RF mean has P/E levels
  # 0, 1, 2 and independently established Boyce 1. Members retain Boyce .8.
  members <- matrix(c(100, 900, 100, 900, 700, 700, 700, 500, 500, 900, 500, 500,
                      100, 100, 500, 500, 300, 700, 100, 900, 300, 500, 500, 500), 12, 2) / 1000
  good <- matrix(rep(seq(100, 210, 10) + 600 * response[1:12], 2) / 1000, 24, 2)
  models <- list(backend = "native", models = c("RF", "GLM"), NbRunEval = 1,
    data = list(response = response, species = "defined"),
    calib.lines = cbind(first = rows, Full = TRUE),
    pairs = matrix(c("x", "y", "x", "z"), 2, dimnames = list(NULL, c("2", "6"))),
    predictions = list(RF.2 = matrix(rep(members[, 1], 2), 24, 2),
      RF.6 = matrix(rep(members[, 2], 2), 24, 2), GLM.2 = good, GLM.6 = good), wd = folder)
  models <- weighting.fits(models)
  average <- rowMeans(round(members * 1000)) / 1000
  score <- ecospat::ecospat.boyce(average,
    average[response[1:12] == 1], PEplot = FALSE)
  expect_equal(unique(score$F.ratio), c(0, 1, 2))
  expect_equal(score$cor, 1)
  expected.rf <- rep(c(100, 500, 300, 700, 500, 700,
    400, 700, 400, 700, 500, 500), 2)
  expected.ensemble <- round((expected.rf + good[, 1] * 1000) / 2)
  for (algorithms in list(c("RF", "GLM"), c("GLM", "RF"))) {
    warnings <- capture_warnings(ensemble <- ecospat.ESM.EnsembleModeling(models, "Boyce", models = algorithms))
    expect_identical(warnings,
      "Automatic pooled evaluation partial: Incomplete held-out coverage or undefined pooled metrics")
    expect_equal(ensemble$weights.EF$Group.1, algorithms)
    expect_equal(ensemble$weights.EF$x[algorithms == "RF"], 1)
    expect_equal(ensemble$weights.EF$x[algorithms == "GLM"], 1)
    expect_equal(ensemble$weights[grepl("^RF", names(ensemble$weights))],
      c(RF.ESM.BIOMOD.2 = 0.8, RF.ESM.BIOMOD.6 = 0.8))
    expect_equal(ensemble$ESM.evaluations$Boyce[
      ensemble$ESM.evaluations$technique == "RF"], 1)
    expect_equal(ensemble$ESM.fit$RUN1_RF_ESM, expected.rf)
    expect_equal(ensemble$ESM.fit$RUN1_EF_ESM, expected.ensemble)
    expect_true(all(is.finite(ensemble$ESM.fit$RUN1_EF_ESM)))
  }
})
