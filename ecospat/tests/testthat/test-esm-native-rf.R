test_that("native RF and mixed ensembles retain reproducibility and selection", {
  data("ecospat_test_niche_inv", package = "ecospat")
  absences <- which(ecospat_test_niche_inv$species_occ == 0)
  rows <- sort(c(absences[round(seq(1, length(absences), length.out = 600))],
                 which(ecospat_test_niche_inv$species_occ == 1)))
  example <- ecospat_test_niche_inv[rows, ]
  data <- list(response = example$species_occ,
               predictors = example[c("aetpet", "gdd", "p", "pet")], species = "native_rf")
  folds <- matrix(TRUE, nrow(example), 2, dimnames = list(NULL, c("fold_b", "fold_a")))
  folds[which(data$response == 0)[seq(3, 600, 3)], 1] <- FALSE
  folds[which(data$response == 1)[seq(2, 52, 2)], 1] <- FALSE
  folds[which(data$response == 0)[seq(4, 600, 4)], 2] <- FALSE
  folds[which(data$response == 1)[seq(3, 52, 3)], 2] <- FALSE
  folder <- tempfile("ecospat-rf-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  set.seed(4827)
  expect_no_warning(native.models <- ecospat.ESM.Modeling(data, DataSplitTable = folds,
    models = c("GAM", "GLM", "RF"), weighting.score = "AUC", modeling.id = "native",
    outdir = file.path(folder, "native")))
  native.rng <- .Random.seed
  native <- ecospat.ESM.EnsembleModeling(native.models, pooled.evaluation = FALSE)

  query <- data$predictors[seq(1,nrow(data$predictors),length.out=10),]
  projection <- ecospat.ESM.EnsembleProjection(ecospat.ESM.Projection(native.models,query,"query"),native)
  expect_identical(rownames(projection),rownames(query))

  rf <- ecospat.ESM.EnsembleModeling(native.models, models = "RF", pooled.evaluation = FALSE)
  cutoff <- min(rf$weights)
  expect_warning(filtered <- ecospat.ESM.EnsembleModeling(native.models, models = "RF", threshold = cutoff, pooled.evaluation = FALSE),
                 "excluded by the AUC threshold")
  expect_named(filtered$weights, names(rf$weights)[rf$weights > cutoff])
  expect_error(ecospat.ESM.EnsembleModeling(native.models, models = "RF", threshold = 1), "No bivariate RFs")
  rf.projection <- ecospat.ESM.EnsembleProjection(
    ecospat.ESM.Projection(native.models, query, "rf", models = "RF"), rf)
  expect_equal(rf.projection$RF, projection$RF)
  set.seed(4827)
  expect_no_warning(repeated <- ecospat.ESM.Modeling(data, DataSplitTable = folds,
    models = "RF", weighting.score = "AUC", outdir = file.path(folder, "repeated")))
  expect_equal(repeated$predictions,
    setNames(native.models$predictions[paste0("RF.", 1:6)], as.character(1:6)))
  alone <- ecospat.ESM.EnsembleModeling(repeated, pooled.evaluation = FALSE)
  expect_equal(alone$ESM.fit, rf$ESM.fit)
  expect_equal(ecospat.ESM.EnsembleProjection(
    ecospat.ESM.Projection(repeated, query, "alone"), alone), rf.projection)
  reversed <- ecospat.ESM.EnsembleModeling(native.models, models = c("RF", "GLM", "GAM"), pooled.evaluation = FALSE)
  expect_equal(reversed$ESM.fit[, names(native$ESM.fit)], native$ESM.fit)

})

test_that("native RF preserves supplied sampling weights and non-first pair identities", {
  data("ecospat_test_niche_inv", package = "ecospat")
  example <- ecospat_test_niche_inv[c(which(ecospat_test_niche_inv$species_occ == 0)[1:60],
                                    which(ecospat_test_niche_inv$species_occ == 1)[1:30]), ]
  data <- list(response = example$species_occ,
               predictors = example[c("aetpet", "gdd", "p", "pet")], species = "rf_weights")
  folds <- matrix(TRUE, nrow(example), 1, dimnames = list(NULL, "calibration"))
  weights <- seq_len(nrow(example))
  folder <- tempfile("ecospat-rf-weights-")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  set.seed(81)
  fit <- ecospat.ESM.Modeling(data, DataSplitTable = folds, models = "RF",
    weighting.score = "AUC", which.biva = c(6L, 2L), Yweights = weights, outdir = folder)
  expect_identical(names(fit$mymodels), c("6", "2"))
  expect_identical(fit$pairs[, "6"], c("p", "pet"))
  expect_identical(fit$case.weights, weights)
  set.seed(81)
  reference <- randomForest::randomForest(factor(response, levels = c(0, 1)) ~ p + pet,
    data = transform(data$predictors, response = data$response), weights = weights,
    ntree = 500, mtry = 2, nodesize = 5, replace = TRUE, sampsize = nrow(example))
  expect_identical(fit$mymodels[["6"]][["calibration"]]$forest, reference$forest)
  expect_error(ecospat.ESM.Modeling(data, DataSplitTable = folds, models = "RF",
    weighting.score = "AUC", Yweights = replace(weights, 1, 0)), "strictly positive observation weights")
  local_mocked_bindings(randomForest = function(...) stop("fitting failure"), .package = "randomForest")
  expect_error(ecospat.ESM.Modeling(data, DataSplitTable = folds, models = "RF",
    weighting.score = "AUC", which.biva = 2L), "RF pair 2, run calibration \\(fitting\\): fitting failure")
})

test_that("native RF matches independent direct fits and RNG", {
  esm.check.direct.fit("RF")
})
