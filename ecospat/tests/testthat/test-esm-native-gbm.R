data("ecospat_test_niche_inv", package = "ecospat")
gbm.absences <- which(ecospat_test_niche_inv$species_occ == 0)
gbm.rows <- sort(c(gbm.absences[round(seq(1, length(gbm.absences), length.out = 600))],
                   which(ecospat_test_niche_inv$species_occ == 1)))
gbm.example <- ecospat_test_niche_inv[gbm.rows, ]
gbm.data <- list(response = gbm.example$species_occ,
                 predictors = gbm.example[c("aetpet", "gdd", "p", "pet")], species = "native_gbm")
gbm.folds <- matrix(TRUE, nrow(gbm.example), 2, dimnames = list(NULL, c("fold_b", "fold_a")))
gbm.folds[which(gbm.data$response == 0)[seq(3, 600, 3)], 1] <- FALSE
gbm.folds[which(gbm.data$response == 1)[seq(2, 52, 2)], 1] <- FALSE
gbm.folds[which(gbm.data$response == 0)[seq(4, 600, 4)], 2] <- FALSE
gbm.folds[which(gbm.data$response == 1)[seq(3, 52, 3)], 2] <- FALSE

test_that("native GBM retains CV tree selection and ensemble selection", {
  folder <- tempfile("ecospat-gbm-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  set.seed(4827)
  native.output <- capture.output(
    expect_no_warning(native.models <- ecospat.ESM.Modeling(gbm.data, DataSplitTable = gbm.folds,
      models = "GBM", weighting.score = "AUC", modeling.id = "native", outdir = file.path(folder, "native"))))
  expect_false(any(grepl("^CV: [0-9]+[[:space:]]*$", native.output)))
  native.rng <- .Random.seed
  native <- ecospat.ESM.EnsembleModeling(native.models, pooled.evaluation = FALSE)
  for(member in native.models$mymodels) for(fit in member) {
    expect_identical(fit$distribution$name,"bernoulli")
    expect_equal(fit$n.trees,2500)
    expect_equal(fit$n.trees_optim,which.min(fit$cv.error))
  }
  cutoff <- min(native$weights)
  expect_warning(filtered <- ecospat.ESM.EnsembleModeling(native.models, threshold = cutoff, pooled.evaluation = FALSE),
                 "excluded by the AUC threshold")
  expect_named(filtered$weights, names(native$weights)[native$weights > cutoff])
  expect_error(ecospat.ESM.EnsembleModeling(native.models, threshold = 1), "No bivariate GBMs")

})

test_that("four-algorithm native ensembles are reproducible with explicit identities", {
  folder <- tempfile("ecospat-four-algorithms-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  algorithms <- c("GAM", "GLM", "RF", "GBM")
  set.seed(4827)
  expect_no_warning(models <- ecospat.ESM.Modeling(gbm.data, DataSplitTable = gbm.folds,
    models = algorithms, weighting.score = "AUC", outdir = file.path(folder, "native")))
  ensemble <- ecospat.ESM.EnsembleModeling(models, pooled.evaluation = FALSE)
  set.seed(4827)
  expect_no_warning(repeated <- ecospat.ESM.Modeling(gbm.data, DataSplitTable = gbm.folds,
    models = algorithms, weighting.score = "AUC", outdir = file.path(folder, "repeated")))
  expect_identical(repeated$predictions, models$predictions)
  expected.folds <- gbm.folds
  rownames(expected.folds) <- rownames(gbm.data$predictors)
  expect_identical(models$calib.lines, cbind(expected.folds, Full = TRUE))
  expect_identical(names(models$predictions), unlist(lapply(algorithms, function(x) paste(x, 1:6, sep = "."))))
  for (algorithm in algorithms) {
    members <- do.call(cbind, models$predictions[paste(algorithm, 1:6, sep = ".")])
    expect_true(all(is.finite(members) & members >= 0 & members <= 1))
    full <- do.call(cbind, lapply(models$predictions[paste(algorithm, 1:6, sep = ".")], function(x) round(x[, "Full"] * 1000)))
    weights <- ensemble$weights[paste0(algorithm, ".ESM.BIOMOD.", 1:6)]
    expect_equal(ensemble$ESM.fit[[paste0("Full_", algorithm, "_ESM")]],
                 unname(round(rowSums(sweep(full, 2, weights, "*")) / sum(weights))))
  }
  reversed <- ecospat.ESM.EnsembleModeling(models, models = rev(algorithms), pooled.evaluation = FALSE)
  expect_equal(reversed$ESM.fit[, names(ensemble$ESM.fit)], ensemble$ESM.fit)
  query <- gbm.data$predictors[seq(1, nrow(gbm.example), 65), ]
  projection <- ecospat.ESM.EnsembleProjection(ecospat.ESM.Projection(models, query, "query"), ensemble)
  expect_named(projection, c(algorithms, "EF"))
  expect_true(all(is.finite(as.matrix(projection))))

  local_mocked_bindings(gbm = function(...) stop("fitting failure"), .package = "gbm")
  expect_error(ecospat.ESM.Modeling(gbm.data, DataSplitTable = gbm.folds, models = "GBM",
    weighting.score = "AUC", which.biva = 2L), "GBM pair 2, run fold_b \\(fitting\\): fitting failure")
})

test_that("native GBM matches independent direct fits and RNG", {
  esm.check.direct.fit("GBM")
})
