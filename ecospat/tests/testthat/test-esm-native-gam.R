test_that("native GAMs and mixed ensembles retain identities and selection", {
  data("ecospat_test_niche_inv", package = "ecospat")
  absences <- which(ecospat_test_niche_inv$species_occ == 0)
  presences <- which(ecospat_test_niche_inv$species_occ == 1)
  rows <- sort(c(absences[round(seq(1, length(absences), length.out = 60))],
                 presences[round(seq(1, length(presences), length.out = 30))]))
  example <- ecospat_test_niche_inv[rows, ]
  data <- list(response = example$species_occ,
               predictors = example[c("aetpet", "gdd", "p", "pet")], species = "native_gam")
  folds <- matrix(TRUE, nrow(example), 2, dimnames = list(rownames(example), c("fold_b", "fold_a")))
  folds[which(data$response == 0)[seq(3, 60, 3)], 1] <- FALSE
  folds[which(data$response == 1)[seq(2, 30, 2)], 1] <- FALSE
  folds[which(data$response == 0)[seq(4, 60, 4)], 2] <- FALSE
  folds[which(data$response == 1)[seq(3, 30, 3)], 2] <- FALSE
  folder <- tempfile("ecospat-gam-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  native.warnings <- capture_warnings(native.models <- ecospat.ESM.Modeling(data,
    DataSplitTable = folds, models = c("GAM", "GLM"), weighting.score = "AUC",
    modeling.id = "native", outdir = file.path(folder, "native")))
  expect_true(all(native.warnings %in% c(
    "glm.fit: fitted probabilities numerically 0 or 1 occurred",
    "Iteration limit reached without full convergence - check carefully",
    "Fitting terminated with step failure - check results carefully")))
  expect_identical(native.models$calib.lines, cbind(folds, Full = TRUE))
  native <- ecospat.ESM.EnsembleModeling(native.models, pooled.evaluation = FALSE)

  query <- data$predictors[seq(1,nrow(data$predictors),length.out=10),]
  projection <- ecospat.ESM.EnsembleProjection(ecospat.ESM.Projection(native.models,query,"query"),native)
  expect_identical(rownames(projection),rownames(query))

  gam <- ecospat.ESM.EnsembleModeling(native.models, models = "GAM", pooled.evaluation = FALSE)
  expect_equal(gam$ESM.fit$Full_GAM_ESM, native$ESM.fit$Full_GAM_ESM)
  gam.projection <- ecospat.ESM.EnsembleProjection(
    ecospat.ESM.Projection(native.models, query, "gam", models = "GAM"), gam)
  expect_equal(gam.projection$GAM, projection$GAM)
  reversed <- ecospat.ESM.EnsembleModeling(native.models, models = c("GLM", "GAM"), pooled.evaluation = FALSE)
  expect_equal(reversed$ESM.fit[, names(native$ESM.fit)], native$ESM.fit)
  reverse.projection <- ecospat.ESM.EnsembleProjection(
    ecospat.ESM.Projection(native.models, query, "reversed", models = c("GLM", "GAM")), reversed)
  expect_equal(reverse.projection[, names(projection)], projection)
  expect_equal(ecospat.ESM.EnsembleEvaluation(native.models, reversed, metrics = "AUC")$ESM.fit,
               ecospat.ESM.EnsembleEvaluation(native.models, native, metrics = "AUC")$ESM.fit)
  single.warnings <- capture_warnings(single <- ecospat.ESM.Modeling(data,
    DataSplitTable = folds[, 1, drop = FALSE], models = "GAM", weighting.score = "AUC",
    which.biva = c(6L, 2L), Yweights = native.models$case.weights,
    outdir = file.path(folder, "single")))
  expect_true(all(single.warnings %in% native.warnings))
  expect_identical(names(single$mymodels), c("6", "2"))
  expect_equal(single$predictions[["2"]], native.models$predictions[["GAM.2"]][, c(1, 3)])
  expect_identical(single$pairs[, "6"], c("p", "pet"))
  local_mocked_bindings(gam = function(...) list(converged = FALSE), .package = "mgcv")
  expect_error(ecospat.ESM.Modeling(data, DataSplitTable = folds, models = "GAM",
    weighting.score = "AUC", which.biva = 2L), "GAM pair 2, run fold_b.*did not converge")
})

test_that("native GAM matches independent direct fits and RNG", {
  esm.check.direct.fit("GAM")
})

test_that("GAMs retain full smoothing convergence with more observations", {
  data("ecospat_test_niche_inv", package = "ecospat")
  absences <- which(ecospat_test_niche_inv$species_occ == 0)
  presences <- which(ecospat_test_niche_inv$species_occ == 1)
  rows <- sort(c(absences[round(seq(1, length(absences), length.out = 600))], presences))
  example <- ecospat_test_niche_inv[rows, ]
  data <- list(response = example$species_occ,
               predictors = example[c("aetpet", "gdd", "p", "pet")], species = "gam_convergence")
  expect_equal(c(sum(data$response == 0), sum(data$response == 1)), c(600, 52))
  folds <- matrix(TRUE, nrow(example), 2, dimnames = list(NULL, c("fold_b", "fold_a")))
  folds[which(data$response == 0)[seq(3, 600, 3)], 1] <- FALSE
  folds[which(data$response == 1)[seq(2, 52, 2)], 1] <- FALSE
  folds[which(data$response == 0)[seq(4, 600, 4)], 2] <- FALSE
  folds[which(data$response == 1)[seq(3, 52, 3)], 2] <- FALSE
  folder <- tempfile("ecospat-gam-convergence-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  expect_no_warning(native.models <- ecospat.ESM.Modeling(data,
    DataSplitTable = folds, models = c("GAM", "GLM"), weighting.score = "AUC",
    modeling.id = "native", outdir = file.path(folder, "native")))
  native <- ecospat.ESM.EnsembleModeling(native.models, pooled.evaluation = FALSE)

  for(key in grep("^GAM[.]",names(native.models$mymodels),value=TRUE))
    for(fit in native.models$mymodels[[key]]) {
      expect_true(isTRUE(fit$converged))
      expect_identical(fit$outer.info$conv,"full convergence")
      expect_true(all(is.finite(c(fit$sp,fit$outer.info$grad,fit$outer.info$hess))))
    }
  expect_identical(native$failed,lapply(1:6,function(i) paste0("ESM.BIOMOD.",i,": none")))

})
