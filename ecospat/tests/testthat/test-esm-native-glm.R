data("ecospat_test_niche_inv", package = "ecospat")
absences <- which(ecospat_test_niche_inv$species_occ == 0)
presences <- which(ecospat_test_niche_inv$species_occ == 1)
rows <- sort(c(absences[round(seq(1, length(absences), length.out = 60))],
               presences[round(seq(1, length(presences), length.out = 30))]))
example <- ecospat_test_niche_inv[rows, ]
glm.data <- list(response = example$species_occ,
                 predictors = example[c("aetpet", "gdd", "p")], species = "native_glm")
glm.folds <- matrix(TRUE, nrow(example), 1, dimnames = list(rownames(example), "_RUN1"))
glm.folds[which(glm.data$response == 0)[seq(3, 60, 3)], ] <- FALSE
glm.folds[which(glm.data$response == 1)[seq(2, 30, 2)], ] <- FALSE

test_that("native quadratic GLMs agree with independent stats GLM fits and predictions", {
  folder <- tempfile("ecospat-glm-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  native <- ecospat.ESM.Modeling(glm.data, DataSplitTable = glm.folds, models = "GLM",
    weighting.score = "AUC", which.biva = 2L, modeling.id = "native",
    outdir = file.path(folder, "native"))
  expect_identical(native$pairs[, "2"], c("aetpet", "p"))
  expect_identical(native$weighting.score, "AUC")
  expect_identical(native$calib.lines, cbind(glm.folds, Full = TRUE))
  expect_equal(native$case.weights, ifelse(glm.data$response == 1, 20, 10))
  expect_equal(unname(native$mymodels[["2"]][["_RUN1"]]$prior.weights),
               native$case.weights[glm.folds[, 1]])
  expect_identical(dim(native$predictions[["2"]]), c(90L, 2L))

  for(run in colnames(native$calib.lines)) {
    cal <- native$calib.lines[,run]
    d <- data.frame(response=glm.data$response,glm.data$predictors)
    reference <- stats::glm(response ~ aetpet + I(aetpet^2) + p + I(p^2),
      data=d[cal,],weights=native$case.weights[cal],family=stats::binomial("logit"),
      mustart=rep(.5,sum(cal)),na.action=stats::na.fail,
      control=stats::glm.control(epsilon=1e-8,maxit=50))
    expect_equal(unname(coef(native$mymodels[["2"]][[run]])),unname(coef(reference)),tolerance=1e-10)
    expect_equal(unname(native$predictions[["2"]][,run]),
      unname(predict(reference,glm.data$predictors,type="response")),tolerance=1e-12)
  }

  projected <- ecospat.ESM.Projection(native, glm.data$predictors[1:5, c(3, 1, 2)],
                                      name.env = "query")
  combined <- ecospat.ESM.EnsembleProjection(projected,
    list(weights = c(GLM.ESM.BIOMOD.2 = 1)))
  expect_equal(combined$GLM, unname(round(native$predictions[["2"]][1:5, "Full"] * 1000)))
})

test_that("native GLM rejects missing observations and invalid calibration data", {
  invalid <- glm.data
  invalid$predictors$aetpet[1] <- NA_real_
  expect_error(ecospat.ESM.Modeling(invalid, DataSplitTable = glm.folds, models = "GLM",
    weighting.score = "AUC"), "complete, finite numeric predictors")
  expect_error(ecospat.ESM.Modeling(glm.data, DataSplitTable = glm.folds[-1, , drop = FALSE],
    models = "GLM", weighting.score = "AUC"), "one row per observation")
  one.class <- matrix(glm.data$response == 1, ncol = 1)
  expect_error(ecospat.ESM.Modeling(glm.data, DataSplitTable = one.class,
    models = "GLM", weighting.score = "AUC", which.biva = 2), "pair 2, run RUN1.*both response classes")
  invalid <- glm.data
  invalid$predictors$aetpet <- rep(1e200, length(invalid$response))
  expect_error(ecospat.ESM.Modeling(invalid, DataSplitTable = glm.folds, models = "GLM",
    weighting.score = "AUC", which.biva = 2), "pair 2, run _RUN1")
})

test_that("native GLM reports nonconvergence instead of returning a successful fit", {
  local_mocked_bindings(glm = function(...) list(converged = FALSE), .package = "stats")
  expect_error(ecospat.ESM.Modeling(glm.data, DataSplitTable = glm.folds, models = "GLM",
    weighting.score = "AUC", which.biva = 2), "pair 2, run _RUN1.*did not converge")
})

test_that("native GLM preserves supplied weights and reordered pair identities", {
  folder <- tempfile("ecospat-glm-")
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  weights <- ifelse(glm.data$response == 1, 3, 1)
  fit <- ecospat.ESM.Modeling(glm.data, DataSplitTable = glm.folds, models = "GLM",
    weighting.score = "AUC", which.biva = c(3L, 2L), Yweights = weights,
    outdir = folder)
  expect_identical(colnames(fit$pairs), c("3", "2"))
  expect_identical(fit$pairs[, "3"], c("gdd", "p"))
  expect_identical(fit$case.weights, weights)
  expect_equal(unname(fit$mymodels[["3"]][["_RUN1"]]$prior.weights), weights[glm.folds[, 1]])
})

test_that("native GLM matches independent direct fits and RNG", {
  esm.check.direct.fit("GLM")
})
