test_that("complete singleton and mixed ensembles preserve exact results and schemas", {
  folder <- tempfile("esm-b1-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  for (algorithms in list("GLM", c("RF", "GLM"), c("GBM", "GAM"))) {
    m <- b1.fixture(folder, algorithms)
    expect_no_warning(e <- ecospat.ESM.EnsembleModeling(m))
    expected.names <- c("species", "ESM.fit", "ESM.evaluations", "weights",
      if (length(algorithms) > 1L) "weights.EF", "failed", "bivariate.evaluations", "pooled.evaluation")
    expect_named(e, expected.names)
    expect_true(all(e$weights == 1))
    expect_true(all(vapply(e$ESM.fit[, -1], function(x)
      identical(x, rep(c(100, 200, 700, 900), 2)), logical(1))))
    expect_true(all(e$ESM.evaluations$AUC == 1))
    expect_true(all(e$ESM.evaluations$TSS == 1))
    expect_identical(names(e$ESM.evaluations), c("model", "threshold", "sensitivity", "specificity",
      "Kappa", "AUC", "sensitivity.sd", "specificity.sd", "Kappa.sd", "AUC.sd", "TSS",
      "SomersD", "MPA", "Boyce", "technique", "RUN"))
    expect_identical(unique(e$bivariate.evaluations$RUN), c("fold_b", "fold_a", "Full"))
    expect_identical(unique(e$bivariate.evaluations$pair.id), c(6L, 2L))
  }
  m <- b1.fixture(folder, "GLM", "6")
  e <- ecospat.ESM.EnsembleModeling(m)
  expect_named(e$weights, "GLM.ESM.BIOMOD.6")
  expect_equal(dim(e$ESM.fit), c(8L, 4L))
})

test_that("surviving validation runs and members retain their own probabilities", {
  folder <- tempfile("esm-b1-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  m <- b1.fixture(folder)
  m <- b1.failure(m, "GLM", "6", "fold_b")
  m$predictions$GLM.6[1:4, "fold_a"] <- c(.1, .8, .7, .9) # Three of four presence/absence rankings correct.
  warnings <- capture_warnings(e <- ecospat.ESM.EnsembleModeling(m))
  expect_true(any(grepl("reduced evaluation coverage", warnings)))
  expect_true(any(grepl("reduced member coverage.*fold_b", warnings)))
  expect_equal(e$weights[["GLM.ESM.BIOMOD.6"]], .75)
  expect_equal(e$weights[["GLM.ESM.BIOMOD.2"]], 1)
  b <- subset(e$bivariate.evaluations, algorithm == "GLM" & pair.id == 6)
  expect_true(all(is.na(b[1, c("calibration", "validation")])))
  expect_equal(b$validation[2], .75)
  expect_identical(e$ESM.fit$RUN1_GLM_ESM, rep(c(100, 200, 700, 900), 2))
  expect_equal(e$ESM.fit$RUN2_GLM_ESM, c(100, 457, 700, 900, 100, 200, 700, 900))
  expect_equal(e$ESM.fit$RUN2_EF_ESM, c(100, 329, 700, 900, 100, 200, 700, 900))
  expect_true(any(grepl("fold_b_GLM.*fitting", e$failed[[1]])))
  expect_identical(m$predictions$GLM.6[, "fold_b"], setNames(rep(NA_real_, 8), rownames(m$data$predictors)))
  # Changing only training predictions must not change the validation weight.
  m$predictions$GLM.6[5:8, "fold_a"] <- c(.9, .8, .2, .1)
  other <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_identical(other$weights, e$weights)
})

test_that("Full fit and prediction availability gate deployment without erasing validation diagnostics", {
  folder <- tempfile("esm-b1-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  for (stage in c("fitting", "prediction")) {
    m <- b1.failure(b1.fixture(folder), "GLM", "6", "Full", stage)
    expect_warning(e <- ecospat.ESM.EnsembleModeling(m), "unavailable Full")
    expect_false("GLM.ESM.BIOMOD.6" %in% names(e$weights))
    scores <- subset(e$bivariate.evaluations, algorithm == "GLM" & pair.id == 6)
    expect_equal(scores$validation[1:2], c(1, 1))
    expect_true(is.na(scores$calibration[3]))
    # Registry takes precedence even if stale slots look successful.
    m$predictions$GLM.6[, "Full"] <- rep(c(.1, .2, .7, .9), 2)
    m$mymodels$GLM.6$Full <- structure(list(converged = TRUE), class = "glm")
    expect_warning(stale <- ecospat.ESM.EnsembleModeling(m), "unavailable Full")
    expect_false("GLM.ESM.BIOMOD.6" %in% names(stale$weights))
  }
  m <- b1.fixture(folder)
  m$mymodels$GLM.6$Full <- NULL
  expect_warning(e <- ecospat.ESM.EnsembleModeling(m), "unavailable Full")
  expect_false("GLM.ESM.BIOMOD.6" %in% names(e$weights))
})

test_that("failed pairs, failed algorithms and undefined scores are not evaluated zero exclusions", {
  folder <- tempfile("esm-b1-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  m <- b1.fixture(folder)
  for (run in colnames(m$calib.lines)) m <- b1.failure(m, "GLM", "6", run)
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_false("GLM.ESM.BIOMOD.6" %in% names(e$weights))
  expect_true(all(is.na(subset(e$bivariate.evaluations, algorithm == "GLM" & pair.id == 6)$calibration)))
  for (run in colnames(m$calib.lines)) m <- b1.failure(m, "GLM", "2", run)
  expect_error(suppressWarnings(ecospat.ESM.EnsembleModeling(m)), "No bivariate GLMs.*unavailable Full")
  # An explicit selection of the surviving algorithm is still valid.
  expect_no_warning(surviving <- ecospat.ESM.EnsembleModeling(m, models = "RF"))
  expect_named(surviving$weights, c("RF.ESM.BIOMOD.6", "RF.ESM.BIOMOD.2"))
  m <- b1.fixture(folder)
  m$predictions$GLM.6[,] <- .5
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_identical(e$weights[["GLM.ESM.BIOMOD.6"]], 0)
  single <- suppressWarnings(ecospat.ESM.EnsembleModeling(m, models = "GLM"))
  expect_false("GLM.ESM.BIOMOD.6" %in% names(single$weights))
  boyce <- suppressWarnings(ecospat.ESM.EnsembleModeling(m, "Boyce"))
  expect_false("GLM.ESM.BIOMOD.6" %in% names(boyce$weights))
  expect_identical(nrow(m$failures), 0L)
  for (run in c("fold_b", "fold_a")) m <- b1.failure(m, "GLM", "2", run)
  # The remaining constant member has no eligible AUC score either.
  expect_error(suppressWarnings(ecospat.ESM.EnsembleModeling(m)), "No bivariate GLMs.*no valid validation scores")
})

test_that("entirely unavailable algorithm-run diagnostics stay NA and other algorithms remain valid", {
  folder <- tempfile("esm-b1-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  original.cutoffs <- PresenceAbsence::optimal.thresholds
  local_mocked_bindings(optimal.thresholds = function(DATA, ...) {
    expect_true(all(is.finite(as.matrix(DATA[, -(1:2), drop = FALSE]))))
    expect_true(all(as.matrix(DATA[, -(1:2), drop = FALSE]) > 0))
    original.cutoffs(DATA, ...)
  }, .package = "PresenceAbsence")
  original.boyce <- ecospat.boyce
  original.mpa <- ecospat.mpa
  local_mocked_bindings(ecospat.boyce = function(fit, obs, ...) {
    expect_true(all(is.finite(fit)) && all(fit > 0))
    original.boyce(fit, obs, ...)
  }, ecospat.mpa = function(Pred, ...) {
    expect_true(all(is.finite(Pred)) && all(Pred > 0))
    original.mpa(Pred, ...)
  }, .package = "ecospat")
  m <- b1.fixture(folder)
  for (pair in c("6", "2")) m <- b1.failure(m, "GLM", pair, "fold_b")
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_true(all(is.na(e$ESM.fit$RUN1_GLM_ESM)))
  missing <- subset(e$ESM.evaluations, model == "RUN1_GLM")
  expect_true(all(is.na(missing[, 2:14])))
  expect_equal(subset(e$ESM.evaluations, model == "RUN1_RF")$AUC, 1)
  expect_equal(subset(e$ESM.evaluations, model == "RUN1_EF")$AUC, 1)
  expect_identical(e$ESM.fit$RUN1_EF_ESM, e$ESM.fit$RUN1_RF_ESM)
  expect_true(all(e$weights == 1))
  expect_equal(e$weights.EF$x, c(1, 1))
  # If every algorithm lacks this run, preserve it and return NA for every diagnostic.
  for (pair in c("6", "2")) m <- b1.failure(m, "RF", pair, "fold_b")
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_true(all(is.na(e$ESM.fit[, c("RUN1_GLM_ESM", "RUN1_RF_ESM", "RUN1_EF_ESM")])))
  expect_true(all(is.na(subset(e$ESM.evaluations, RUN == "RUN1")[, 2:14])))
  m <- b1.fixture(folder)
  for (a in m$models) for (pair in c("6", "2")) for (run in c("fold_b", "fold_a"))
    m <- b1.failure(m, a, pair, run)
  expect_error(suppressWarnings(ecospat.ESM.EnsembleModeling(m)), "no valid validation scores")
})

test_that("algorithm, observation, pair and run ordering cannot change matched results", {
  folder <- tempfile("esm-b1-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  m <- b1.failure(b1.fixture(folder), "GLM", "6", "fold_b")
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  m$models <- rev(m$models)
  m$pairs <- m$pairs[, c("2", "6"), drop = FALSE]
  m$predictions <- rev(lapply(m$predictions, function(p) p[8:1, c("Full", "fold_a", "fold_b")]))
  other <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_identical(other$weights[names(e$weights)], e$weights)
  expect_identical(other$ESM.fit[, names(e$ESM.fit)], e$ESM.fit)
  expect_equal(other$weights.EF[match(e$weights.EF[, 1], other$weights.EF[, 1]), ], e$weights.EF, ignore_attr = TRUE)
  m$predictions[[1]] <- m$predictions[[1]][, c(1, 1, 2)]
  expect_error(ecospat.ESM.EnsembleModeling(m), "run identities")
})


test_that("all five weighting metrics use only the surviving validation run", {
  folder <- tempfile("esm-b1-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  for (metric in c("AUC", "TSS", "Kappa", "Boyce", "SomersD")) {
    m <- b1.failure(b1.fixture(folder, "GLM", "6"), "GLM", "6", "fold_b", "prediction")
    e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m, metric))
    expect_equal(unname(e$weights), 1, info = metric)
    expect_true(all(is.na(e$ESM.fit$RUN1_GLM_ESM)), info = metric)
    expect_true(all(is.na(subset(e$ESM.evaluations, RUN == "RUN1")[, 2:14])), info = metric)
    expect_equal(subset(e$ESM.evaluations, RUN == "RUN2")$AUC, 1, info = metric)
    expect_equal(e$bivariate.evaluations$validation[2], 1, info = metric)
  }
})

test_that("actual Stage A partial outputs feed ensemble construction without replacement fits", {
  folder <- tempfile("esm-b1-stage-a-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  fixture <- b1.fixture(folder, "GLM")
  for (mode in c("validation fit", "Full prediction")) {
    index <- 0L
    local_mocked_bindings(glm = function(...) {
      index <<- index + 1L
      if (mode == "validation fit" && index == 1L) stop("controlled fitting failure")
      structure(list(converged = TRUE, index = index), class = "glm")
    }, predict = function(object, newdata, ...) {
      if (mode == "Full prediction" && object$index == 3L) stop("controlled Full prediction failure")
      rep(c(.1, .2, .7, .9), 2)
    }, .package = "stats")
    expect_warning(m <- ecospat.ESM.Modeling(fixture$data,
      DataSplitTable = fixture$calib.lines[, 1:2], models = "GLM", which.biva = c(6L, 2L),
      weighting.score = "AUC", modeling.id = "stage-a-b1", outdir = folder), "controlled")
    e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
    expect_identical(index, 6L) # No retries or refitting by either stage.
    expect_identical(m$failures$pair.id, "6")
    expect_true(all(e$weights == 1))
    if (mode == "validation fit") {
      expect_identical(m$failures$run, "fold_b")
      expect_true(all(is.na(m$predictions[["6"]][, "fold_b"])))
      expect_named(e$weights, c("GLM.ESM.BIOMOD.6", "GLM.ESM.BIOMOD.2"))
      expect_identical(e$ESM.fit$RUN1_GLM_ESM, rep(c(100, 200, 700, 900), 2))
    } else {
      expect_identical(m$failures$stage, "prediction")
      expect_s3_class(m$mymodels[["6"]]$Full, "glm")
      expect_named(e$weights, "GLM.ESM.BIOMOD.2")
      expect_equal(subset(e$bivariate.evaluations, pair.id == 6)$validation[1:2], c(1, 1))
    }
  }
})

test_that("undefined AUC validation does not become a fitting failure or zero score", {
  folder <- tempfile("esm-b1-undefined-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  m <- b1.fixture(folder)
  m$calib.lines[, "fold_b"] <- TRUE
  m$calib.lines[1:2, "fold_b"] <- FALSE # Validation has absences only; calibration retains both classes.
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_true(all(e$weights == 1))
  expect_identical(nrow(m$failures), 0L)
  expect_true(all(grepl(": none$", unlist(e$failed))))
  first <- subset(e$bivariate.evaluations, RUN == "fold_b")
  expect_true(all(is.na(first$validation)))
  expect_true(all(first$calibration == 1))
  expect_true(all(is.na(subset(e$ESM.evaluations, RUN == "RUN1")[, 2:14])))
  expect_true(all(is.finite(e$ESM.fit$RUN1_GLM_ESM)))
  expect_equal(e$weights.EF$x, c(1, 1))
})
