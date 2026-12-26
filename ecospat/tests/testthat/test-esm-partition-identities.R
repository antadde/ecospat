partition.fixture <- function() {
  set.seed(42)
  x <- rnorm(100)
  z <- rnorm(100)
  response <- as.numeric(x + rnorm(100) > .1)
  predictors <- data.frame(x = x, z = z, w = rnorm(100),
                           row.names = paste0("site", seq_len(100)))
  folds <- cbind(RUN1 = rep(c(TRUE, TRUE, FALSE, FALSE), 25),
                 RUN2 = rep(c(TRUE, FALSE, FALSE, TRUE), 25))
  rownames(folds) <- rownames(predictors)
  list(data = list(response = response, predictors = predictors, species = "partition"),
       folds = folds)
}

partition.fit <- function(fixture, folds, folder) {
  ecospat.ESM.Modeling(fixture$data, DataSplitTable = folds, models = "GLM",
    weighting.score = "AUC", which.biva = c(1L, 2L), outdir = folder)
}

# Derive held-out membership from actual glm model frames, independently of calib.lines.
partition.check.pooling <- function(models, ensemble) {
  pooled <- suppressWarnings(ecospat.ESM.EnsembleEvaluation(models, ensemble, "AUC", TRUE))
  ids <- rownames(models$data$predictors)
  runs <- c("RUN1", "RUN2")
  eligible <- names(ensemble$weights)[ensemble$weights > 0]
  ensemble.runs <- matrix(NA_real_, length(ids), length(runs), dimnames = list(ids, runs))
  held.out <- matrix(FALSE, length(ids), length(runs), dimnames = list(ids, runs))
  for (pair in names(models$predictions)) {
    member <- matrix(NA_real_, length(ids), length(runs), dimnames = list(ids, runs))
    for (run in runs) {
      fit <- models$mymodels[[pair]][[run]]
      if (is.null(fit)) next
      training.ids <- rownames(stats::model.frame(fit))
      independent <- !ids %in% training.ids
      held.out[, run] <- held.out[, run] | independent
      member[independent, run] <- round(models$predictions[[pair]][independent, run] * 1000)
    }
    expected <- rowMeans(member, na.rm = TRUE) / 1000
    actual <- pooled$ESM.fit.bivariate.models[[pair]]
    expect_equal(unname(actual[, "Fit_GLM"]), unname(expected[rownames(actual)]))
    # Every finite contribution selected by pooling must exclude the evaluated ID.
    for (run in runs) {
      contributing <- rownames(actual)[!models$calib.lines[rownames(actual), run] &
        is.finite(models$predictions[[pair]][rownames(actual), run])]
      fit <- models$mymodels[[pair]][[run]]
      expect_length(intersect(contributing, if (!is.null(fit))
        rownames(stats::model.frame(fit)) else character()), 0L)
    }
  }
  for (run in runs) {
    pairs <- names(models$predictions)[paste0("GLM.ESM.BIOMOD.", names(models$predictions)) %in% eligible]
    pairs <- pairs[vapply(pairs, function(pair)
      all(is.finite(models$predictions[[pair]][, run])), logical(1))]
    if (!length(pairs)) next
    for (pair in pairs) {
      training.ids <- rownames(stats::model.frame(models$mymodels[[pair]][[run]]))
      expect_length(intersect(ids[held.out[, run]], training.ids), 0L)
    }
    values <- do.call(cbind, lapply(pairs, function(pair)
      round(models$predictions[[pair]][, run] * 1000)))
    w <- ensemble$weights[paste0("GLM.ESM.BIOMOD.", pairs)]
    ensemble.runs[, run] <- round(apply(values, 1, weighted.mean, w = w))
  }
  ensemble.runs[!held.out] <- NA_real_
  expected <- rowMeans(ensemble.runs, na.rm = TRUE) / 1000
  expect_equal(unname(pooled$ESM.fit[, "Fit_GLM"]),
               unname(expected[rownames(pooled$ESM.fit)]))
  invisible(pooled)
}

test_that("named and positional partitions preserve actual fitting and pooling identities", {
  fixture <- partition.fixture()
  folder <- tempfile("esm-partition-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  reference <- partition.fit(fixture, fixture$folds, folder)
  ensemble <- suppressWarnings(ecospat.ESM.EnsembleModeling(reference, threshold = 0))
  expected <- partition.check.pooling(reference, ensemble)
  for (folds in list(fixture$folds[100:1, , drop = FALSE],
                    fixture$folds[c(51:100, 1:50), , drop = FALSE],
                    as.data.frame(fixture$folds[100:1, , drop = FALSE]),
                    unname(fixture$folds))) {
    models <- partition.fit(fixture, folds, folder)
    expect_identical(models$calib.lines, reference$calib.lines)
    expect_equal(models$predictions, reference$predictions)
    for (pair in names(models$mymodels)) for (run in names(models$mymodels[[pair]])) {
      expect_identical(rownames(stats::model.frame(models$mymodels[[pair]][[run]])),
                       rownames(stats::model.frame(reference$mymodels[[pair]][[run]])))
    }
    result <- suppressWarnings(ecospat.ESM.EnsembleModeling(models, threshold = 0))
    expect_equal(partition.check.pooling(models, result), expected)
  }
})

test_that("ambiguous partition identities and incorrect dimensions are rejected", {
  fixture <- partition.fixture()
  for (replacement in list(NA_character_, "", "unknown", "site2")) {
    folds <- fixture$folds
    rownames(folds)[1] <- replacement
    expect_error(partition.fit(fixture, folds, tempdir()), "observation identities")
  }
  expect_error(partition.fit(fixture, fixture$folds[-1, , drop = FALSE], tempdir()),
               "one row per observation")
  expect_error(partition.fit(fixture, unname(fixture$folds[-1, , drop = FALSE]), tempdir()),
               "one row per observation")
  expect_error(partition.fit(fixture, fixture$folds[, FALSE, drop = FALSE], tempdir()),
               "one row per observation")
})

test_that("partial fitting failures preserve independence after partition reordering", {
  fixture <- partition.fixture()
  folder <- tempfile("esm-partition-failure-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  original.glm <- stats::glm
  calls <- 0L
  local_mocked_bindings(glm = function(...) {
    calls <<- calls + 1L
    if (calls == 1L) stop("controlled partition fitting failure")
    do.call(original.glm, list(...))
  }, .package = "stats")
  expect_warning(models <- partition.fit(fixture, fixture$folds[100:1, , drop = FALSE], folder),
                 "controlled partition fitting failure")
  expect_null(models$mymodels[["1"]][["RUN1"]])
  expect_true(all(is.na(models$predictions[["1"]][, "RUN1"])))
  expect_identical(models$calib.lines, cbind(fixture$folds, Full = TRUE))
  ensemble <- suppressWarnings(ecospat.ESM.EnsembleModeling(models, threshold = 0))
  expect_true(all(ensemble$weights > 0))
  partition.check.pooling(models, ensemble)
})

data("ecospat_test_niche_inv", package = "ecospat")
auto.absences <- which(ecospat_test_niche_inv$species_occ == 0)
auto.rows <- sort(c(auto.absences[round(seq(1, length(auto.absences), length.out = 600))],
                    which(ecospat_test_niche_inv$species_occ == 1)))
auto.example <- ecospat_test_niche_inv[auto.rows, ]
auto.data <- list(response = auto.example$species_occ,
                  predictors = auto.example[c("aetpet", "gdd", "p", "pet")], species = "automatic")

# Explicit presence-then-absence draws are the independent historical RNG oracle.
esm.reference.folds <- function(response,runs,split) {
  result <- matrix(FALSE,length(response),runs)
  for(r in seq_len(runs)) for(value in c(1,0)) {
    sites <- which(response == value)
    result[sample(sites,round(length(sites)*split/100)),r] <- TRUE
  }
  cbind(result,TRUE)
}

test_that("automatic folds reproduce independent stratified draws and RNG", {
  folder <- tempfile("ecospat-automatic-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  set.seed(4827)
  reference <- esm.reference.folds(auto.data$response,2,65)
  fold.rng <- .Random.seed
  set.seed(4827)
  native.models <- ecospat.ESM.Modeling(auto.data, NbRunEval = 2, DataSplit = 65,
    models = "GLM", weighting.score = "AUC", which.biva = c(6, 2), modeling.id = "native",
    outdir = file.path(folder, "native"))
  expect_identical(.Random.seed, fold.rng)
  expect_identical(unname(native.models$calib.lines), unname(reference))
  expect_identical(rownames(native.models$calib.lines), rownames(auto.data$predictors))
  expect_identical(colnames(native.models$calib.lines), c("RUN1", "RUN2", "Full"))
  counts <- vapply(1:2, function(run) c(
    sum(native.models$calib.lines[auto.data$response == 1, run]),
    sum(native.models$calib.lines[auto.data$response == 0, run])), numeric(2))
  expect_equal(unname(counts), matrix(c(34, 390, 34, 390), 2))
  expect_equal(c(52, 600) - counts[, 1], c(18, 210))
  expect_true(all(native.models$calib.lines[, "Full"]))
  expect_identical(names(native.models$mymodels), c("6", "2"))


})

test_that("automatic stochastic fits reproduce supplied folds from the same RNG stream", {
  folder <- tempfile("ecospat-automatic-rng-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  set.seed(971)
  automatic <- ecospat.ESM.Modeling(auto.data, NbRunEval = 1, DataSplit = 70,
    models = c("RF", "GBM"), weighting.score = "AUC", which.biva = 2,
    outdir = file.path(folder, "automatic"))
  automatic.rng <- .Random.seed
  set.seed(971)
  reference <- esm.reference.folds(auto.data$response,1,70)
  folds <- reference[, 1, drop = FALSE]
  dimnames(folds) <- dimnames(automatic$calib.lines[, 1, drop = FALSE])
  supplied <- ecospat.ESM.Modeling(auto.data, DataSplitTable = folds,
    NbRunEval = 99, DataSplit = "ignored", models = c("RF", "GBM"), weighting.score = "AUC",
    which.biva = 2, outdir = file.path(folder, "supplied"))
  expect_identical(automatic$calib.lines, supplied$calib.lines)
  expect_identical(automatic$predictions, supplied$predictions)
  expect_identical(.Random.seed, automatic.rng)
  expect_identical(supplied$NbRunEval, 1L)
  set.seed(971)
  repeated <- ecospat.ESM.Modeling(auto.data, NbRunEval = 1, DataSplit = 70,
    models = c("RF", "GBM"), weighting.score = "AUC", which.biva = 2,
    outdir = file.path(folder, "repeated"))
  expect_identical(repeated$calib.lines, automatic$calib.lines)
  expect_identical(repeated$predictions, automatic$predictions)
})

test_that("automatic splits preserve rounding and reject impossible class sizes", {
  folder <- tempfile("ecospat-automatic-small-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  small <- auto.data
  keep <- c(which(small$response == 0)[1:3], which(small$response == 1)[1:3])
  small$response <- small$response[keep]
  small$predictors <- small$predictors[keep, ]
  set.seed(17)
  fit <- ecospat.ESM.Modeling(small, NbRunEval = 1, DataSplit = 50, models = "RF",
    weighting.score = "AUC", which.biva = 2, outdir = folder)
  # R rounds 1.5 to 2, leaving one validation observation per class.
  expect_equal(c(sum(fit$calib.lines[small$response == 0, 1]),
                 sum(fit$calib.lines[small$response == 1, 1])), c(2, 2))
  expect_identical(dim(fit$calib.lines), c(6L, 2L))
  for (split in c(10, 90)) {
    expect_error(ecospat.ESM.Modeling(small, NbRunEval = 1, DataSplit = split,
      models = "GLM", weighting.score = "AUC"), "both response classes.*after rounding")
  }
  small$response <- small$response[1:4]
  small$predictors <- small$predictors[1:4, ]
  expect_error(ecospat.ESM.Modeling(small, NbRunEval = 1, DataSplit = 50,
    models = "GLM", weighting.score = "AUC"), "both response classes.*after rounding")
  for (runs in list(NULL, 0, 1.5)) {
    expect_error(ecospat.ESM.Modeling(auto.data, NbRunEval = runs, DataSplit = 65,
      models = "GLM", weighting.score = "AUC"), "NbRunEval must be a positive integer")
  }
  for (split in list(NULL, 100)) {
    expect_error(ecospat.ESM.Modeling(auto.data, NbRunEval = 1, DataSplit = split,
      models = "GLM", weighting.score = "AUC"), "DataSplit must be a percentage")
  }
})
