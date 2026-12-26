ccv.algorithms.fixture <- function() {
  data("ecospat_test_niche_inv", package = "ecospat", envir = environment())
  absent <- which(ecospat_test_niche_inv$species_occ == 0)
  present <- which(ecospat_test_niche_inv$species_occ == 1)
  rows <- sort(c(absent[round(seq(1, length(absent), length.out = 60))],
    present[round(seq(1, length(present), length.out = 30))]))
  x <- ecospat_test_niche_inv[rows, ]
  y <- data.frame(species.z = x$species_occ, species.a = 1 - x$species_occ,
    row.names = rownames(x))
  folds <- matrix(TRUE, nrow(x), 2,
    dimnames = list(rownames(x), c("shared.second", "shared.first")))
  for (value in 0:1) {
    sites <- which(x$species_occ == value)
    folds[sites[seq(2, length(sites), 3)], 1] <- FALSE
    folds[sites[seq(1, length(sites), 4)], 2] <- FALSE
  }
  list(y = y, x = x[c("aetpet", "gdd", "p")], xy = x[c("x", "y")], folds = folds)
}

# Historical CCV statistic: pooled pair/algorithm mean differences, followed by
# min/max normalization. This is not ecospat.ESM.VarContrib's ratio statistic.
ccv.contribution.oracle <- function(fit, ensemble) {
  entries <- list()
  for (pair in colnames(fit$pairs)) for (algorithm in fit$models) {
    key <- paste0(algorithm, ".ESM.BIOMOD.", pair)
    entries[[length(entries) + 1L]] <- list(pair = fit$pairs[, pair],
      weight = unname(ensemble$weights[key]))
  }
  weights <- vapply(entries, `[[`, numeric(1), "weight")
  raw <- vapply(names(fit$data$predictors), function(variable) {
    contains <- vapply(entries, function(entry) variable %in% entry$pair, logical(1))
    mean(weights[contains]) - mean(weights)
  }, numeric(1))
  raw[is.na(raw)] <- 0
  round((raw - min(raw)) / (max(raw) - min(raw)), 2)
}

ccv.algorithm.check <- function(algorithms, .env = parent.frame()) {
  fixture <- ccv.algorithms.fixture()
  folder <- tempfile("ccv-algorithms-")
  dir.create(folder)
  previous <- getwd()
  on.exit({setwd(previous); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  modeling <- ecospat.ESM.Modeling
  ensembling <- ecospat.ESM.EnsembleModeling
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation = function(...) stop("CCV must not pool"), .package = "ecospat")
  captured <- list(); ensembles <- list()
  local_mocked_bindings(ecospat.ESM.Modeling = function(...) {
    fit <- modeling(...)
    captured[[fit$data$species]] <<- fit
    fit
  }, ecospat.ESM.EnsembleModeling = function(...) {
    ensemble <- ensembling(...)
    expect_identical(ensemble$pooled.evaluation$status, "disabled")
    ensembles[[ensemble$species]] <<- ensemble
    ensemble
  }, .package = "ecospat")
  warnings <- character()
  collect <- function(condition) {
    warnings <<- c(warnings, conditionMessage(condition))
    invokeRestart("muffleWarning")
  }
  set.seed(123)
  result <- withCallingHandlers(ecospat:::ecospat.CCV.modeling(fixture$y, fixture$x,
    fixture$xy, DataSplitTable = fixture$folds, ESM = "ALL", minNbPredictors = 2,
    models.esm = algorithms, modeling.id = "community"), warning = collect)
  ccv.rng <- .Random.seed
  ccv.warnings <- warnings
  warnings <- character()
  set.seed(123) # One stream across both species, as in CCV; no per-species reset.
  expected.cali <- expected.eval <- array(NA_real_, c(90, 2, 2),
    list(rownames(fixture$y), names(fixture$y), c("1", "2")))
  for (species in names(fixture$y)) {
    direct <- withCallingHandlers(modeling(list(response = fixture$y[[species]],
      predictors = fixture$x, species = species), DataSplitTable = fixture$folds,
      models = algorithms, weighting.score = "AUC", Prevalence = NULL,
      modeling.id = "ccv", outdir = file.path(folder, paste0("direct-", species))), warning = collect)
    ensemble <- withCallingHandlers(ensembling(direct, weighting.score = "AUC",
      models = algorithms, pooled.evaluation = FALSE), warning = collect)
    expect_identical(captured[[species]]$calib.lines, cbind(fixture$folds, Full = TRUE))
    expect_identical(captured[[species]]$predictions, direct$predictions)
    expect_identical(captured[[species]]$failures, direct$failures)
    if ("GBM" %in% algorithms) for (pair in colnames(direct$pairs)) {
      key <- if (length(algorithms) == 1) pair else paste("GBM", pair, sep = ".")
      trees <- function(models) lapply(models[[key]], function(fit) fit$n.trees_optim)
      expect_identical(trees(captured[[species]]$mymodels), trees(direct$mymodels))
    }
    actual <- ensembles[[species]]
    expect_identical(actual$ESM.fit, ensemble$ESM.fit)
    expect_identical(actual$ESM.evaluations, ensemble$ESM.evaluations)
    expect_identical(actual$weights, ensemble$weights)
    expect_identical(actual$weights.EF, ensemble$weights.EF)
    expect_null(captured[[species]]$wd)
    expect_false(dir.exists(file.path(folder, "community")))
    selected <- if (length(algorithms) > 1) "EF" else algorithms
    for (run in 1:2) {
      prediction <- ensemble$ESM.fit[[paste0("RUN", run, "_", selected, "_ESM")]]
      cali <- which(fixture$folds[, run]); eval <- which(!fixture$folds[, run])
      expect_equal(unname(result$singleSpecies.calibrationSites.ensemblePredictions[species, seq_along(cali), run]), prediction[cali], tolerance = 0)
      expect_equal(unname(result$singleSpecies.evaluationSites.ensemblePredictions[species, seq_along(eval), run]), prediction[eval], tolerance = 0)
      score <- subset(ensemble$ESM.evaluations, RUN == paste0("RUN", run) & technique == selected)
      expect_equal(unname(result$singleSpecies.ensembleEvaluationScore[, species, run]),
        as.numeric(score[1, c("Kappa", "TSS", "AUC")]), tolerance = 0)
      expect_equal(result$singleSpecies.ensembleVariableImportance[, species, run],
        ccv.contribution.oracle(direct, ensemble), tolerance = 0)
      expected.cali[cali, species, run] <- prediction[cali]
      expected.eval[eval, species, run] <- prediction[eval]
      if (length(algorithms) > 1) {
        # Rebuild EF from unrounded member predictions and named algorithm weights.
        w <- setNames(ensemble$weights.EF[, 2], ensemble$weights.EF[, 1])
        members <- sapply(algorithms, function(algorithm) {
          keys <- paste0(algorithm, ".ESM.BIOMOD.", colnames(direct$pairs))
          b <- ensemble$weights[keys]
          usable <- is.finite(b) & b > 0
          preds <- sapply(colnames(direct$pairs)[usable], function(pair)
            round(direct$predictions[[paste(algorithm, pair, sep = ".")]][, run] * 1000))
          if (is.null(dim(preds))) preds <- matrix(preds, ncol = 1)
          apply(preds, 1, function(p) {
            ok <- is.finite(p)
            if (any(ok)) weighted.mean(p[ok], b[usable][ok]) else NA_real_
          })
        })
        arithmetic <- apply(members, 1, function(p) {
          ok <- is.finite(p) & w[algorithms] > 0
          if (any(ok)) round(weighted.mean(p[ok], w[algorithms][ok])) else NA_real_
        })
        expect_equal(prediction, unname(arithmetic), tolerance = 0)
      }
    }
  }
  expect_identical(.Random.seed, ccv.rng)
  expect_identical(warnings, ccv.warnings)
  expect_identical(result$DataSplitTable, fixture$folds)
  expect_identical(result$speciesData.full, fixture$y)
  expect_length(result, 12)
  expect_identical(result$output.files, character())
  expect_equal(result$allSites.averagePredictions.cali, apply(expected.cali, 1:2, mean, na.rm = TRUE), tolerance = 0)
  expect_equal(result$allSites.averagePredictions.eval, apply(expected.eval, 1:2, mean, na.rm = TRUE), tolerance = 0)
  expect_identical(result$output.files, character())
  expect_identical(ccv.test.roundtrip(result), result)
  message(paste(algorithms, collapse = "+"), ": 360 CCV/direct prediction cells agree; RNG identical; warnings = ", length(warnings))
  list(result = result, models = captured, ensembles = ensembles, warnings = warnings)
}

for (algorithm in c("GAM", "RF", "GBM")) local({
  selected <- algorithm
  test_that(paste("native CCV agrees with direct", selected), {
    checked <- ccv.algorithm.check(selected)
    expect_true(all(grepl("Fitting terminated|Iteration limit|fitted probabilities", checked$warnings)))
  })
})

test_that("native CCV assembles four algorithms and native EF weights", {
  checked <- ccv.algorithm.check(c("GLM", "GAM", "RF", "GBM"))
  expect_true(all(grepl("Fitting terminated|Iteration limit|fitted probabilities", checked$warnings)))
})

test_that("native CCV keeps partial failures unavailable and uses remaining EF members", {
  glm <- stats::glm
  local_mocked_bindings(glm = function(formula, data, ...) {
    if (nrow(data) == 67 || (nrow(data) == 90 && all(c("aetpet", "gdd") %in% names(data)))) {
      stop("controlled missing CCV model")
    }
    do.call(glm, c(list(formula = formula, data = data), list(...)))
  }, .package = "stats")
  for (algorithms in list("GLM", c("GLM", "RF"))) {
    checked <- ccv.algorithm.check(algorithms)
    expect_true(any(grepl("controlled missing CCV model", checked$warnings)))
    expect_true(all(grepl("controlled missing CCV model|undefined AUC|unavailable Full|reduced member coverage|Undefined AUC", checked$warnings)))
    for (species in names(checked$models)) {
      expect_equal(nrow(checked$models[[species]]$failures), 4)
      fit <- checked$ensembles[[species]]$ESM.fit
      expect_true(all(is.na(fit$RUN2_GLM_ESM)))
      if (length(algorithms) == 1) {
        expect_true(all(is.na(checked$result$singleSpecies.evaluationSites.ensemblePredictions[species, , 2])))
        expect_true(all(is.na(checked$result$singleSpecies.ensembleEvaluationScore[, species, 2])))
      } else {
        expect_identical(fit$RUN2_EF_ESM, fit$RUN2_RF_ESM)
      }
    }
  }
})

test_that("native CCV assembly is invariant to named algorithm and table ordering", {
  fixture <- ccv.algorithms.fixture()
  algorithms <- c("GLM", "GAM", "RF", "GBM")
  pairs <- combn(names(fixture$x), 2)
  colnames(pairs) <- as.character(1:3)
  weights <- setNames(seq_len(12) / 20,
    as.vector(outer(algorithms, colnames(pairs), function(a, p) paste0(a, ".ESM.BIOMOD.", p))))
  expected <- list()
  for (sp in names(fixture$y)) {
    index <- match(sp, names(fixture$y))
    predictions <- data.frame(resp.var = fixture$y[[sp]])
    scores <- list()
    for (run in 1:2) {
      members <- sapply(seq_along(algorithms), function(a) 100 * a + seq_len(90) + 10 * run + index)
      for (a in seq_along(algorithms)) predictions[[paste0("RUN", run, "_", algorithms[a], "_ESM")]] <- members[, a]
      predictions[[paste0("RUN", run, "_EF_ESM")]] <- round(as.vector(members %*% c(1, 2, 4, 8) / 15))
      for (a in seq_along(c(algorithms, "EF"))) scores[[length(scores) + 1L]] <- data.frame(
        technique = c(algorithms, "EF")[a], RUN = paste0("RUN", run),
        Kappa = .01 * a + .1 * run, TSS = .02 * a + .1 * index, AUC = .5 + .01 * a)
    }
    expected[[sp]] <- list(species = sp, ESM.fit = predictions,
      ESM.evaluations = do.call(rbind, scores), weights = weights,
      weights.EF = data.frame(technique = algorithms, weight = c(1, 2, 4, 8)))
  }
  folder <- tempfile("ccv-order-"); dir.create(folder)
  previous <- getwd()
  on.exit({setwd(previous); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  local_mocked_bindings(ecospat.ESM.Modeling = function(data, models, ...) {
    list(data = data, models = models, pairs = pairs)
  }, ecospat.ESM.EnsembleModeling = function(ESM.modeling.output, ...) {
    out <- expected[[ESM.modeling.output$data$species]]
    if (identical(ESM.modeling.output$models, rev(algorithms))) {
      out$weights <- rev(out$weights)
      out$weights.EF <- out$weights.EF[4:1, ]
      out$ESM.evaluations <- out$ESM.evaluations[nrow(out$ESM.evaluations):1, ]
      out$ESM.fit <- out$ESM.fit[rev(names(out$ESM.fit))]
    }
    out
  }, .package = "ecospat")
  run <- function(models, id) ecospat:::ecospat.CCV.modeling(fixture$y, fixture$x,
    fixture$xy, DataSplitTable = fixture$folds, ESM = "ALL", minNbPredictors = 2,
    models.esm = models, modeling.id = id)
  forward <- run(algorithms, "forward")
  reverse <- run(rev(algorithms), "reverse")
  expect_identical(forward[-1], reverse[-1])
  for (sp in names(fixture$y)) for (r in 1:2) {
    sites <- which(!fixture$folds[, r])
    expect_equal(unname(reverse$singleSpecies.evaluationSites.ensemblePredictions[sp, seq_along(sites), r]),
      expected[[sp]]$ESM.fit[[paste0("RUN", r, "_EF_ESM")]][sites], tolerance = 0)
    scores <- subset(expected[[sp]]$ESM.evaluations, RUN == paste0("RUN", r) & technique == "EF")
    expect_equal(unname(reverse$singleSpecies.ensembleEvaluationScore[, sp, r]),
      as.numeric(scores[1, c("Kappa", "TSS", "AUC")]), tolerance = 0)
    model <- list(models = algorithms, pairs = pairs, data = list(predictors = fixture$x))
    expect_equal(reverse$singleSpecies.ensembleVariableImportance[, sp, r],
      ccv.contribution.oracle(model, expected[[sp]]), tolerance = 0)
  }
})

test_that("native CCV propagates wholly unavailable fitting without substitution", {
  fixture <- ccv.algorithms.fixture()
  folder <- tempfile("ccv-unavailable-"); dir.create(folder)
  previous <- getwd()
  on.exit({setwd(previous); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  local_mocked_bindings(glm = function(...) stop("controlled total failure"), .package = "stats")
  expect_error(ecospat:::ecospat.CCV.modeling(fixture$y, fixture$x, fixture$xy,
    DataSplitTable = fixture$folds, ESM = "ALL", minNbPredictors = 2,
    models.esm = "GLM", modeling.id = "unavailable"),
    "No usable native ESM models: all 9 model runs failed")
  expect_false(file.exists("unavailable.ccv.modeling.RData"))
})

test_that("CCV ALL GLM agrees with direct native ESM across species and runs", {
  data("ecospat_test_niche_inv", package = "ecospat", envir = environment())
  absent <- which(ecospat_test_niche_inv$species_occ == 0)
  present <- which(ecospat_test_niche_inv$species_occ == 1)
  rows <- sort(c(absent[round(seq(1, length(absent), length.out = 60))],
                 present[round(seq(1, length(present), length.out = 30))]))
  example <- ecospat_test_niche_inv[rows, ]
  predictors <- example[c("aetpet", "gdd", "p")]
  species <- data.frame(species.z = example$species_occ,
    species.a = 1 - example$species_occ, row.names = rownames(example))
  folds <- matrix(TRUE, nrow(example), 2,
    dimnames = list(rownames(example), c("shared.second", "shared.first")))
  for (value in 0:1) {
    sites <- which(example$species_occ == value)
    folds[sites[seq(2, length(sites), 3)], 1] <- FALSE
    folds[sites[seq(1, length(sites), 4)], 2] <- FALSE
  }
  # Both overall and per-run class-count requirements hold despite unequal fold sizes.
  pres <- sapply(seq_len(ncol(folds)), function(r) colSums(species[folds[, r], ]))
  abs <- sapply(seq_len(ncol(folds)), function(r) colSums(1 - species[folds[, r], ]))
  expect_true(all(pres >= 4 & abs >= 4))
  expect_true(all(min(colSums(folds)) - pres >= 4))
  folder <- tempfile("ccv-native-")
  dir.create(folder)
  previous <- getwd()
  on.exit({ setwd(previous); unlink(folder, recursive = TRUE) }, add = TRUE)
  setwd(folder)
  # Any accidental return to biomod2 formatting must fail this integration test.
  if (requireNamespace("biomod2", quietly = TRUE)) testthat::local_mocked_bindings(BIOMOD_FormatingData = function(...) {
    stop("CCV native route called biomod2 formatting")
  }, .package = "biomod2")
  search.before <- search()
  set.seed(123)
  rng.before <- .Random.seed
  result <- ecospat:::ecospat.CCV.modeling(species, predictors, example[c("x", "y")],
    DataSplitTable = folds, minNbPredictors = 2, ESM = "ALL", models.esm = "GLM",
    ensemble.metric = "AUC", modeling.id = "ccv-native")
  expect_identical(.Random.seed, rng.before)
  expect_identical(search(), search.before)
  expect_identical(
  normalizePath(getwd(), winslash = "/", mustWork = TRUE),
  normalizePath(folder, winslash = "/", mustWork = TRUE)
)
  expect_named(result, c("modeling.id", "output.files", "speciesData.calibration",
    "speciesData.evaluation", "speciesData.full", "DataSplitTable",
    "singleSpecies.ensembleEvaluationScore", "singleSpecies.ensembleVariableImportance",
    "singleSpecies.calibrationSites.ensemblePredictions",
    "singleSpecies.evaluationSites.ensemblePredictions",
    "allSites.averagePredictions.cali", "allSites.averagePredictions.eval"))
  expect_identical(result$DataSplitTable, folds)
  expect_identical(result$speciesData.full, species)
  expect_identical(dimnames(result$singleSpecies.calibrationSites.ensemblePredictions),
    list(names(species), paste0("c_", seq_len(max(colSums(folds)))), c("1", "2")))
  expected.cali <- expected.eval <- array(NA_real_, c(nrow(species), ncol(species), 2),
    list(rownames(species), names(species), c("1", "2")))
  for (sp in names(species)) {
    set.seed(123)
    fit <- ecospat.ESM.Modeling(list(response = species[[sp]], predictors = predictors,
      species = sp), DataSplitTable = folds, models = "GLM", weighting.score = "AUC",
      Prevalence = NULL, modeling.id = "ccv", outdir = file.path(folder, sp))
    ensemble <- ecospat.ESM.EnsembleModeling(fit, weighting.score = "AUC", models = "GLM", pooled.evaluation = FALSE)
    expect_identical(fit$backend, "native")
    expect_identical(fit$calib.lines, cbind(folds, Full = TRUE))
    for (run in 1:2) {
      prediction <- ensemble$ESM.fit[[paste0("RUN", run, "_GLM_ESM")]]
      cali <- which(folds[, run]); eval <- which(!folds[, run])
      expect_equal(unname(result$singleSpecies.calibrationSites.ensemblePredictions[sp, seq_along(cali), run]),
        prediction[cali], tolerance = 0)
      expect_equal(unname(result$singleSpecies.evaluationSites.ensemblePredictions[sp, seq_along(eval), run]),
        prediction[eval], tolerance = 0)
      expect_equal(unname(result$speciesData.calibration[sp, seq_along(cali), run]), species[cali, sp])
      expect_equal(unname(result$speciesData.evaluation[sp, seq_along(eval), run]), species[eval, sp])
      score <- ensemble$ESM.evaluations[ensemble$ESM.evaluations$RUN == paste0("RUN", run),
        c("Kappa", "TSS", "AUC")]
      expect_equal(unname(result$singleSpecies.ensembleEvaluationScore[, sp, run]),
        as.numeric(score[1, ]), tolerance = 0)
      expected.cali[cali, sp, run] <- prediction[cali]
      expected.eval[eval, sp, run] <- prediction[eval]
    }
    # Historical CCV contribution definition, independently reduced by variable.
    weights <- ensemble$weights
    raw <- vapply(names(predictors), function(v) {
      mean(weights[which(colSums(fit$pairs == v) > 0)]) - mean(weights)
    }, numeric(1))
    raw[is.na(raw)] <- 0
    contribution <- round((raw - min(raw)) / (max(raw) - min(raw)), 2)
    for (run in 1:2) expect_equal(result$singleSpecies.ensembleVariableImportance[, sp, run], contribution)
  }
  expect_equal(result$allSites.averagePredictions.cali, apply(expected.cali, 1:2, mean, na.rm = TRUE), tolerance = 0)
  expect_equal(result$allSites.averagePredictions.eval, apply(expected.eval, 1:2, mean, na.rm = TRUE), tolerance = 0)
  values <- c(result$singleSpecies.calibrationSites.ensemblePredictions,
              result$singleSpecies.evaluationSites.ensemblePredictions)
  expect_true(all(values[!is.na(values)] >= 0 & values[!is.na(values)] <= 1000))
  expect_identical(result$output.files, character())
  expect_identical(ccv.test.roundtrip(result), result)
  expect_error(ecospat:::ecospat.CCV.modeling(species, predictors, example[c("x", "y")],
    DataSplitTable = folds, minNbPredictors = 2, ESM = "ALL", models.esm = "CTA",
    modeling.id = "unsupported-cta"), "sequential native GLM, GAM, RF and GBM only")
  expect_error(ecospat:::ecospat.CCV.modeling(species, predictors, example[c("x", "y")],
    DataSplitTable = folds, minNbPredictors = 2, ESM = "ALL", models.esm = "GLM",
    parallel = TRUE, modeling.id = "unsupported-parallel"), "sequential native GLM, GAM, RF and GBM only")
})
