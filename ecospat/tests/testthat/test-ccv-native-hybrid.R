ccv.hybrid.fixture <- function() {
  data("ecospat_test_niche_inv", package = "ecospat", envir = environment())
  x <- ecospat_test_niche_inv
  a <- which(x$species_occ == 0); p <- which(x$species_occ == 1)
  rows <- sort(c(a[round(seq(1, length(a), length.out = 60))], p[round(seq(1, length(p), length.out = 30))]))
  x <- x[rows, ]
  y <- data.frame(sdm.z = rep(0:1, 45), esm.z = x$species_occ,
    excluded = 0, esm.a = 1 - x$species_occ, row.names = rownames(x))
  folds <- matrix(TRUE, 90, 2, dimnames = list(rownames(x), c("_allData_RUN1", "_allData_RUN2")))
  for (v in 0:1) {
    sites <- which(x$species_occ == v)
    folds[sites[seq(2, length(sites), 3)], 1] <- FALSE
    folds[sites[seq(1, length(sites), 4)], 2] <- FALSE
  }
  list(y = y, x = x[c("aetpet", "gdd", "p")], xy = x[c("x", "y")], folds = folds)
}

ccv.hybrid.check <- function(fixture, algorithms, id) {
  fit.native <- ecospat.ESM.Modeling
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation = function(...) stop("CCV must not pool"), .package = "ecospat")
  ensemble.native <- ecospat.ESM.EnsembleModeling
  starts <- list(); captured <- list(); ensembles <- list(); native.warnings <- character()
  sdm.native <- ecospat:::.ecospat.ccv.sdm.ensemble
  sdms <- list(); sdm.calls <- character()
  record.native <- function(c) { native.warnings <<- c(native.warnings, conditionMessage(c)) }
  local_mocked_bindings(.ecospat.ccv.sdm.ensemble = function(response, predictors, partitions, ...) {
    species <- names(fixture$y)[vapply(fixture$y, function(y) identical(as.numeric(y), response), logical(1))]
    stopifnot(length(species) == 1L)
    sdm.calls <<- c(sdm.calls, species)
    expect_identical(partitions, fixture$folds)
    sdms[[species]] <<- sdm.native(response, predictors, partitions, ...)
    sdms[[species]]
  }, ecospat.ESM.Modeling = function(data, ...) {
    starts[[data$species]] <<- .Random.seed
    result <- withCallingHandlers(fit.native(data, ...), warning = record.native)
    captured[[data$species]] <<- result
    result
  }, ecospat.ESM.EnsembleModeling = function(...) {
    result <- withCallingHandlers(ensemble.native(...), warning = record.native)
    expect_identical(result$pooled.evaluation$status, "disabled")
    ensembles[[result$species]] <<- result
    result
  }, .package = "ecospat")
  warnings <- character()
  collect <- function(c) {warnings <<- c(warnings, conditionMessage(c)); invokeRestart("muffleWarning")}
  search.before <- search()
  set.seed(123)
  result <- withCallingHandlers(ecospat::ecospat.CCV.modeling(fixture$y, fixture$x, fixture$xy,
    DataSplitTable = fixture$folds, minNbPredictors = 7, ESM = "YES",
    models.sdm = c("GLM", "RF"), models.esm = algorithms, modeling.id = id, VarImport = 1), warning = collect)
  final.rng <- .Random.seed
  expected.sdm <- intersect(names(fixture$y), c("sdm.z", "sdm.a"))
  expected.esm <- intersect(names(fixture$y), c("esm.z", "esm.a"))
  modeled <- sort(c(expected.sdm, expected.esm))
  expect_identical(as.character(names(starts)), expected.esm)
  expect_identical(sdm.calls, expected.sdm)
  expect_true(all(search.before %in% search()))
  expect_identical(result$DataSplitTable, fixture$folds)
  expect_identical(result$speciesData.full, fixture$y)
  expect_identical(as.character(dimnames(result$singleSpecies.calibrationSites.ensemblePredictions)[[1]]), modeled)
  expect_length(result, 12)
  expect_identical(result$output.files, character())
  for (sp in expected.sdm) for (run in 1:2) {
    sites <- which(!fixture$folds[, run]); cali <- which(fixture$folds[, run])
    # Identity/assembly oracle: use the actual full-predictor native result,
    # independently indexed by original site and supplied calibration mask.
    expect_equal(unname(result$singleSpecies.calibrationSites.ensemblePredictions[sp, seq_along(cali), run]),
      unname(sdms[[sp]]$predictions[cali,run]))
    expect_equal(unname(result$singleSpecies.evaluationSites.ensemblePredictions[sp, seq_along(sites), run]),
      unname(sdms[[sp]]$predictions[sites,run]))
    expect_equal(unname(result$singleSpecies.ensembleEvaluationScore[,sp,run]),unname(sdms[[sp]]$validation[,run]))
    expect_equal(unname(result$singleSpecies.ensembleVariableImportance[,sp,run]),unname(sdms[[sp]]$importance[,run]))
  }
  direct.warnings <- character()
  collect.direct <- function(c) {direct.warnings <<- c(direct.warnings, conditionMessage(c)); invokeRestart("muffleWarning")}
  for (sp in expected.esm) {
    assign(".Random.seed", starts[[sp]], envir = .GlobalEnv)
    direct <- withCallingHandlers(fit.native(list(response = fixture$y[[sp]], predictors = fixture$x,
      species = sp), DataSplitTable = fixture$folds, models = algorithms, weighting.score = "AUC",
      Prevalence = NULL, modeling.id = "ccv", outdir = paste0(id, "-direct-", sp)), warning = collect.direct)
    ensemble <- withCallingHandlers(ensemble.native(direct, weighting.score = "AUC", models = algorithms, pooled.evaluation = FALSE), warning = collect.direct)
    expect_identical(captured[[sp]]$predictions, direct$predictions)
    expect_identical(captured[[sp]]$failures, direct$failures)
    expect_identical(ensembles[[sp]], ensemble)
    expect_null(captured[[sp]]$wd)
    expect_false(dir.exists(id))
    selected <- if (length(algorithms) > 1) "EF" else algorithms
    for (run in 1:2) {
      p <- ensemble$ESM.fit[[paste0("RUN", run, "_", selected, "_ESM")]]
      cali <- which(fixture$folds[, run]); eval <- which(!fixture$folds[, run])
      expect_equal(unname(result$singleSpecies.calibrationSites.ensemblePredictions[sp, seq_along(cali), run]), p[cali], tolerance = 0)
      expect_equal(unname(result$singleSpecies.evaluationSites.ensemblePredictions[sp, seq_along(eval), run]), p[eval], tolerance = 0)
      score <- subset(ensemble$ESM.evaluations, RUN == paste0("RUN", run) & technique == selected)
      expect_equal(unname(result$singleSpecies.ensembleEvaluationScore[, sp, run]), as.numeric(score[1, c("Kappa", "TSS", "AUC")]), tolerance = 0)
    }
  }
  if (length(expected.esm)) expect_identical(.Random.seed, final.rng)
  expect_identical(native.warnings, direct.warnings)
  expect_true(all(grepl("Fitting terminated|Iteration limit|fitted probabilities|controlled missing hybrid|undefined AUC|unavailable Full|reduced member coverage|Undefined AUC", native.warnings)))
  values <- c(result$singleSpecies.calibrationSites.ensemblePredictions, result$singleSpecies.evaluationSites.ensemblePredictions)
  expect_true(all(values[is.finite(values)] >= 0 & values[is.finite(values)] <= 1000))
  # Independent site-wise arithmetic reconstruction for both routes together.
  for (type in c("cali", "eval")) {
    expected <- matrix(NaN, 90, ncol(fixture$y), dimnames = list(rownames(fixture$y), names(fixture$y)))
    field <- paste0("singleSpecies.", if (type == "cali") "calibration" else "evaluation", "Sites.ensemblePredictions")
    mask <- if (type == "cali") fixture$folds else !fixture$folds
    for (sp in modeled) for (site in 1:90) {
      values <- numeric()
      for (run in which(mask[site, ])) {
        position <- match(site, which(mask[, run]))
        values <- c(values, result[[field]][sp, position, run])
      }
      expected[site, sp] <- mean(values, na.rm = TRUE)
    }
    expect_equal(result[[paste0("allSites.averagePredictions.", type)]], expected, tolerance = 0)
  }
  expect_identical(result$output.files, character())
  expect_identical(ccv.test.roundtrip(result), result)
  message("Hybrid ", paste(algorithms, collapse = "+"), ": ", length(expected.sdm), " SDM / ", length(expected.esm), " native ESM; native prediction differences = 0; native warnings = ", length(native.warnings), "; native SDM warnings = ", length(warnings) - length(native.warnings))
  list(result = result, starts = starts, captured = captured, warnings = warnings, sdms = sdms)
}

test_that("hybrid mixed communities use native SDM and native ESM with excluded identities", {
  fixture <- ccv.hybrid.fixture()
  folder <- tempfile("ccv-hybrid-"); dir.create(folder)
  previous <- getwd()
  on.exit({setwd(previous); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  checked <- ccv.hybrid.check(fixture, "GLM", "mixed")
})


for (algorithms in list("GAM", "RF", "GBM", c("GLM", "GAM", "RF", "GBM"))) local({
  selected <- algorithms
  test_that(paste("hybrid one-ESM mixed fitting supports", paste(selected, collapse = "+")), {
    fixture <- ccv.hybrid.fixture(); fixture$y <- fixture$y[c("esm.z", "sdm.z")]
      folder <- tempfile("ccv-hybrid-algorithm-"); dir.create(folder)
    previous <- getwd()
    on.exit({setwd(previous); unlink(folder, recursive = TRUE)}, add = TRUE)
    setwd(folder)
    checked <- ccv.hybrid.check(fixture, selected, "mixed")
  })
})

test_that("hybrid SDM-only, ESM-only and excluded communities retain their assignments", {
  base <- ccv.hybrid.fixture()
  base$y$sdm.a <- 1 - base$y$sdm.z
  base$y$excluded.two <- 0
  scenarios <- list(sdm.only = c("sdm.z", "sdm.a"),
    esm.only = c("esm.z", "esm.a"), one.esm = c("esm.z", "excluded"), one.excluded = c("sdm.z", "excluded"),
    all.excluded = c("excluded", "excluded.two"))
  folder <- tempfile("ccv-hybrid-routing-"); dir.create(folder)
  previous <- getwd()
  on.exit({setwd(previous); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  for (scenario in names(scenarios)) {
    fixture <- base; fixture$y <- fixture$y[scenarios[[scenario]]]
    algorithms <- if (scenario == "esm.only") c("GLM", "RF") else if (scenario == "one.esm") "GLM" else "CTA"
    checked <- ccv.hybrid.check(fixture, algorithms, scenario)
  }
})

test_that("hybrid partial native ESM runs remain unavailable without affecting SDMs", {
  fixture <- ccv.hybrid.fixture()
  withr::local_preserve_seed()
  set.seed(123)
  # Preserve natural SDM fit failures too; ESM-only injection must not change
  # any full-predictor results compared with this unmodified native baseline.
  sdm.reference <- withCallingHandlers(ecospat:::.ecospat.ccv.sdm.ensemble(
    as.numeric(fixture$y$sdm.z),fixture$x,fixture$folds,"AUC",1,c("GLM","RF")),
    warning=function(w) invokeRestart("muffleWarning"))
  glm <- stats::glm
  local_mocked_bindings(glm = function(formula, data, ...) {
    if (nrow(data) == 67 && length(all.vars(formula)) == 3L) stop("controlled missing hybrid model")
    # Preserve glm's lazy data-column evaluation (notably weights=case.weights).
    call <- match.call()
    call[[1]] <- glm
    eval(call, parent.frame())
  }, .package = "stats")
  folder <- tempfile("ccv-hybrid-partial-"); dir.create(folder)
  previous <- getwd()
  on.exit({setwd(previous); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  for (algorithms in list("GLM", c("GLM", "RF"))) {
    checked <- ccv.hybrid.check(fixture, algorithms, paste0("partial-", length(algorithms)))
    fields <- c("predictions","validation","importance","status","weights")
    expect_identical(checked$sdms$sdm.z[fields],sdm.reference[fields])
    for (species in c("esm.z", "esm.a")) {
      expect_equal(nrow(checked$captured[[species]]$failures), 3)
      if (length(algorithms) == 1) {
        expect_true(all(is.na(checked$result$singleSpecies.evaluationSites.ensemblePredictions[species, , 2])))
        expect_true(all(is.na(checked$result$singleSpecies.ensembleEvaluationScore[, species, 2])))
      } else expect_true(all(is.finite(checked$result$singleSpecies.evaluationSites.ensemblePredictions[species, seq_len(sum(!fixture$folds[,2])), 2])))
    }
  }
})

test_that("hybrid unsupported ESM choices and parallel requests fail before SDM execution", {
  fixture <- ccv.hybrid.fixture()
  local_mocked_bindings(.ecospat.ccv.sdm.ensemble=function(...)stop("unexpected native SDM execution"),
    .package="ecospat")
  folder <- tempfile("ccv-hybrid-unsupported-"); dir.create(folder)
  previous <- getwd()
  on.exit({setwd(previous); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  for (parallel in c(FALSE, TRUE)) expect_error(ecospat:::ecospat.CCV.modeling(
    fixture$y, fixture$x, fixture$xy, DataSplitTable = fixture$folds,
    minNbPredictors = 7, ESM = "YES", models.esm = if (parallel) "GLM" else "CTA",
    parallel = parallel, modeling.id = paste0("unsupported-", parallel)),
    "sequential")
})
