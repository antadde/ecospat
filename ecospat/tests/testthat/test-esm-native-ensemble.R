test_that("six native bivariate GLMs follow independent AUC-weighted arithmetic", {
  data("ecospat_test_niche_inv", package = "ecospat")
  absences <- which(ecospat_test_niche_inv$species_occ == 0)
  presences <- which(ecospat_test_niche_inv$species_occ == 1)
  rows <- sort(c(absences[round(seq(1, length(absences), length.out = 60))],
                 presences[round(seq(1, length(presences), length.out = 30))]))
  example <- ecospat_test_niche_inv[rows, ]
  data <- list(response = example$species_occ,
               predictors = example[c("aetpet", "gdd", "p", "pet")], species = "native_ensemble")
  folds <- matrix(TRUE, nrow(example), 2,
                   dimnames = list(rownames(example), c("_RUN1", "_RUN2")))
  folds[which(data$response == 0)[seq(3, 60, 3)], 1] <- FALSE
  folds[which(data$response == 1)[seq(2, 30, 2)], 1] <- FALSE
  folds[which(data$response == 0)[seq(4, 60, 4)], 2] <- FALSE
  folds[which(data$response == 1)[seq(3, 30, 3)], 2] <- FALSE
  folder <- tempfile("ecospat-glm-ensemble-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  # Some quadratic fits reach boundary probabilities on this subset.
  native.warnings <- capture_warnings(native.models <- ecospat.ESM.Modeling(data,
    DataSplitTable = folds, models = "GLM", weighting.score = "AUC",
    modeling.id = "native", outdir = file.path(folder, "native")))
  expect_identical(unique(native.warnings), "glm.fit: fitted probabilities numerically 0 or 1 occurred")
  native <- ecospat.ESM.EnsembleModeling(native.models, pooled.evaluation = FALSE)
  expect_length(native.models$mymodels, 6L)

  members <- do.call(cbind, lapply(native.models$predictions, function(x) round(x[, "Full"] * 1000)))
  # Each site's expected ensemble is the sum of weighted members divided by total weight.
  expected <- rowSums(sweep(members, 2, native$weights, "*")) / sum(native$weights)
  expect_equal(native$ESM.fit$Full_GLM_ESM, unname(round(expected)))
  query <- data$predictors[seq(1, 90, 9), ]
  projection <- ecospat.ESM.EnsembleProjection(
    ecospat.ESM.Projection(native.models, query, name.env = "query"), native)
  expect_identical(rownames(projection), rownames(query))

  pooled <- ecospat.ESM.EnsembleEvaluation(native.models, native, metrics = "AUC")
  raw.auc <- matrix(NA_real_, 6, 2)
  rounded.auc <- raw.auc
  for (i in 1:6) {
    for (run in 1:2) {
      held.out <- !folds[, run]
      pred <- native.models$predictions[[i]][held.out, run]
      raw.auc[i, run] <- .ecospat.evaluationScores(
        cbind(resp = data$response[held.out], pred = pred), "auc")[1, "AUC"]
      rounded.auc[i, run] <- .ecospat.evaluationScores(
        cbind(resp = data$response[held.out], pred = round(pred * 1000) / 1000), "auc")[1, "AUC"]
    }
  }
  raw.weights <- rowMeans(raw.auc)
  raw.members <- do.call(cbind, lapply(native.models$predictions, function(x) x[, "Full"] * 1000))
  raw.ensemble <- rowSums(sweep(raw.members, 2, raw.weights, "*")) / sum(raw.weights)
  message("Validation AUCs by pair: ", paste(apply(round(rounded.auc, 3), 1, paste, collapse = "/"), collapse = "; "))
  message("Raw validation AUCs by pair: ", paste(apply(round(raw.auc, 6), 1, paste, collapse = "/"), collapse = "; "))
  message("Maximum AUC change from member rounding: ", max(abs(raw.auc - rounded.auc)),
          "; maximum weight change from all rounding stages: ", max(abs(raw.weights - native$weights)),
          "; full-ensemble change without rounding: ", max(abs(raw.ensemble - expected)),
          "; rounded output change: ", max(abs(round(raw.ensemble) - round(expected))))
  message("Pair weights: ", paste(names(native$weights), native$weights, collapse = "; "))
  reordered <- native.models
  reordered$predictions <- rev(reordered$predictions)
  expect_equal(ecospat.ESM.EnsembleModeling(reordered, pooled.evaluation = FALSE)$ESM.fit, native$ESM.fit)
  selected <- native.models
  ids <- c("6", "2", "4")
  selected$pairs <- selected$pairs[, ids, drop = FALSE]
  selected$predictions <- selected$predictions[ids]
  subset <- ecospat.ESM.EnsembleModeling(selected, pooled.evaluation = FALSE)
  expect_equal(subset$weights, native$weights[paste0("GLM.ESM.BIOMOD.", ids)])
  selected.members <- members[, as.integer(ids), drop = FALSE]
  expect_equal(subset$ESM.fit$Full_GLM_ESM,
    unname(round(rowSums(sweep(selected.members, 2, subset$weights, "*")) / sum(subset$weights))))
  single <- native.models
  single$pairs <- single$pairs[, "2", drop = FALSE]
  single$predictions <- single$predictions["2"]
  one <- ecospat.ESM.EnsembleModeling(single, pooled.evaluation = FALSE)
  expect_equal(one$ESM.fit$Full_GLM_ESM, unname(round(single$predictions[["2"]][, "Full"] * 1000)))
  one.run <- native.models
  one.run$NbRunEval <- 1L
  one.run$calib.lines <- one.run$calib.lines[, c(1, 3), drop = FALSE]
  one.run$predictions <- lapply(one.run$predictions, function(x) x[, c(1, 3), drop = FALSE])
  one.run.ensemble <- ecospat.ESM.EnsembleModeling(one.run, pooled.evaluation = FALSE)
  expect_identical(dim(one.run.ensemble$ESM.fit), c(90L, 3L))
  expect_equal(unname(ecospat.ESM.EnsembleEvaluation(one.run, one.run.ensemble, metrics = "AUC")$ESM.fit[, "resp"]),
               data$response[!folds[, 1]])
  cutoff <- min(native$weights)
  expect_warning(filtered <- ecospat.ESM.EnsembleModeling(native.models, threshold = cutoff, pooled.evaluation = FALSE),
                  "excluded by the AUC threshold")
  expect_named(filtered$weights, names(native$weights)[native$weights > cutoff])
  invalid <- native.models
  invalid$calib.lines[data$response == 1, 1] <- TRUE
  warnings <- capture_warnings(available <- ecospat.ESM.EnsembleModeling(invalid))
  expect_true(any(grepl("undefined AUC.*reduced evaluation coverage", warnings)))
  expect_true(all(is.na(subset(available$bivariate.evaluations, RUN == "_RUN1")$validation)))
  expect_equal(unname(available$weights), round(rounded.auc[, 2], 3))
  expect_true(all(is.na(subset(available$ESM.evaluations, RUN == "RUN1")$AUC)))
  expect_error(ecospat.ESM.EnsembleModeling(native.models, "unsupported"), "weighting")
  expect_error(ecospat.ESM.EnsembleModeling(native.models, "AUC", threshold = 1), "No bivariate GLMs")
  pooled.members <- ecospat.ESM.EnsembleEvaluation(native.models, native, EachSmallModels = TRUE)
  expect_named(pooled.members,c("ESM.evaluations","ESM.fit","ESM.evaluations.bivariate.models","ESM.fit.bivariate.models"))

})

test_that("native ensembles retain independent perfect-score arithmetic and saved outputs", {
  withr::local_preserve_seed()
  work <- tempfile("esm-native-ensemble-");dir.create(work)
  on.exit(unlink(work,recursive=TRUE),add=TRUE)
  for(algorithms in list("GLM",c("GBM","RF","GLM","GAM"))) {
    folder <- file.path(work,paste(algorithms,collapse="-"));dir.create(folder)
    m <- b1.fixture(folder,algorithms)
    original <- m
    set.seed(752);rng <- .Random.seed;previous <- getwd()
    expect_no_warning(e <- ecospat::ecospat.ESM.EnsembleModeling(m))
    expect_identical(.Random.seed,rng)
    expect_identical(getwd(),previous)
    expect_identical(m,original)
    expect_named(e,c("species","ESM.fit","ESM.evaluations","weights",
      if(length(algorithms)>1L) "weights.EF","failed","bivariate.evaluations","pooled.evaluation"))
    keys <- unlist(lapply(algorithms,function(a)paste0(a,".ESM.BIOMOD.",c("6","2"))))
    expect_identical(e$weights,setNames(rep(1,length(keys)),keys))
    # Perfect ordering gives AUC=1 and unit raw member/algorithm scores.
    for(a in algorithms) {
      expect_identical(e$ESM.fit[[paste0("Full_",a,"_ESM")]],rep(c(100,200,700,900),2))
      expect_identical(e$ESM.fit[[paste0("RUN1_",a,"_ESM")]],rep(c(100,200,700,900),2))
    }
    if(length(algorithms)>1L) {
      expect_identical(as.character(e$weights.EF[,1]),algorithms)
      expect_equal(e$weights.EF[,2],rep(1,length(algorithms)))
      expect_identical(e$ESM.fit$RUN2_EF_ESM,rep(c(100,200,700,900),2))
      expect_false("Full_EF_ESM" %in% names(e$ESM.fit))
    }
    expect_true(all(e$ESM.evaluations$AUC == 1))
    expect_setequal(e$ESM.evaluations$RUN,c("RUN1","RUN2"))
    expect_true(all(is.na(e$bivariate.evaluations$validation[e$bivariate.evaluations$RUN == "Full"])))
    expect_true(all(e$bivariate.evaluations$calibration == 1))
    file <- "ESM_EnsembleModeling...AUC.0.5.partial-ensemble.out"
    expect_identical(list.files(folder),file)
    saved <- new.env(parent=emptyenv());objects <- load(file.path(folder,file),saved)
    expect_identical(objects,"output")
    expect_identical(saved$output,e)
  }
})
