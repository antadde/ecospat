# Controlled CCV adapter inputs: five predictors, ten pairs, no engine fitting.
p11.contribution <- function(weights, evaluations, algorithms = "GLM",
                             pair.order = 1:10, route = "ALL") {
  predictors <- as.data.frame(setNames(lapply(1:5, function(j) (1:20) / j), letters[1:5]))
  response <- data.frame(sp = rep(0:1, 10))
  pairs <- combn(names(predictors), 2)
  colnames(pairs) <- as.character(1:10)
  pairs <- pairs[, pair.order, drop = FALSE]
  folds <- matrix(c(rep(TRUE, 16), rep(FALSE, 4)), 20, 1,
    dimnames = list(rownames(predictors), "fold1"))
  local_mocked_bindings(ecospat.ESM.Modeling = function(data, models, ...) {
    list(data = data, models = models, pairs = pairs)
  }, ecospat.ESM.EnsembleModeling = function(...) {
    technique <- if(length(algorithms) > 1) "EF" else algorithms
    prediction <- setNames(data.frame(rep(500, 20)), paste0("RUN1_", technique, "_ESM"))
    list(weights = weights, bivariate.evaluations = evaluations,
      ESM.fit = prediction, ESM.evaluations = data.frame(RUN = "RUN1",
        technique = technique, Kappa = .4, TSS = .5, AUC = .8))
  }, .package = "ecospat")
  folder <- tempfile("ccv-contributions-"); dir.create(folder)
  old <- getwd()
  on.exit({setwd(old); unlink(folder, recursive = TRUE)}, add = TRUE)
  setwd(folder)
  result <- ecospat.CCV.modeling(response, predictors, data.frame(x = 1:20, y = 1:20),
    DataSplitTable = folds, ESM = route, minNbPredictors = 3,
    models.esm = algorithms, modeling.id = "contribution", VarImport = 0)
  result$singleSpecies.ensembleVariableImportance[, 1, 1]
}

p11.evaluations <- function(values, algorithm = "GLM") {
  data.frame(pair.id = rep(1:10, 2), RUN = rep(c("fold1", "Full"), each = 10),
    calibration = 1, validation = c(values, rep(NA_real_, 10)), algorithm = algorithm)
}

p11.keys <- function(algorithm = "GLM") paste0(algorithm, ".ESM.BIOMOD.", 1:10)

test_that("CCV restores a genuinely threshold-excluded eighth pair as zero", {
  scores <- rep(.8, 10); scores[8] <- .49
  weights <- setNames(scores, p11.keys())[-8]
  # Pair 8 is (c,d). Four-pair means: .8,.8,.6,.6,.8; range .2.
  expected <- c(a = 1, b = 1, c = 0, d = 0, e = 1)
  expect_identical(p11.contribution(weights, p11.evaluations(scores)), expected)
  expect_identical(p11.contribution(weights, p11.evaluations(scores), route = "YES"), expected)
  scores[8] <- .5 # The cutoff is exclusive, including an exact threshold tie.
  expect_identical(p11.contribution(weights, p11.evaluations(scores)), expected)
})

test_that("CCV does not fabricate missing failed or undefined member weights", {
  scores <- rep(.8, 10); scores[8] <- .49
  weights <- setNames(scores, p11.keys())[-8]
  failed <- p11.evaluations(scores)
  failed$calibration[failed$pair.id == 8 & failed$RUN == "Full"] <- NA_real_
  undefined <- p11.evaluations(scores)
  undefined$validation[undefined$pair.id == 8] <- NA_real_
  above <- p11.evaluations(rep(.8, 10))
  for(evaluations in list(failed, undefined, above, NULL)) {
    actual <- p11.contribution(weights, evaluations)
    expect_identical(actual, setNames(rep(NA_real_, 5), letters[1:5]))
    expect_false(any(is.nan(actual)))
  }
  # An explicitly unavailable stored weight must not be overwritten by a zero.
  explicit <- setNames(scores, p11.keys()); explicit[8] <- NA_real_
  expect_identical(p11.contribution(explicit, p11.evaluations(scores)),
    setNames(rep(NA_real_, 5), letters[1:5]))
})

test_that("CCV returns real NA for an undefined normalization range", {
  actual <- p11.contribution(setNames(rep(.8, 10), p11.keys()), p11.evaluations(rep(.8, 10)))
  expect_identical(actual, setNames(rep(NA_real_, 5), letters[1:5]))
  expect_false(any(is.nan(actual)))
})

test_that("CCV aligns mixed contributions by original pairs and algorithm names", {
  glm <- rep(.8, 10); glm[8] <- 0
  rf <- .6 + (1:10) / 100
  weights <- c(setNames(glm, p11.keys()), setNames(rf, p11.keys("RF")))
  evaluations <- rbind(p11.evaluations(replace(glm, 8, .49)), p11.evaluations(rf, "RF"))
  # Independently enumerate each variable's four pair indices, across both algorithms.
  groups <- list(c(1,2,3,4), c(1,5,6,7), c(2,5,8,9), c(3,6,8,10), c(4,7,9,10))
  means <- vapply(groups, function(i) sum(c(glm[i], rf[i])) / 8, numeric(1))
  expected <- setNames(round((means - min(means)) / (max(means) - min(means)), 2), letters[1:5])
  order <- c(8,2,10,1,9,3,7,4,6,5)
  expect_identical(p11.contribution(rev(weights), evaluations, c("RF", "GLM"), order), expected)
  missing <- weights[names(weights) != p11.keys()[8]]
  expect_identical(p11.contribution(rev(missing), evaluations, c("GLM", "RF"), order), expected)
})

test_that("CCV preserves the historical statistic with complete finite weights", {
  values <- .6 + (1:10) / 100
  # Pair means .625,.6475,.66,.6675,.675 give these exact normalized values.
  expect_equal(p11.contribution(setNames(values, p11.keys()), p11.evaluations(values)),
    c(a = 0, b = .45, c = .7, d = .85, e = 1), tolerance = 0)
})
