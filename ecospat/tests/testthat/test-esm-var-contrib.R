contribution_example <- function(algorithms = "GLM") {
  predictors <- data.frame(a = 1:4, b = 4:1, c = 1)
  pairs <- combn(names(predictors), 2)
  colnames(pairs) <- as.character(1:3)
  weights <- unlist(lapply(algorithms, function(a)
    setNames(c(1, 2, 3), paste0(a, ".ESM.BIOMOD.", colnames(pairs)))))
  list(modeling = list(backend = "native", models = algorithms,
                      data = list(predictors = predictors), pairs = pairs),
       ensemble = list(weights = weights, ESM.evaluations = data.frame(technique = algorithms),
         weights.EF = if (length(algorithms) > 1) data.frame(algorithm = algorithms, x = seq_along(algorithms))))
}

test_that("pair-weight contributions preserve the historical ratios for all engines", {
  for (algorithm in c("GLM", "GAM", "RF", "GBM")) {
    x <- contribution_example(algorithm)
    expected <- data.frame(c(.5, 1, 2.5), row.names = c("a", "b", "c"))
    names(expected) <- algorithm
    expect_identical(ecospat.ESM.VarContrib(x$modeling, x$ensemble), expected)
    x$ensemble$weights <- rev(x$ensemble$weights)
    expect_identical(ecospat.ESM.VarContrib(x$modeling, x$ensemble), expected)
    x$ensemble$weights[] <- 1
    expect_equal(ecospat.ESM.VarContrib(x$modeling, x$ensemble)[[algorithm]], rep(1, 3))
  }
})

test_that("mixed contributions match algorithm weights by name", {
  x <- contribution_example(c("RF", "GLM", "GAM", "GBM"))
  x$ensemble$weights[startsWith(names(x$ensemble$weights), "RF.")] <- c(3, 2, 1)
  expected <- data.frame(RF = c(2.5, 1, .5), GLM = c(.5, 1, 2.5),
    GAM = c(.5, 1, 2.5), GBM = c(.5, 1, 2.5), EF = c(.7, 1, 2.3), row.names = c("a", "b", "c"))
  expect_equal(ecospat.ESM.VarContrib(x$modeling, x$ensemble), expected)
  x$ensemble$weights <- rev(x$ensemble$weights)
  x$ensemble$weights.EF <- x$ensemble$weights.EF[4:1, ]
  expect_equal(ecospat.ESM.VarContrib(x$modeling, x$ensemble), expected)
  x$modeling$models <- rev(x$modeling$models)
  x$modeling$data$predictors <- x$modeling$data$predictors[c("c", "a", "b")]
  expect_equal(ecospat.ESM.VarContrib(x$modeling, x$ensemble),
    expected[c("c", "a", "b"), c("GBM", "GAM", "GLM", "RF", "EF")])
  x$ensemble$weights.EF <- NULL
  x$ensemble$ESM.evaluations$technique <- "GLM"
  expect_equal(ecospat.ESM.VarContrib(x$modeling, x$ensemble), expected[c("c", "a", "b"), "GLM", drop = FALSE])
})

test_that("original pair identities determine native membership including unavailable members", {
  x <- contribution_example("RF")
  x$modeling$data$predictors$d <- 5:8
  x$modeling$pairs <- matrix(c("b", "c", "a", "b", "c", "d"), 2,
    dimnames = list(NULL, c("4", "1", "6")))
  x$ensemble$weights <- c(RF.ESM.BIOMOD.6 = 3, RF.ESM.BIOMOD.4 = 2, RF.ESM.BIOMOD.1 = 1)
  expected <- data.frame(RF = c(.4, .5, 2.5, 2), row.names = c("a", "b", "c", "d"))
  expect_equal(ecospat.ESM.VarContrib(x$modeling, x$ensemble), expected)
  x$modeling$pairs <- x$modeling$pairs[, c("6", "4", "1")]
  expect_equal(ecospat.ESM.VarContrib(x$modeling, x$ensemble), expected)
  x$ensemble$weights <- x$ensemble$weights[names(x$ensemble$weights) != "RF.ESM.BIOMOD.6"]
  warnings <- capture_warnings(partial <- ecospat.ESM.VarContrib(x$modeling, x$ensemble))
  expect_length(warnings, 1)
  expect_true(is.na(partial["d", "RF"]))
})

test_that("historical zero-weight counts differ from excluded single-algorithm members", {
  x <- contribution_example()
  x$ensemble$weights["GLM.ESM.BIOMOD.3"] <- 0
  expect_warning(zero <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: a")
  expect_equal(zero$GLM, c(NA, .25, 1))
  x$ensemble$weights <- c(GLM.ESM.BIOMOD.1 = 0, GLM.ESM.BIOMOD.2 = 0, GLM.ESM.BIOMOD.3 = 3)
  expect_warning(true.zero <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: b, c")
  expect_equal(true.zero$GLM, c(0, NA, NA))
  # Single-algorithm ensemble modeling removes excluded weights before this call.
  x$ensemble$weights <- c(GLM.ESM.BIOMOD.1 = 1, GLM.ESM.BIOMOD.2 = 2)
  expect_warning(excluded <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: a")
  expect_equal(excluded$GLM, c(NA, .5, 2))
  for (weight in c(NA, NaN, Inf)) {
    x$ensemble$weights["GLM.ESM.BIOMOD.3"] <- weight
    warnings <- capture_warnings(result <- ecospat.ESM.VarContrib(x$modeling, x$ensemble))
    expect_length(warnings, 1)
    expect_match(warnings, "GLM: a, b, c")
    expect_true(all(is.na(result)))
  }
  x$ensemble$weights <- c(GLM.ESM.BIOMOD.1 = 1e308, GLM.ESM.BIOMOD.2 = 1e308, GLM.ESM.BIOMOD.3 = 1e-308)
  expect_warning(overflow <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: a")
  expect_equal(overflow$GLM, c(NA, .5, .5))
  x$ensemble$weights <- numeric()
  expect_warning(empty <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: a, b, c")
  expect_identical(dim(empty), c(3L, 1L))
  expect_true(all(is.na(empty)))
  x$modeling$pairs <- x$modeling$pairs[, "1", drop = FALSE]
  x$ensemble$weights <- c(GLM.ESM.BIOMOD.1 = 1)
  expect_warning(single <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: a, b, c")
  expect_true(all(is.na(single)))
})

test_that("mixed contributions retain zero counts and historical EF aggregation", {
  x <- contribution_example(c("GLM", "RF"))
  x$ensemble$weights["GLM.ESM.BIOMOD.3"] <- 0
  x$ensemble$weights[startsWith(names(x$ensemble$weights), "RF.")] <- c(3, 2, 1)
  expect_warning(result <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: a")
  expect_equal(result$GLM, c(NA, .25, 1))
  expect_equal(result$EF, c(2.5, .75, 2 / 3))
  x$ensemble$weights.EF$x[2] <- 0
  expect_warning(zero <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: a")
  expect_equal(zero$EF, c(NA, .25, 1))
  x$ensemble$weights.EF$x[2] <- 2
  x$ensemble$weights <- x$ensemble$weights[names(x$ensemble$weights) != "GLM.ESM.BIOMOD.3"]
  expect_warning(missing <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "GLM: a, b, c")
  expect_true(all(is.na(missing$GLM)))
  expect_equal(missing$EF, missing$RF)
  x$ensemble$weights[] <- 0
  warnings <- capture_warnings(undefined <- ecospat.ESM.VarContrib(x$modeling, x$ensemble))
  expect_length(warnings, 2)
  expect_true(all(is.na(undefined)))
  x$ensemble$weights <- contribution_example(c("GLM", "RF"))$ensemble$weights
  for (weight in c(0, NA, Inf)) {
    x$ensemble$weights.EF$x <- weight
    expect_warning(no.weights <- ecospat.ESM.VarContrib(x$modeling, x$ensemble), "Undefined EF contributions")
    expect_true(all(is.na(no.weights$EF)))
  }
  x$ensemble$weights.EF$x <- c(1, -1)
  expect_error(ecospat.ESM.VarContrib(x$modeling, x$ensemble), "negative")
})

test_that("incomplete mixed pair coverage remains undefined", {
  x <- contribution_example(c("GLM", "RF"))
  x$modeling$pairs <- x$modeling$pairs[, c("3", "1"), drop = FALSE]
  x$ensemble$weights <- x$ensemble$weights[!grepl("BIOMOD[.]2$", names(x$ensemble$weights))]
  warnings <- capture_warnings(result <- ecospat.ESM.VarContrib(x$modeling, x$ensemble))
  expect_length(warnings, 2)
  expect_true(all(is.na(result)))
  expect_identical(names(result), c("GLM", "RF", "EF"))
})

test_that("contributions preserve RNG state and ordinary persistence", {
  x <- contribution_example()
  set.seed(139)
  before <- .Random.seed
  first <- ecospat.ESM.VarContrib(x$modeling, x$ensemble)
  expect_identical(.Random.seed, before)
  expect_identical(ecospat.ESM.VarContrib(x$modeling, x$ensemble), first)
  expect_identical(.Random.seed, before)
  path <- tempfile("ecospat-contributions-", fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(first, path)
  expect_identical(readRDS(path), first)
  expect_identical(dim(first), c(3L, 1L))
  expect_identical(rownames(first), c("a", "b", "c"))
  expect_identical(names(first), "GLM")
})

test_that("ambiguous model identities are rejected", {
  x <- contribution_example()
  names(x$ensemble$weights)[2] <- names(x$ensemble$weights)[1]
  expect_error(ecospat.ESM.VarContrib(x$modeling, x$ensemble), "unique model identities")
  x$ensemble$weights <- c(GLM.ESM.BIOMOD.9 = 1)
  expect_error(ecospat.ESM.VarContrib(x$modeling, x$ensemble), "No predictor-pair mapping")
})

test_that("retired contribution inputs fail early without side effects", {
  x <- contribution_example()
  if (!methods::isClass("ecospatRetiredContribution"))
    methods::setClass("ecospatRetiredContribution", slots = c(value = "character"))
  retired <- methods::new("ecospatRetiredContribution", value = "legacy")
  path <- tempfile("ecospat-contribution-rejection-")
  dir.create(path)
  on.exit(unlink(path, recursive = TRUE), add = TRUE)
  original <- getwd()
  on.exit(setwd(original), add = TRUE)
  setwd(path)
  set.seed(1753)
  seed <- .Random.seed
  unchanged <- x
  legacy <- x$modeling
  legacy$backend <- NULL
  for (bad in list(retired, legacy, NULL, "legacy")) {
    expect_error(ecospat.ESM.VarContrib(bad, stop("ensemble forced")),
                 "requires native modeling and ensemble output lists")
    expect_identical(.Random.seed, seed)
    expect_identical(list.files(all.files = TRUE, no.. = TRUE), character())
    expect_identical(normalizePath(getwd(), winslash = "/", mustWork = TRUE),
                     normalizePath(path, winslash = "/", mustWork = TRUE))
  }
  expect_error(ecospat.ESM.VarContrib(x$modeling, retired), "legacy S4/biomod2")
  expect_identical(x, unchanged)
  expect_identical(.Random.seed, seed)
  expect_identical(names(formals(ecospat.ESM.VarContrib)),
                   c("ESM.modeling.output", "ESM_EF.output"))
})
