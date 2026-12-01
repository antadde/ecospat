# Deterministic native output fixtures shared with partial-ensemble tests; no engine is fitted.
b2.predict <- function(object, newdata, type, ...) {
  if (isTRUE(object$broken)) stop("controlled prediction error")
  p <- if (!is.null(object$output)) object$output else .1 + .1 * (newdata$a > 4)
  if (length(p) == 1L) p <- rep(p, nrow(newdata))
  if (inherits(object, "randomForest")) cbind("0" = 1 - p, "1" = p) else p
}
b2.models <- function(folder, algorithms = c("RF", "GLM")) {
  m <- b1.fixture(folder, algorithms)
  for (key in names(m$mymodels)) {
    m$mymodels[[key]]$Full$n.trees <- 10L
    m$mymodels[[key]]$Full$n.trees_optim <- 7L
    m$mymodels[[key]]$Full$output <- if (endsWith(key, "6")) .25 else .75
  }
  m
}
b2.project <- function(m, e, name = "b2") {
  p <- suppressWarnings(ecospat.ESM.Projection(m, m$data$predictors[, c("d", "b", "a", "c")], name.env = name))
  ecospat.ESM.EnsembleProjection(p, e)
}

test_that("partial validation and Full failures deploy exactly B1's surviving members", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  for (algorithms in list("GLM", "GAM", "RF", "GBM", c("RF", "GLM", "GBM", "GAM"))) {
    m <- b2.models(folder, algorithms)
    m <- b1.failure(m, algorithms[1], "6", "fold_b")
    e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
    out <- b2.project(m, e)
    expect_equal(unname(as.matrix(out)), matrix(500, 8, length(algorithms) + (length(algorithms) > 1)))
    expect_identical(rownames(out), rownames(m$data$predictors))
    expect_identical(names(out), c(algorithms, if (length(algorithms) > 1) "EF"))
  }
  for (stage in c("fitting", "prediction")) {
    m <- b1.failure(b2.models(folder), "GLM", "6", "Full", stage)
    e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
    expect_false("GLM.ESM.BIOMOD.6" %in% names(e$weights))
    out <- b2.project(m, e)
    expect_equal(out$GLM, rep(750, 8))
    expect_equal(out$RF, rep(500, 8))
    expect_equal(out$EF, rep(625, 8))
    file <- file.path(folder, "partial.rds")
    saveRDS(list(m = m, e = e), file)
    restored <- readRDS(file)
    expect_identical(b2.project(restored$m, restored$e), out)
  }
  m <- b2.models(folder)
  for (run in c("fold_b", "fold_a", "Full")) m <- b1.failure(m, "GLM", "6", run)
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_equal(b2.project(m, e)$GLM, rep(750, 8))
  for (pair in c("6", "2")) for (run in c("fold_b", "fold_a", "Full"))
    m <- b1.failure(m, "GLM", pair, run)
  expect_error(suppressWarnings(ecospat.ESM.EnsembleModeling(m)), "No bivariate GLMs")
})

test_that("selected models cannot silently disappear or produce invalid deployment values", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b2.models(folder); e <- ecospat.ESM.EnsembleModeling(m)
  for (bad in list(NULL, list(corrupt = TRUE), structure(list(broken = TRUE, converged = TRUE), class = "glm"),
                  structure(list(output = c(.1, .2), converged = TRUE), class = "glm"),
                  structure(list(output = Inf, converged = TRUE), class = "glm"),
                  structure(list(output = NA_real_, converged = TRUE), class = "glm"),
                  structure(list(output = NaN, converged = TRUE), class = "glm"),
                  structure(1, class = "glm"),
                  structure(list(output = 1.1, converged = TRUE), class = "glm"))) {
    altered <- m; altered$mymodels$GLM.6["Full"] <- list(bad)
    expect_error(b2.project(altered, e), "GLM pair 6")
    excluded <- e; excluded$weights["GLM.ESM.BIOMOD.6"] <- 0
    expect_equal(b2.project(altered, excluded)$GLM, rep(750, 8))
  }
  p <- ecospat.ESM.Projection(m, m$data$predictors)
  p$member.predictions <- NULL # Exercise historical file validation.
  expected <- ecospat.ESM.EnsembleProjection(p, e)
  metadata <- file.path(folder, "projection.rds")
  saveRDS(p, metadata)
  expect_identical(ecospat.ESM.EnsembleProjection(readRDS(metadata), e), expected)
  legacy.style <- p; attr(legacy.style, "native.projection") <- NULL
  expect_identical(ecospat.ESM.EnsembleProjection(legacy.style, e), expected)
  selected <- grep("GLM.ESM.BIOMOD.6", p$pred.biva, fixed = TRUE)
  file <- p$pred.biva[selected]
  unlink(file)
  expect_false(file.exists(file))
  expect_error(ecospat.ESM.EnsembleProjection(p, e), "GLM pair 6.*missing")
  excluded <- e; excluded$weights["GLM.ESM.BIOMOD.6"] <- 0
  expect_equal(ecospat.ESM.EnsembleProjection(p, excluded)$GLM, rep(750, 8))
  for (bad in list(rep(250, 7), rep(NA_real_, 8), rep(1001, 8), rep(Inf, 8))) {
    map <- bad; names(map) <- rownames(m$data$predictors)[seq_along(map)]; save(map, file = file)
    expect_error(ecospat.ESM.EnsembleProjection(p, e), "GLM pair 6")
  }
  writeLines("corrupt", file)
  expect_error(suppressWarnings(ecospat.ESM.EnsembleProjection(p, e)), "GLM pair 6")
  expect_equal(ecospat.ESM.EnsembleProjection(p, excluded)$GLM, rep(750, 8))
})

test_that("named weights, selected algorithms and singleton observations retain identities", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b2.models(folder); e <- ecospat.ESM.EnsembleModeling(m)
  e$weights[] <- c(1, 3, 3, 1)
  e$weights <- rev(e$weights)
  e$weights.EF <- data.frame(algorithm = c("GLM", "RF"), weight = c(3, 1))
  p <- ecospat.ESM.Projection(m, m$data$predictors[1, c("d", "c", "b", "a"), drop = FALSE], models = c("GLM", "RF"))
  out <- ecospat.ESM.EnsembleProjection(p, e)
  expect_equal(out$GLM, 375); expect_equal(out$RF, 625); expect_equal(out$EF, 437.5)
  expect_identical(rownames(out), rownames(m$data$predictors)[1])
  e$weights.EF <- NULL
  e$ESM.evaluations <- subset(e$ESM.evaluations, technique == "GLM")
  expect_named(ecospat.ESM.EnsembleProjection(p, e), "GLM")
  expect_error(ecospat.ESM.EnsembleProjection(p, e, "RF"), "selected")
})

test_that("raster selected sources preserve spatial masking and fail on absent resources", {
  skip_if_not_installed("terra")
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b1.failure(b2.models(folder), "GLM", "6", "Full")
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  grid <- terra::rast(nrows = 2, ncols = 4, nlyrs = 4, xmin = 0, xmax = 4, ymin = 0, ymax = 2)
  terra::values(grid) <- as.matrix(m$data$predictors)
  names(grid) <- names(m$data$predictors)
  p <- suppressWarnings(ecospat.ESM.Projection(m, grid[[c("d", "b", "a", "c")]], "raster"))
  out <- ecospat.ESM.EnsembleProjection(p, e)
  expect_equal(unname(terra::values(out)), unname(as.matrix(b2.project(m, e))), tolerance = 1e-10)
  terra::values(grid[["d"]])[1] <- NA_real_
  p <- suppressWarnings(ecospat.ESM.Projection(m, grid, "masked"))
  out <- ecospat.ESM.EnsembleProjection(p, e)
  expect_equal(terra::values(out)[1, ], c(RF = 750, GLM = 750, EF = 750))
  p$member.predictions <- NULL # Exercise historical file validation.
  required <- grep("GLM.ESM.BIOMOD.2", p$pred.biva, fixed = TRUE)
  file <- p$pred.biva[required]; unlink(file)
  expect_false(file.exists(file))
  expect_error(ecospat.ESM.EnsembleProjection(p, e), "GLM pair 2.*missing")
  original <- terra::rast(grid[[1]])
  terra::values(original) <- 1001
  terra::writeRaster(original, file)
  expect_error(ecospat.ESM.EnsembleProjection(p, e), "GLM pair 2.*invalid raster")
  unlink(file)
  expect_false(file.exists(file))
  wrong <- terra::rast(nrows = 1, ncols = 1); terra::values(wrong) <- 750
  terra::writeRaster(wrong, file)
  expect_error(ecospat.ESM.EnsembleProjection(p, e), "GLM pair 2.*geometry")
})

test_that("partial outputs integrate with pooling and historical contributions", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  m <- b1.failure(b2.models(folder), "GLM", "6", "fold_b")
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  pooled <- ecospat.ESM.EnsembleEvaluation(m, e)
  expect_identical(rownames(pooled$ESM.fit), rownames(m$data$predictors))
  expect_equal(unname(pooled$ESM.fit[, -1]), matrix(rep(c(.1, .2, .7, .9), 6), 8, 3))
  expect_true(all(pooled$ESM.evaluations[, "AUC"] == 1))
  # A wholly unavailable held-out run must not borrow the Full/training values.
  for (pair in c("6", "2")) m <- b1.failure(m, "GLM", pair, "fold_b")
  missing <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  incomplete <- suppressWarnings(ecospat.ESM.EnsembleEvaluation(m, missing, metrics = "AUC"))
  expect_true(all(is.na(incomplete$ESM.fit[5:8, "Fit_GLM"])))
  expect_equal(incomplete$ESM.fit[1:4, "Fit_GLM"], setNames(c(.1, .2, .7, .9), rownames(m$data$predictors)[1:4]))
  # Failed Full is unavailable, not a historical evaluated zero entry.
  m <- b1.failure(m, "GLM", "6", "Full")
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  contribution <- suppressWarnings(ecospat.ESM.VarContrib(m, e))
  expect_true(all(is.na(contribution$GLM)))
  expect_identical(rownames(contribution), names(m$data$predictors))
})

test_that("modeling to deployment recovers individual failures without replacement fits", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  data <- b1.fixture(folder)$data
  folds <- b1.fixture(folder)$calib.lines[, 1:2]
  for (scenario in c("validation", "Full-fit", "Full-prediction", "pair", "algorithm")) {
    calls <- c(GLM = 0L, RF = 0L)
    engine <- function(algorithm) function(...) {
      calls[algorithm] <<- calls[algorithm] + 1L
      index <- calls[[algorithm]]
      failed <- algorithm == "GLM" && switch(scenario, validation = index == 1L,
        `Full-fit` = index == 3L, `Full-prediction` = FALSE, pair = index <= 3L, algorithm = TRUE)
      if (failed) stop("controlled fitting failure")
      structure(list(algorithm = algorithm, index = index, converged = TRUE),
                class = if (algorithm == "GLM") "glm" else "randomForest")
    }
    local_mocked_bindings(glm = engine("GLM"), predict = function(object, newdata, ...) {
      if (scenario == "Full-prediction" && object$algorithm == "GLM" && object$index == 3L)
        stop("controlled prediction failure")
      p <- rep(c(.1, .2, .7, .9), length.out = nrow(newdata))
      if (object$algorithm == "RF") cbind("0" = 1 - p, "1" = p) else p
    }, .package = "stats")
    local_mocked_bindings(randomForest = engine("RF"), .package = "randomForest")
    m <- suppressWarnings(ecospat.ESM.Modeling(data, DataSplitTable = folds,
      models = c("GLM", "RF"), which.biva = c(6L, 2L), weighting.score = "AUC",
      modeling.id = scenario, outdir = folder))
    expect_equal(unname(calls), c(6L, 6L)) # No retries or replacement fits.
    if (scenario == "algorithm") {
      expect_error(suppressWarnings(ecospat.ESM.EnsembleModeling(m)), "No bivariate GLMs")
    } else {
      e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
      out <- b2.project(m, e, scenario)
      expect_equal(out$EF, rep(c(100, 200, 700, 900), 2))
      expect_identical(colnames(m$pairs), c("6", "2"))
      if (scenario != "validation") expect_false("GLM.ESM.BIOMOD.6" %in% names(e$weights))
    }
  }
})

test_that("partial recovery response curves retain values, graphics, cleanup and RNG", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b1.failure(b2.models(folder), "GLM", "6", "Full", "prediction")
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  state <- graphics::par(no.readonly = TRUE)
  before <- list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE)
  set.seed(73); rng <- .Random.seed
  curves <- ecospat.ESM.responsePlot(e, m)
  expect_true(all(vapply(curves, function(x) all(x$EF == 625), logical(1))))
  expect_identical(.Random.seed, rng)
  expect_equal(graphics::par(no.readonly = TRUE), state)
  expect_identical(list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE), before)
  m$mymodels$GLM.2$Full$broken <- TRUE
  expect_error(ecospat.ESM.responsePlot(e, m), "GLM pair 2")
  expect_equal(graphics::par(no.readonly = TRUE), state)
  expect_identical(list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE), before)
})

test_that("corrupt GBM tree metadata and stale successful slots do not bypass failure checks", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b2.models(folder, c("GBM", "GLM"))
  e <- ecospat.ESM.EnsembleModeling(m)
  m$mymodels$GBM.6$Full$n.trees_optim <- list(7L)
  expect_error(b2.project(m, e), "GBM pair 6.*tree count")
  m <- b2.models(folder)
  e <- ecospat.ESM.EnsembleModeling(m)
  failed <- b1.failure(m, "GLM", "6", "Full", "prediction")
  failed$predictions <- m$predictions
  expect_error(b2.project(failed, e), "GLM pair 6.*recorded Full prediction failure")
})

test_that("unused tabular columns cannot invalidate a member projection", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b2.models(folder); e <- ecospat.ESM.EnsembleModeling(m)
  env <- m$data$predictors
  env$unrelated <- NA_character_
  p <- ecospat.ESM.Projection(m, env)
  expect_identical(ecospat.ESM.EnsembleProjection(p, e), b2.project(m, e))
})

test_that("a pair unavailable for every algorithm leaves only the surviving original pair", {
  folder <- tempfile("esm-b2-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b2.models(folder)
  for (algorithm in m$models) for (run in c("fold_b", "fold_a", "Full"))
    m <- b1.failure(m, algorithm, "6", run)
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  expect_named(e$weights, c("RF.ESM.BIOMOD.2", "GLM.ESM.BIOMOD.2"))
  expect_equal(unname(as.matrix(b2.project(m, e))), matrix(750, 8, 3))
})

test_that("tabular pair-specific missingness is validated and normalized per observation", {
  folder <- tempfile("esm-b2-na-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b2.models(folder); e <- ecospat.ESM.EnsembleModeling(m)
  e$weights[] <- c(1, 3, 3, 1) # RF: 625, GLM: 375 when both pairs available.
  e$weights.EF <- data.frame(algorithm = c("GLM", "RF"), weight = c(3, 1))
  env <- m$data$predictors
  env$d[1] <- NA_real_ # Only pair 6 unavailable: pair 2 predicts 750.
  env$a[2] <- NA_real_ # Only pair 2 unavailable: pair 6 predicts 250.
  env$c[3] <- NA_real_ # Both pairs unavailable: no invented prediction.
  p <- ecospat.ESM.Projection(m, env)
  result <- ecospat.ESM.EnsembleProjection(p, e)
  expect_equal(result$RF, c(750, 250, NA, rep(625, 5)))
  expect_equal(result$GLM, c(750, 250, NA, rep(375, 5)))
  expect_equal(result$EF, c(750, 250, NA, rep(437.5, 5)))
  expect_identical(rownames(result), rownames(env))
  selected <- e
  selected$weights[c("RF.ESM.BIOMOD.2", "GLM.ESM.BIOMOD.6")] <- 0
  # One algorithm is unavailable in each of the first two rows. EF must use
  # only the available algorithm, not propagate NA or divide by both weights.
  expect_equal(ecospat.ESM.EnsembleProjection(p, selected)$EF,
               c(750, 250, NA, rep(625, 5)))
  meta <- attr(p, "native.projection")
  expect_identical(meta$missing.rows$GLM.ESM.BIOMOD.6, rownames(env)[c(1, 3)])
  path <- p$pred.biva[grep("GLM.ESM.BIOMOD.6", p$pred.biva, fixed = TRUE)]
  p$member.predictions <- NULL # Exercise historical file validation.
  stored <- new.env(); load(path, envir = stored)
  expect_true(all(is.na(stored$map[c(1, 3)])))
  # Reordering stored rows is allowed; missingness remains tied to observation IDs.
  map <- rev(stored$map); save(map, file = path)
  expect_identical(ecospat.ESM.EnsembleProjection(p, e), result)
  for (bad in list(replace(stored$map, 4, NA_real_), replace(stored$map, 1, 0),
                   replace(stored$map, 1, NaN), rep(NA_real_, 8))) {
    map <- bad; names(map) <- rownames(env); save(map, file = path)
    expect_error(ecospat.ESM.EnsembleProjection(p, e), "GLM pair 6")
  }
  env$d <- NA_real_ # A fully masked member is valid only with matching provenance.
  p <- ecospat.ESM.Projection(m, env, "allmasked")
  result <- ecospat.ESM.EnsembleProjection(p, e)
  expect_equal(result$EF, c(750, NA, NA, rep(750, 5)))
  saveRDS(p, file.path(folder, "masked.rds"))
  expect_identical(ecospat.ESM.EnsembleProjection(readRDS(file.path(folder, "masked.rds")), e), result)
})
test_that("native member values survive absent exports for all algorithms", {
  folder <- tempfile("esm-memory-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  for (algorithms in list("GLM", "GAM", "RF", "GBM", c("RF", "GLM", "GBM", "GAM"))) {
    m <- b2.models(folder, algorithms)
    e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
    p <- ecospat.ESM.Projection(m, m$data$predictors)
    old <- p; old$member.predictions <- NULL
    expected <- ecospat.ESM.EnsembleProjection(old, e)
    expect_identical(ecospat.ESM.EnsembleProjection(p, e), expected)
    unlink(p$pred.biva)
    expect_false(any(file.exists(p$pred.biva)))
    expect_identical(ecospat.ESM.EnsembleProjection(p, e), expected)
    expect_error(ecospat.ESM.EnsembleProjection(old, e), "missing")
    key <- names(p$member.predictions)[1]
    bad <- p; bad$member.predictions[[key]] <- NULL
    expect_error(ecospat.ESM.EnsembleProjection(bad, e), "in-memory prediction is missing")
    bad <- p; bad$member.predictions[[key]] <- "invalid"
    expect_error(ecospat.ESM.EnsembleProjection(bad, e), "named numeric")
    bad <- p; names(bad$member.predictions[[key]])[1] <- "unknown"
    expect_error(ecospat.ESM.EnsembleProjection(bad, e), "identities")
    bad <- p; bad$member.predictions[[key]] <- rev(bad$member.predictions[[key]])
    expect_identical(ecospat.ESM.EnsembleProjection(bad, e), expected)
  }
})

test_that("raster transfer preserves masks and geometry independently of exports", {
  folder <- tempfile("esm-memory-raster-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  local_mocked_bindings(predict = b2.predict, .package = "stats")
  m <- b2.models(folder, c("GLM", "GAM", "RF", "GBM"))
  e <- suppressWarnings(ecospat.ESM.EnsembleModeling(m))
  grid <- terra::rast(nrows = 2, ncols = 4, nlyrs = 4)
  terra::values(grid) <- as.matrix(m$data$predictors)
  names(grid) <- names(m$data$predictors)
  grid[[1]][1] <- NA
  p <- ecospat.ESM.Projection(m, grid)
  old <- p; old$member.predictions <- NULL
  expected <- ecospat.ESM.EnsembleProjection(old, e)
  for (i in seq_along(p$pred.biva))
    expect_equal(terra::values(p$member.predictions[[i]]),
                 terra::values(terra::rast(p$pred.biva[i])), tolerance = 0)
  unlink(p$pred.biva)
  expect_false(any(file.exists(p$pred.biva)))
  result <- ecospat.ESM.EnsembleProjection(p, e)
  expect_equal(terra::values(result), terra::values(expected), tolerance = 0)
  expect_true(terra::compareGeom(result, expected))
  bad <- p; bad$member.predictions[[1]] <- grid
  expect_error(ecospat.ESM.EnsembleProjection(bad, e), "one raster layer")
  bad <- p; terra::ext(bad$member.predictions[[1]]) <- c(0, 4, 0, 2)
  expect_error(ecospat.ESM.EnsembleProjection(bad, e), "geometry")
})
