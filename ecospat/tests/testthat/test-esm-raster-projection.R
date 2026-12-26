test_that("native raster members and ensembles match tabular and legacy predictions", {
  data("ecospat_test_niche_inv", package = "ecospat")
  absences <- which(ecospat_test_niche_inv$species_occ == 0)
  rows <- sort(c(absences[round(seq(1, length(absences), length.out = 600))],
                 which(ecospat_test_niche_inv$species_occ == 1)))
  example <- ecospat_test_niche_inv[rows, ]
  input <- list(response = example$species_occ,
    predictors = example[c("aetpet", "gdd", "p", "pet")], species = "raster")
  folder <- tempfile("ecospat-raster-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  algorithms <- c("RF", "GLM", "GBM", "GAM")
  historical.available <- requireNamespace("biomod2", quietly = TRUE)
  set.seed(4827)
  models <- ecospat.ESM.Modeling(input, NbRunEval = 1, DataSplit = 70,
    models = algorithms, weighting.score = "AUC", which.biva = c(6, 2, 4),
    modeling.id = "fixture", outdir = folder)
  ensemble <- ecospat.ESM.EnsembleModeling(models, pooled.evaluation = FALSE)
  query <- input$predictors[seq(1, nrow(example), length.out = 12), ]
  grid <- terra::rast(nrows = 3, ncols = 4, nlyrs = 4, xmin = 100, xmax = 180,
                      ymin = 200, ymax = 230, crs = "EPSG:2056")
  terra::values(grid) <- as.matrix(query)
  names(grid) <- names(query)
  table <- ecospat.ESM.Projection(models, query, "table")
  spatial <- ecospat.ESM.Projection(models, grid[[4:1]], "space")
  expect_named(spatial, names(table))
  expect_true(spatial$new.env.raster)
  expect_identical(spatial$which.biva, c(6, 2, 4))
  expect_length(spatial$pred.biva, 12)
  expect_true(all(file.exists(spatial$pred.biva)))
  saved <- new.env()
  load(file.path(folder, "ESM_Projections.space.fixture.out"), envir = saved)
  archived <- spatial
  archived$member.predictions <- NULL
  expect_identical(saved$output, archived)
  member.equal <- geometry.equal <- legacy.equal <- paths.correct <- TRUE
  reference.files <- character()
  dir.create(file.path(folder, "reference"))
  for (i in seq_along(spatial$pred.biva)) {
    algorithm <- rep(algorithms, each = 3)[i]
    id <- rep(c("6", "2", "4"), 4)[i]
    raster <- terra::rast(spatial$pred.biva[i])
    tabular <- new.env()
    load(table$pred.biva[i], envir = tabular)
    member.equal <- member.equal && identical(as.numeric(terra::values(raster)), as.numeric(tabular$map))
    geometry.equal <- geometry.equal && terra::compareGeom(raster, grid[[1]], stopOnError = FALSE)
    expected.file <- file.path(folder, paste0("ESM.BIOMOD.", id),
      paste0("proj_space.ESM.BIOMOD.", id, ".fixture"),
      paste0("proj_space.", algorithm, ".ESM.BIOMOD.", id, ".fixture.tif"))
    paths.correct <- paths.correct &&
      normalizePath(spatial$pred.biva[i], winslash = "/", mustWork = TRUE) ==
      normalizePath(expected.file, winslash = "/", mustWork = TRUE)
    fit <- models$mymodels[[paste(algorithm, id, sep = ".")]][["Full"]]
    # Direct engine predictions are the mandatory oracle, not ecospat projection.
    probability <- if (algorithm == "RF") {
      stats::predict(fit, query, type = "prob")[, "1"]
    } else if (algorithm == "GBM") {
      stats::predict(fit, query, n.trees = fit$n.trees_optim, type = "response")
    } else stats::predict(fit, query, type = "response")
    direct <- round(as.numeric(probability) * 1000)
    expect_identical(as.numeric(tabular$map), direct)
    expect_identical(as.numeric(terra::values(raster)), direct)
    reference <- grid[[1]]
    terra::values(reference) <- direct
    file <- file.path(folder, "reference", basename(spatial$pred.biva[i]))
    terra::writeRaster(reference, file, overwrite = TRUE)
    reference.files <- c(reference.files, file)
    if (historical.available) {
      # Same fitted object avoids stochastic refits in the optional wrapper comparison.
      wrapper <- methods::new(paste0(algorithm, "_biomod2_model"), model = fit,
        model_name = paste0("raster_allData_allRun_", algorithm), model_type = "binary")
      if (algorithm == "GAM") wrapper@model_subclass <- "GAM_mgcv_gam"
      if (algorithm == "GBM") wrapper@n.trees_optim <- fit$n.trees_optim
      if (algorithm == "RF") wrapper@model_options@args.values <- list(
        "_allData_allRun" = list(type = "classification"))
      historical <- biomod2::predict(wrapper, newdata = grid[[models$pairs[, id]]], on_0_1000 = TRUE,
        overwrite = TRUE, omit.na = TRUE)
      legacy.equal <- legacy.equal && identical(as.numeric(terra::values(historical)), as.numeric(terra::values(raster)))
    }
  }
  expect_true(member.equal)
  expect_true(geometry.equal)
  expect_true(paths.correct)
  if (historical.available) expect_true(legacy.equal)
  tabular <- ecospat.ESM.EnsembleProjection(table, ensemble)
  result <- ecospat.ESM.EnsembleProjection(spatial, ensemble)
  expect_identical(names(result), names(tabular))
  expect_equal(unname(terra::values(result)), unname(as.matrix(tabular)), tolerance = 1e-10)
  reference.output <- spatial
  reference.output$member.predictions <- NULL
  reference.output$pred.biva <- reference.files
  expect_equal(terra::values(ecospat.ESM.EnsembleProjection(reference.output, ensemble)), terra::values(result))
  reordered <- ensemble
  reordered$weights <- rev(reordered$weights)
  reordered$weights.EF <- reordered$weights.EF[4:1, , drop = FALSE]
  reverse <- ecospat.ESM.EnsembleProjection(spatial, reordered, chosen.models = rev(algorithms))
  expect_equal(terra::values(reverse[[names(result)]]), terra::values(result))
  single <- ecospat.ESM.EnsembleProjection(spatial, ensemble, chosen.models = "GLM")
  expect_equal(terra::nlyr(single), 1)
  expect_equal(as.numeric(terra::values(single)), as.numeric(terra::values(result[["GLM"]])))

  masked <- grid
  cells <- terra::values(masked)
  cells[1, "aetpet"] <- NA
  cells[2, "p"] <- NA
  cells[3, ] <- NA
  terra::values(masked) <- cells
  extra <- grid[[1]] * NA
  names(extra) <- "unused"
  masked <- c(masked, extra)
  missing <- ecospat.ESM.Projection(models, masked, "missing")
  expected <- list()
  for (i in seq_along(missing$pred.biva)) {
    id <- rep(c("6", "2", "4"), 4)[i]
    absent <- !complete.cases(cells[, models$pairs[, id], drop = FALSE])
    values <- as.numeric(terra::values(terra::rast(spatial$pred.biva[i])))
    values[absent] <- NA_real_
    expect_equal(as.numeric(terra::values(terra::rast(missing$pred.biva[i]))), values)
    expected[[i]] <- values
  }
  by.algorithm <- sapply(algorithms, function(algorithm) {
    indices <- which(rep(algorithms, each = 3) == algorithm)
    weights <- ensemble$weights[paste0(algorithm, ".ESM.BIOMOD.", c(6, 2, 4))]
    apply(do.call(cbind, expected[indices]), 1, weighted.mean, w = weights, na.rm = TRUE)
  })
  final.weights <- ensemble$weights.EF$x[match(algorithms, ensemble$weights.EF$Group.1)]
  expected.ef <- apply(by.algorithm, 1, weighted.mean, w = final.weights, na.rm = TRUE)
  masked.result <- ecospat.ESM.EnsembleProjection(missing, ensemble)
  expect_equal(unname(terra::values(masked.result)[, algorithms]), unname(by.algorithm))
  expect_equal(as.numeric(terra::values(masked.result[["EF"]])), expected.ef)
  expect_true(all(is.na(terra::values(masked.result)[3, ])))
  one <- models
  one$pairs <- one$pairs[, "6", drop = FALSE]
  one$which.biva <- 6
  one$models <- "GLM"
  one$mymodels <- list("6" = models$mymodels[["GLM.6"]])
  single.projection <- ecospat.ESM.Projection(one, grid, "single")
  expect_length(single.projection$pred.biva, 1)
  expect_equal(terra::values(terra::rast(single.projection$pred.biva)),
    terra::values(terra::rast(spatial$pred.biva[4])), ignore_attr = TRUE)
  all.missing <- grid * NA
  one.projection <- ecospat.ESM.Projection(one, all.missing, "empty", models = "GLM")
  expect_length(one.projection$pred.biva, 1)
  expect_true(all(is.na(terra::values(terra::rast(one.projection$pred.biva)))))
  expect_error(ecospat.ESM.Projection(models, grid[[1]], "invalid"), "fitted predictor layers")
  expect_error(ecospat.ESM.Projection(models, grid, parallel = TRUE), "sequential prediction")
  ensemble.file <- file.path(folder, "ensemble.tif")
  terra::writeRaster(result, ensemble.file)
  reloaded <- terra::rast(ensemble.file)
  storage.difference <- max(abs(terra::values(result) - terra::values(reloaded)))
  expect_lte(storage.difference, 1e-4)
  expect_identical(names(reloaded), names(result))
  expect_true(terra::compareGeom(reloaded, result))
  message("Raster/tabular and direct engine integer predictions agree exactly; ",
    "maximum weighted ensemble / float32 storage differences = ",
    max(abs(terra::values(result) - as.matrix(tabular))), " / ", storage.difference)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  source.files <- list.files(folder, recursive = TRUE)
  rng <- .Random.seed
  curves <- ecospat.ESM.responsePlot(ensemble, models)
  expect_identical(.Random.seed, rng)
  expect_identical(list.files(folder, recursive = TRUE), source.files)
  reversed.models <- models
  reversed.models$models <- rev(algorithms)
  reversed.models$pairs <- models$pairs[, c("4", "6", "2")]
  reverse.curves <- ecospat.ESM.responsePlot(reordered, reversed.models)
  expect_equal(lapply(reverse.curves, function(x) x[, names(curves[[1]])]), curves, tolerance = 1e-12)
  for (algorithm in algorithms) {
    selected <- ensemble
    selected$weights.EF <- NULL
    selected$ESM.evaluations$technique <- algorithm
    only <- ecospat.ESM.responsePlot(selected, models)
    expect_identical(names(only[[1]]), c("data.fixed[, i]", algorithm))
    expect_equal(only[[1]][, algorithm], curves[[1]][, algorithm])
  }
})

test_that("degenerate GLM and GAM raster predictions retain native probabilities", {
  folder <- tempfile("ecospat-raster-degenerate-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  x <- rep(seq(-1, 1, length.out = 20), each = 2)
  input <- list(response = rep(c(0, 1), 20), predictors = data.frame(x = x, z = x^3), species = "balanced")
  models <- ecospat.ESM.Modeling(input, DataSplitTable = matrix(TRUE, 40, 1),
    models = c("GLM", "GAM"), weighting.score = "AUC", outdir = folder)
  grid <- terra::rast(nrows = 2, ncols = 2, nlyrs = 2)
  terra::values(grid) <- cbind(x = c(-.5, 0, .5, 2), z = c(-.125, 0, .125, 8))
  names(grid) <- c("x", "z")
  projection <- ecospat.ESM.Projection(models, grid, "balanced")
  for (i in 1:2) {
    algorithm <- c("GLM", "GAM")[i]
    fit <- models$mymodels[[paste0(algorithm, ".1")]][["Full"]]
    expect_equal(fit$deviance, fit$null.deviance, tolerance = 0)
    expect_equal(as.numeric(terra::values(terra::rast(projection$pred.biva[i]))), rep(500, 4))
    expect_equal(as.numeric(stats::predict(fit, newdata = as.data.frame(grid), type = "response")), rep(.5, 4))
    if (requireNamespace("biomod2", quietly = TRUE)) {
      wrapper <- methods::new(paste0(algorithm, "_biomod2_model"), model = fit, model_type = "binary")
      if (algorithm == "GAM") wrapper@model_subclass <- "GAM_mgcv_gam"
      historical <- biomod2::predict(wrapper, newdata = grid, on_0_1000 = TRUE, overwrite = TRUE)
      # Recorded legacy fallback: first-predictor classification, not native probabilities.
      expect_equal(as.numeric(terra::values(historical)), c(0, 0, 0, 1000))
    }
  }
})
