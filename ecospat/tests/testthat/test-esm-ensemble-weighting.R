check_esm_ensemble_weighting <- function(raster) {
  fixture_dir <- tempfile("ecospat-ensemble-weighting-")
  dir.create(fixture_dir)
  on.exit(unlink(fixture_dir, recursive = TRUE), add = TRUE)

  predictions <- c(GLM = 100, GAM = 300, RF = 600, GBM = 900)
  algorithms <- names(predictions)
  files <- file.path(fixture_dir, paste0(
    "proj_synthetic.", algorithms, ".ESM.BIOMOD.1.fixture",
    if (raster) ".tif" else ".RData"
  ))
  for (i in seq_along(predictions)) {
    map <- rep(predictions[[i]], 4)
    if (raster) {
      grid <- terra::rast(nrows = 2, ncols = 2, xmin = 0, xmax = 2,
                          ymin = 0, ymax = 2, crs = "EPSG:4326")
      terra::values(grid) <- map
      terra::writeRaster(grid, files[i])
    } else {
      save(map, file = files[i])
    }
  }

  weights <- data.frame(Group.1 = algorithms, x = c(0.1, 0.2, 0.3, 0.4))
  ensemble <- list(weights = setNames(rep(1, 4), paste0(algorithms, ".ESM.BIOMOD.1")))
  projection <- list(models = algorithms, pred.biva = files, new.env.raster = raster)

  for (model_order in list(algorithms, rev(algorithms))) {
    for (weight_order in list(1:4, c(3, 1, 4, 2))) {
      ensemble$weights.EF <- weights[weight_order, , drop = FALSE]
      result <- ecospat::ecospat.ESM.EnsembleProjection(
        projection, ensemble, chosen.models = model_order
      )
      ef <- if (raster) as.numeric(terra::values(result[["EF"]])) else result$EF
      # Expected weighted mean: 0.1 * 100 + 0.2 * 300 + 0.3 * 600 + 0.4 * 900 = 610.
      expect_equal(ef, rep(610, 4), tolerance = 1e-10,
                   info = paste("algorithms:", paste(model_order, collapse = "/"),
                                "weight rows:", paste(weight_order, collapse = "/")))
    }
  }
}

test_that("tabular ensembles preserve named weighting across algorithm and weight orders", {
  check_esm_ensemble_weighting(raster = FALSE)
})

test_that("raster ensembles preserve named weighting across algorithm and weight orders", {
  check_esm_ensemble_weighting(raster = TRUE)
})
