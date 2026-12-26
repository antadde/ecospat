test_that("default native ESM workflow is memory-first and survives session readback", {
  skip_if_not_installed("randomForest")
  skip_if_not_installed("gbm")
  work <- tempfile("esm-memory-first-"); dir.create(work)
  oldwd <- getwd(); setwd(work)
  on.exit({setwd(oldwd); unlink(work, recursive = TRUE)}, add = TRUE)
  before <- list.files(work, all.files = TRUE)
  temporary <- list.files(tempdir(), pattern = "^ecospat-(native|response)-")
  data("ecospat_test_niche_inv", package = "ecospat")
  y <- ecospat_test_niche_inv$species_occ
  rows <- c(which(y == 0)[seq(1, sum(y == 0), length.out = 60)],
            which(y == 1)[seq(1, sum(y == 1), length.out = 30)])
  input <- list(response = y[rows],
    predictors = ecospat_test_niche_inv[rows, c("aetpet", "gdd", "p")], species = "memory")
  set.seed(4812)
  m <- ecospat.ESM.Modeling(input, models = c("GLM", "GAM", "RF", "GBM"),
    weighting.score = "AUC", NbRunEval = 1, DataSplit = 70, which.biva = c(2L, 1L))
  e <- ecospat.ESM.EnsembleModeling(m, pooled.evaluation = FALSE, threshold = 0)
  expect_null(m$wd)
  p <- ecospat.ESM.Projection(m, input$predictors)
  expected <- ecospat.ESM.EnsembleProjection(p, e)
  expect_null(p$wd)
  expect_identical(p$pred.biva, character())
  grid <- terra::rast(nrows = 2, ncols = 3, nlyrs = 3)
  terra::values(grid) <- as.matrix(input$predictors[1:6, ])
  names(grid) <- names(input$predictors)
  grid[[1]][1] <- NA
  spatial <- ecospat.ESM.Projection(m, grid)
  result <- ecospat.ESM.EnsembleProjection(spatial, e)
  expect_identical(spatial$pred.biva, character())
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  curves <- ecospat.ESM.responsePlot(e, m)
  expect_length(curves, 3)
  expect_identical(list.files(work, all.files = TRUE), before)
  expect_identical(list.files(tempdir(), pattern = "^ecospat-(native|response)-"), temporary)

  # Explicit exports use the same fits, isolating storage from model randomness.
  exported <- m; exported$wd <- file.path(work, "exports"); dir.create(exported$wd)
  ep <- ecospat.ESM.Projection(exported, input$predictors)
  expect_true(all(file.exists(ep$pred.biva)))
  expect_identical(ecospat.ESM.EnsembleProjection(ep, e), expected)
  old <- ep; old$member.predictions <- NULL
  expect_identical(ecospat.ESM.EnsembleProjection(old, e), expected)
  files <- list.files(exported$wd, recursive = TRUE)
  expect_identical(ecospat.ESM.responsePlot(e, exported), curves)
  expect_identical(list.files(exported$wd, recursive = TRUE), files)

  # User-controlled saving, then an independent process with the installed package.
  saveRDS(list(m = m, e = e, expected = expected), "fits.rds")
  writeLines(c("library(ecospat)", "x <- readRDS('fits.rds')",
    "p <- ecospat.ESM.Projection(x$m, x$m$data$predictors)",
    "stopifnot(is.null(p$wd), length(p$pred.biva) == 0L)",
    "stopifnot(identical(ecospat.ESM.EnsembleProjection(p, x$e), x$expected))"), "readback.R")
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", "readback.R"),
                    stdout = "readback.log", stderr = "readback.log")
  expect_identical(status, 0L, info = paste(readLines("readback.log"), collapse = "\n"))

  settings <- terra::terraOptions(print = FALSE)
  on.exit(terra::terraOptions(tempdir = settings$tempdir, todisk = settings$todisk,
    memmin = settings$memmin), add = TRUE)
  disk <- file.path(work, "terra"); dir.create(disk)
  terra::terraOptions(tempdir = disk, todisk = TRUE, memmin = 0)
  backed <- ecospat.ESM.Projection(m, grid)
  backed.result <- ecospat.ESM.EnsembleProjection(backed, e)
  gc()
  expect_true(all(vapply(backed$member.predictions, function(r)
    all(nzchar(terra::sources(r))) && all(file.exists(terra::sources(r))), logical(1))))
  # Disk backing uses float32 for each algorithm mean and then for EF.
  # Verify that existing storage policy explicitly, without a looser tolerance.
  float32 <- function(x) readBin(writeBin(as.numeric(x), raw(), size = 4),
    "numeric", n = length(x), size = 4)
  reference <- terra::values(result)
  algorithms <- setdiff(colnames(reference), "EF")
  for (algorithm in algorithms) reference[, algorithm] <- float32(reference[, algorithm])
  w <- as.numeric(e$weights.EF[match(algorithms, e$weights.EF[, 1]), 2])
  reference[, "EF"] <- float32(apply(reference[, algorithms, drop = FALSE], 1, function(x) {
    present <- is.finite(x) & is.finite(w) & w > 0
    if (any(present)) weighted.mean(x[present], w[present]) else NA_real_
  }))
  expect_equal(terra::values(backed.result), reference, tolerance = 0)
  expect_true(terra::compareGeom(backed.result, result))
  expect_identical(backed$pred.biva, character())
})
