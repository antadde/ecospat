ecospat.testEnvRaster <- local({
  archive <- new.env(parent = emptyenv())
  load("ecospat_test_env_raster.rda", envir = archive)
  archive$ecospat_test_env_raster
})
