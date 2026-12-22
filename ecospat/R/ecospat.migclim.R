ecospat.migclim <- function(...) {
  install <- "Install an approved standalone MigClim build from a local source archive or binary."
  if (!length(find.package("MigClim", quiet = TRUE))) {
    stop("The optional MigClim package is not installed. ", install, call. = FALSE)
  }

  ns <- tryCatch(loadNamespace("MigClim"), error = function(e) {
    stop("The optional MigClim package could not be loaded: ",
         conditionMessage(e), "\n", install, call. = FALSE)
  })
  version <- getNamespaceVersion(ns)
  incompatible <- function() {
    stop("The installed MigClim package (", version, ") is incompatible. ",
         "ecospat requires MigClim 1.6.2 or newer with the modern ",
         "terra-based MigClim.migrate() interface. ", install, call. = FALSE)
  }

  if (numeric_version(version) < "1.6.2" ||
      !"terra" %in% names(getNamespaceImports(ns)) ||
      !"MigClim.migrate" %in% getNamespaceExports(ns)) {
    incompatible()
  }
  migrate <- getExportedValue(ns, "MigClim.migrate")
  expected <- alist(
    iniDist = "InitialDist", hsMap = "HSmap", rcThreshold = 0,
    envChgSteps = 1, dispSteps = 1, dispKernel = c(1.0, 1.0),
    barrier = "", barrierType = "strong", iniMatAge = 1,
    propaguleProd = c(1.0), lddFreq = 0.0, lddMinDist = NULL,
    lddMaxDist = NULL, simulName = "MigClimTest", replicateNb = 1,
    overWrite = FALSE, testMode = FALSE, fullOutput = FALSE,
    keepTempFiles = FALSE
  )
  if (!is.function(migrate) || !identical(as.list(formals(migrate)), expected)) {
    incompatible()
  }
  if (...length() == 0L) {
    return(invisible(NULL))
  }
  migrate(...)
}
