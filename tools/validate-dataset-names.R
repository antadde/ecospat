# Usage: Rscript --vanilla tools/validate-dataset-names.R BASE_LIB NEW_LIB
# Each library must contain an installed ecospat. Run from the repository root.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
baseline <- normalizePath(args[1L], mustWork = TRUE)
candidate <- normalizePath(args[2L], mustWork = TRUE)
.libPaths(c(candidate, .libPaths()))
# The memory-first test also loads ecospat in a fresh Rscript process.
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
library(ecospat, lib.loc = candidate)
stopifnot(requireNamespace("ape", quietly = TRUE))
print(sessionInfo())

datasets <- c(
  ecospat.testData = "ecospat_test_data",
  ecospat.testEnvRaster = "ecospat_test_env_raster",
  ecospat.testMdr = "ecospat_test_mdr",
  ecospat.testNiche = "ecospat_test_niche",
  ecospat.testNiche.inv = "ecospat_test_niche_inv",
  ecospat.testNiche.nat = "ecospat_test_niche_nat",
  ecospat.testNichePOSNB = "ecospat_test_niche_pos_nb",
  ecospat.testTree = "ecospat_test_tree"
)

load_dataset <- function(name, library) {
  target <- new.env(parent = emptyenv())
  withCallingHandlers(
    utils::data(list = name, package = "ecospat", lib.loc = library,
                envir = target),
    warning = function(warning) stop(conditionMessage(warning))
  )
  stopifnot(identical(ls(target, all.names = TRUE), name))
  target[[name]]
}

rd_values <- function(rd, tag) {
  vapply(Filter(function(part) identical(attr(part, "Rd_tag"), tag), rd),
         function(part) paste(unlist(part), collapse = ""), character(1))
}

help_path <- function(topic) {
  path <- utils::help(topic, package = "ecospat", lib.loc = candidate,
                      try.all.packages = FALSE)
  stopifnot(length(path) == 1L)
  as.character(path)
}

rd <- tools::Rd_db("ecospat", lib.loc = candidate)
index <- utils::data(package = "ecospat", lib.loc = candidate)$results[, "Item"]
stopifnot(all(c(names(datasets), datasets) %in% index))
for (historical in names(datasets)) {
  canonical <- datasets[[historical]]
  object <- load_dataset(canonical, candidate)
  stopifnot(identical(object, load_dataset(historical, candidate)))
  switch(historical,
    ecospat.testTree = {
      path <- system.file("extdata", "ecospat.testTree.tre",
                          package = "ecospat", lib.loc = baseline)
      stopifnot(identical(object, ape::read.tree(path)))
    },
    ecospat.testEnvRaster = {
      path <- system.file("extdata", "ecospat.testEnv.tif",
                          package = "ecospat", lib.loc = baseline)
      original <- terra::rast(path)
      raster <- terra::unwrap(object)
      # terra versions can encode the same raster differently when packing.
      stopifnot(
        isTRUE(terra::compareGeom(raster, original, lyrs = TRUE)),
        identical(names(raster), names(original)),
        identical(terra::values(raster), terra::values(original))
      )
    },
    stopifnot(identical(object, load_dataset(historical, baseline)))
  )
  page <- rd[[paste0(canonical, ".Rd")]]
  stopifnot(
    identical(rd_values(page, "\\name"), canonical),
    identical(head(rd_values(page, "\\alias"), 2L), c(canonical, historical)),
    identical(help_path(historical), help_path(canonical))
  )
  cat("PASS independent loading, baseline equivalence and help", canonical, "\n")
}
stopifnot(identical(help_path("ecospat.testEnv"),
                    help_path("ecospat_test_env_raster")))

# Run the changed examples with the installed package, using the same
# \dontrun convention as R CMD check.
old_rd <- tools::Rd_db("ecospat", lib.loc = baseline)
topics <- names(rd)[vapply(names(rd), function(topic) {
  examples <- rd_values(rd[[topic]], "\\examples")
  length(examples) > 0L &&
    !identical(examples, rd_values(old_rd[[topic]], "\\examples"))
}, logical(1))]
stopifnot(length(topics) >= length(datasets))
run_example <- function(topic) {
  scratch <- tempfile("ecospat-example-")
  dir.create(scratch)
  previous <- setwd(scratch)
  on.exit({
    graphics.off()
    setwd(previous)
    unlink(scratch, recursive = TRUE)
  })
  tools::Rd2ex(rd[[topic]], out = "example.R")
  sys.source("example.R", envir = new.env(parent = globalenv()))
}
if (Sys.getenv("ECOSPAT_DATASET_PHASE") != "tests") {
  for (topic in topics) {
    run_example(topic)
    cat("PASS example", topic, "\n")
  }
}

if (Sys.getenv("ECOSPAT_DATASET_PHASE") != "examples") {
  test_dir <- "ecospat/tests/testthat"
  files <- list.files(test_dir, pattern = "^test-.*\\.R$", full.names = TRUE)
  affected <- vapply(files, function(path) {
    any(grepl(paste(datasets, collapse = "|"), readLines(path, warn = FALSE)))
  }, logical(1))
  fixture_tests <- sub("^test-(.*)\\.R$", "\\1", basename(files[affected]))
  stopifnot(length(fixture_tests) > 0L)
  filters <- c(fixture_tests, "ccv-public-interface", "esm-public-interface",
               "public-names")
  cat("Affected test files", paste(filters, collapse = ", "), "\n")
  testthat::test_dir(test_dir, filter = paste0("^(", paste(filters, collapse = "|"), ")$"),
                     package = "ecospat", load_package = "installed",
                     reporter = "summary", stop_on_warning = TRUE)
}
