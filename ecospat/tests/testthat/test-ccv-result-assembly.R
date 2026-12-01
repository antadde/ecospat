# Fixed site/species/run values, independent of fitting and biomod2 storage.
ccv.assembly.fixture <- function(complementary = FALSE) {
  sites <- paste0("site", c(8, 2, 7, 1, 6, 3, 5))
  species <- c("species.z", "species.a", "species.m")
  calibration <- c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE)
  folds <- cbind(calibration, if (complementary) !calibration else
    c(FALSE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE))
  dimnames(folds) <- list(sites, c("_allData_RUN1", "_allData_RUN2"))
  values <- array(NA_real_, c(3, 7, 2), list(species, sites, c("1", "2")))
  for (run in 1:2) for (site in 1:7) for (sp in 1:3) {
    values[sp, site, run] <- 100 * sp + 60 * site + 11 * run
  }
  values[2, 3, 1] <- NA_real_
  values[3, 7, 1] <- NA_real_
  values[1, 7, ] <- NA_real_
  observations <- as.data.frame(matrix(rep(c(0, 1, 1, 0, 1, 0, 1), 3),
    7, 3, dimnames = list(sites, species)))
  compact <- observed <- averages <- list()
  for (type in c("cali", "eval")) {
    mask <- if (type == "cali") folds else !folds
    compact[[type]] <- observed[[type]] <- array(NA_real_, c(3, max(colSums(mask)), 2),
      list(species, paste0(if (type == "cali") "c_" else "e_", seq_len(max(colSums(mask)))),
           c("1", "2")))
    for (run in 1:2) for (position in seq_len(sum(mask[, run]))) {
      site <- which(mask[, run])[position]
      compact[[type]][, position, run] <- values[, site, run]
      observed[[type]][, position, run] <- as.numeric(observations[site, ])
    }
    # Oracle uses original site values, never the compact reconstruction.
    averages[[type]] <- matrix(NA_real_, 7, 3, dimnames = list(sites, species))
    for (site in 1:7) for (sp in 1:3) {
      averages[[type]][site, sp] <- mean(values[sp, site, which(mask[site, ])], na.rm = TRUE)
    }
  }
  record <- list(modeling.id = "ccv-fixture", output.files = character(),
    speciesData.calibration = observed$cali, speciesData.evaluation = observed$eval,
    speciesData.full = observations, DataSplitTable = folds,
    singleSpecies.ensembleEvaluationScore = array(0, c(3, 3, 2)),
    singleSpecies.ensembleVariableImportance = array(0, c(2, 3, 2)),
    singleSpecies.calibrationSites.ensemblePredictions = compact$cali,
    singleSpecies.evaluationSites.ensemblePredictions = compact$eval,
    allSites.averagePredictions.cali = averages$cali,
    allSites.averagePredictions.eval = averages$eval)
  list(record = record, values = values)
}

test_that("CCV prediction assembly preserves site/species means without automatic persistence", {
  folder <- tempfile("ccv-assembly-")
  dir.create(folder)
  previous <- getwd()
  on.exit({ setwd(previous); unlink(folder, recursive = TRUE) }, add = TRUE)
  # Execute the production assembly tail without unrelated fitting or eligibility.
  expressions <- as.list(body(ecospat:::ecospat.CCV.modeling))[-1]
  first <- which(vapply(expressions, function(expr) is.call(expr) &&
    identical(expr[[1]], as.name("<-")) &&
    identical(expr[[2]], as.name("all.predictions.caliSites")), logical(1)))
  last <- which(vapply(expressions, function(expr) is.call(expr) &&
    identical(expr[[1]], as.name("return")), logical(1))) - 1L
  for (complementary in c(FALSE, TRUE)) {
    fixture <- ccv.assembly.fixture(complementary)
    record <- fixture$record
    parent <- file.path(folder, if (complementary) "complementary" else "unequal")
    dir.create(file.path(parent, record$modeling.id), recursive = TRUE)
    setwd(file.path(parent, record$modeling.id))
    inputs <- c(record, list(sp.data = record$speciesData.full))
    env <- list2env(inputs, parent = asNamespace("ecospat"))
    expect_no_warning(eval(as.call(c(quote(`{`), expressions[first:last])), env))
    result <- env$ccv.modeling.data
    expect_identical(names(result), names(record))
    expect_identical(result$DataSplitTable, record$DataSplitTable)
    expect_identical(result$speciesData.full, record$speciesData.full)
    expect_identical(result$singleSpecies.calibrationSites.ensemblePredictions,
                     record$singleSpecies.calibrationSites.ensemblePredictions)
    expect_identical(result$singleSpecies.evaluationSites.ensemblePredictions,
                     record$singleSpecies.evaluationSites.ensemblePredictions)
    for (type in c("cali", "eval")) {
      field <- paste0("allSites.averagePredictions.", type)
      expected <- record[[field]]
      actual <- result[[field]]
      same <- (is.na(actual) & is.na(expected)) |
        (!is.na(actual) & !is.na(expected) & actual == expected)
      message("C1 ", if (complementary) "complementary" else "unequal", " ", type,
              " mismatched cells: ", sum(!same), "/", length(same))
      expect_equal(actual, expected)
      expect_identical(dimnames(actual), dimnames(expected))
      expect_identical(ccv.test.roundtrip(actual), actual)
    }
    expect_identical(result$output.files, character())
    expect_identical(ccv.test.roundtrip(result), result)
    expect_identical(list.files(all.files = TRUE, no.. = TRUE), character())
  }
})

test_that("CCV binary assembly preserves species/site/run values and missingness", {
  folder <- tempfile("ccv-binary-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  for (complementary in c(FALSE, TRUE)) {
    fixture <- ccv.assembly.fixture(complementary)
    record <- fixture$record
    record$modeling.id <- file.path(folder, if (complementary) "complementary" else "unequal")
    expected <- array(NA_real_, c(3, 7, 1, 2),
      list(colnames(record$speciesData.full), rownames(record$speciesData.full),
           "FIXED", c("1", "2")))
    # Independent cell oracle on original values, before compact arrays/files.
    for (run in 1:2) for (site in 1:7) for (sp in 1:3) {
      value <- fixture$values[sp, site, run]
      expected[sp, site, 1, run] <- if (is.na(value)) NA_real_ else as.numeric(value >= 500)
    }
    # Threshold results transfer in memory without directory-recreation warnings.
    expect_no_warning(result <- ecospat:::ecospat.CCV.communityEvaluation.bin(record,
      thresholds = "FIXED", community.metrics = c("SR.deviation", "Sorensen")))
    expect_false(dir.exists(file.path(record$modeling.id, "Thresholding")))
    actual <- result$PA.allSites
    same <- (is.na(actual) & is.na(expected)) |
      (!is.na(actual) & !is.na(expected) & actual == expected)
    message("C2 ", if (complementary) "complementary" else "unequal",
            " mismatched cells: ", sum(!same), "/", length(same))
    expect_equal(actual, expected)
    expect_identical(dimnames(actual), dimnames(expected))
    expect_identical(is.na(actual), is.na(expected))
    expect_identical(result$DataSplitTable, record$DataSplitTable)
    expect_named(result, c("DataSplitTable", "CommunityEvaluationMetrics.CalibrationSites",
                          "CommunityEvaluationMetrics.EvaluationSites", "PA.allSites"))
    for (type in c("Calibration", "Evaluation")) {
      metrics <- result[[paste0("CommunityEvaluationMetrics.", type, "Sites")]]
      expect_identical(dim(metrics), c(7L, 1L, 2L, 2L))
      mask <- if (type == "Calibration") record$DataSplitTable else !record$DataSplitTable
      for (run in 1:2) expect_true(all(is.na(metrics[!mask[, run], , , run])))
    }
    expect_identical(ccv.test.roundtrip(result), result)
  }
})
