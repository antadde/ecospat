threshold_example <- function() {
  list(ESM.fit = data.frame(resp.var = c(0, 0, 1, 1),
    RUN1_GLM_ESM = c(900, 800, 200, 100), Full_GLM_ESM = c(100, 200, 700, 900)))
}

threshold_fields <- c("model", "sensitivity", "specificity", "Kappa", "AUC",
  "sensitivity.sd", "specificity.sd", "Kappa.sd", "AUC.sd", "SomersD", "Boyce",
  "TSS", "TSS.th", "MPA1.0", "MPA0.95", "MPA0.90", "Boyce.th.min", "Boyce.th.max")

test_that("Full-model thresholds preserve historical grids, scales and public fields", {
  x <- threshold_example()
  result <- ecospat.ESM.threshold(x)
  expect_identical(names(result), threshold_fields)
  expect_identical(dim(result), c(1L, 18L))
  expect_identical(result$model, "Full_GLM_ESM")
  # Perfect separation holds for grid cutoffs .20 through .69 (strict >).
  expect_equal(result$TSS.th, mean(seq(.20, .69, .01)))
  expect_equal(result$TSS.th, .445)
  expect_equal(unlist(result[c("TSS", "AUC", "Boyce", "SomersD")]),
    c(TSS = 1, AUC = 1, Boyce = 1, SomersD = 1))
  expect_equal(unname(unlist(result[c("MPA1.0", "MPA0.95", "MPA0.90")])), c(.7, .71, .72))
  expect_equal(result$Boyce.th.min, .4496)
  expect_equal(result$Boyce.th.max, .4496)
  x$ESM.fit$Full_RF_ESM <- x$ESM.fit$Full_GLM_ESM
  x$ESM.fit <- x$ESM.fit[c("Full_RF_ESM", "RUN1_GLM_ESM", "resp.var", "Full_GLM_ESM")]
  mixed <- ecospat.ESM.threshold(x)
  expect_identical(dim(mixed), c(2L, 18L))
  expect_identical(mixed$model, c("Full_RF_ESM", "Full_GLM_ESM"))
  expect_equal(mixed[1, -1], mixed[2, -1], ignore_attr = TRUE)
  native <- x
  native$backend <- "native"
  legacy <- x
  legacy$models. <- "unused legacy model path"
  expect_identical(ecospat.ESM.threshold(native), ecospat.ESM.threshold(legacy))
  expect_identical(names(formals(ecospat.ESM.threshold)), c("ESM.EnsembleModeling.output", "PEplot"))
})

test_that("Boyce crossing midpoints preserve independent valid brackets", {
  x <- threshold_example()
  cases <- list(
    list(f = c(.5, .5, 2, 2), lower = .25, upper = .25),
    list(f = c(.5, 2, .5, 2), lower = .15, upper = .35),
    list(f = c(2, .5, .5, 2), lower = NA_real_, upper = .35),
    list(f = c(.5, 2, 2, .5), lower = .15, upper = NA_real_),
    list(f = rep(2, 4), lower = NA_real_, upper = NA_real_),
    list(f = rep(1, 4), lower = NA_real_, upper = NA_real_),
    list(f = c(.5, NA, 2, 2), lower = NA_real_, upper = NA_real_),
    list(f = c(.5, Inf, 2, 2), lower = NA_real_, upper = NA_real_),
    list(f = numeric(), lower = NA_real_, upper = NA_real_))
  for (case in cases) {
    testthat::local_mocked_bindings(ecospat.boyce = function(...) {
      list(cor = .6, F.ratio = case$f, HS = seq_along(case$f) / 10)
    })
    warnings <- capture_warnings(result <- ecospat.ESM.threshold(x))
    expect_equal(result$Boyce.th.min, case$lower)
    expect_equal(result$Boyce.th.max, case$upper)
    expect_equal(result$Boyce, .6)
    if (anyNA(c(case$lower, case$upper))) {
      expect_length(warnings, 1)
      expect_match(warnings, "Full_GLM_ESM: undefined Boyce.th")
    } else expect_length(warnings, 0)
  }
  testthat::local_mocked_bindings(ecospat.boyce = function(...) {
    list(cor = NA_real_, F.ratio = c(1, 2), HS = c(.2, .4))
  })
  expect_warning(result <- ecospat.ESM.threshold(x), "Full_GLM_ESM: undefined Boyce score")
  expect_true(is.na(result$Boyce))
  expect_equal(result$Boyce.th.min, .3)
  expect_equal(result$Boyce.th.max, .3)
  testthat::local_mocked_bindings(ecospat.boyce = function(...) {
    list(cor = .6, F.ratio = c(.5, 2, .5, 2), HS = c(.1, .2, .3, Inf))
  })
  expect_warning(result <- ecospat.ESM.threshold(x), "Boyce.th.max")
  expect_equal(result$Boyce.th.min, .15)
  expect_true(is.na(result$Boyce.th.max))
})

test_that("missing inputs affect only diagnostics requiring those inputs", {
  x <- threshold_example()
  for (missing in c(NA_real_, Inf, NaN)) {
    absent <- x
    absent$ESM.fit$Full_GLM_ESM[1] <- missing
    warnings <- capture_warnings(result <- ecospat.ESM.threshold(absent))
    expect_true(all(is.na(result[1, c("TSS.th", "AUC", "Boyce", "Boyce.th.min", "Boyce.th.max")])))
    expect_equal(unname(unlist(result[c("MPA1.0", "MPA0.95", "MPA0.90")])), c(.7, .71, .72))
    expect_true(all(grepl("Full_GLM_ESM:", warnings)))
    present <- x
    present$ESM.fit$Full_GLM_ESM[3] <- missing
    result <- suppressWarnings(ecospat.ESM.threshold(present))
    expect_true(all(is.na(result[1, -1])))
    response <- x
    response$ESM.fit$resp.var[1] <- missing
    result <- suppressWarnings(ecospat.ESM.threshold(response))
    expect_true(all(is.na(result[1, -1])))
  }
  x$ESM.fit$resp.var[] <- 0
  result <- suppressWarnings(ecospat.ESM.threshold(x))
  expect_true(all(is.na(result[1, -1])))
  x$ESM.fit$resp.var[] <- 1
  result <- suppressWarnings(ecospat.ESM.threshold(x))
  expect_true(is.na(result$TSS.th))
  expect_equal(unname(unlist(result[c("MPA1.0", "MPA0.95", "MPA0.90")])), c(.1, .115, .13))
  x <- threshold_example()
  x$ESM.fit$Full_RF_ESM <- c(NA, 200, 700, 900)
  result <- suppressWarnings(ecospat.ESM.threshold(x))
  expect_equal(result$TSS.th[1], .445)
  expect_true(is.na(result$TSS.th[2]))
  expect_equal(result$MPA0.95, c(.71, .71))
})

test_that("constant predictions, ties and valid Boyce plotting retain their conventions", {
  x <- threshold_example()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(ecospat.ESM.threshold(x, PEplot = TRUE), ecospat.ESM.threshold(x))
  x$ESM.fit$Full_GLM_ESM[] <- 500
  warnings <- capture_warnings(flat <- ecospat.ESM.threshold(x, PEplot = TRUE))
  expect_true(any(grepl("Boyce plot unavailable", warnings)))
  expect_equal(flat$TSS.th, .5)
  expect_equal(flat$TSS, 0)
  expect_equal(flat$AUC, .5)
  expect_true(is.na(flat$Boyce))
  expect_true(is.na(flat$Boyce.th.min) && is.na(flat$Boyce.th.max))
  expect_equal(unname(unlist(flat[c("MPA1.0", "MPA0.95", "MPA0.90")])), rep(.5, 3))
  expect_identical(suppressWarnings(ecospat.ESM.threshold(x)), flat)
  x$ESM.fit$Full_GLM_ESM <- c(200, 200, 800, 800)
  expect_no_warning(result <- ecospat.ESM.threshold(x))
  expect_equal(result$Boyce, 1)
  expect_equal(result$Boyce.th.min, .5)
  expect_equal(result$Boyce.th.max, .5)
  expect_equal(result$TSS.th, .495)
  expect_equal(result$TSS, 1)
  expect_equal(result$MPA1.0, .8)
})

test_that("unavailable Boyce plots preserve other diagnostics and empty selection", {
  x <- threshold_example()
  x$ESM.fit$Full_GLM_ESM[1] <- NA_real_
  warnings <- capture_warnings(result <- ecospat.ESM.threshold(x, PEplot = TRUE))
  expect_true(any(grepl("Full_GLM_ESM: Boyce plot unavailable", warnings)))
  expect_equal(result$MPA1.0, .7)
  x$ESM.fit$Full_GLM_ESM <- NULL
  expect_null(ecospat.ESM.threshold(x))
  x$ESM.fit$resp.var <- NULL
  expect_error(ecospat.ESM.threshold(x), "named resp.var")
})
