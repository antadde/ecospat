# Independent full-predictor arithmetic reference, deliberately not ESM.
ccv.glm.fixture <- function() {
  i <- seq_len(96)
  x <- data.frame(a = sin(i * 1.7), b = cos(i * .37), c = (i %% 13) / 13)
  y <- data.frame(z = as.numeric(((i * 17) %% 31) < 14),
                  a = as.numeric(((i * 11) %% 29) < 18), excluded = 0)
  rownames(x) <- rownames(y) <- paste0('site', i)
  folds <- cbind(i %% 3 != 0, i %% 4 != 1)
  dimnames(folds) <- list(rownames(x), paste0('_allData_RUN', 1:2))
  list(x = x, y = y, folds = folds, xy = data.frame(x = i, y = i))
}

ccv.glm.oracle <- function(y, x, cal) {
  # Historical weights are computed over all observations before subsetting.
  w <- rep(1, length(y))
  if (sum(y == 0) > sum(y == 1)) w[y == 1] <- round(sum(y == 0) / sum(y == 1)) else
    w[y == 0] <- round(sum(y == 1) / sum(y == 0))
  d <- data.frame(response = y, x, w = w)
  fit <- stats::glm(response ~ 1 + a + I(a^2) + b + I(b^2) + c + I(c^2),
    d[cal, ], family = stats::binomial(), weights = w, mustart = rep(.5, sum(cal)),
    control = stats::glm.control(maxit = 50, epsilon = 1e-8))
  list(fit = fit, predictions = round(1000 * stats::predict(fit, d, type = 'response')))
}

test_that('native CCV SDM GLM is full-predictor, identity-safe and deterministic', {
  f <- ccv.glm.fixture()
  withr::local_dir(withr::local_tempdir())
  captured <- list()
  adapter <- ecospat:::.ecospat.ccv.sdm
  local_mocked_bindings(.ecospat.ccv.sdm = function(...) {
    result <- adapter(...)
    captured[[length(captured) + 1L]] <<- result
    result
  }, .package = 'ecospat')
  set.seed(144); before <- .Random.seed
  r <- ecospat:::ecospat.CCV.modeling(f$y, f$x, f$xy, DataSplitTable = f$folds,
    ESM = 'NO', models.sdm = 'GLM', minNbPredictors = 2, VarImport = 0, modeling.id = 'glm')
  expect_identical(.Random.seed, before)
  expect_length(r, 12)
  expect_identical(r$DataSplitTable, f$folds)
  expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]], c('z', 'a'))
  for (s in c('z', 'a')) {
    saved <- captured[[match(s, c('z', 'a'))]]
    expect_false(dir.exists(file.path('glm', s)))
    for (j in 1:2) {
      expected <- ccv.glm.oracle(f$y[[s]], f$x, f$folds[, j])
      expect_equal(unname(saved$predictions[, j]), unname(expected$predictions))
      expect_equal(unname(stats::coef(saved$fits[[j]])), unname(stats::coef(expected$fit)))
      expect_equal(saved$fits[[j]]$prior.weights, expected$fit$prior.weights)
      expect_equal(unname(saved$weights[j]), 1)
      expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions[s, seq_len(sum(f$folds[, j])), j]),
        unname(expected$predictions[f$folds[, j]]))
      expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[s, seq_len(sum(!f$folds[, j])), j]),
        unname(expected$predictions[!f$folds[, j]]))
      expect_equal(unname(r$singleSpecies.ensembleEvaluationScore[, s, j]), unname(saved$validation[, j]))
    }
  }
  expect_true(all(is.na(r$singleSpecies.ensembleVariableImportance)))
  expect_true(all(is.nan(r$allSites.averagePredictions.eval[, 'excluded'])))
  expect_identical(r$output.files, character())
  expect_equal(ccv.test.roundtrip(r), r)
})

test_that('native GLM score and permutation arithmetic have independent oracles', {
  f <- ccv.glm.fixture()
  set.seed(55)
  r <- ecospat:::.ecospat.ccv.glm(f$y$z, f$x, f$folds, 'AUC', 2)
  set.seed(55)
  for (j in 1:2) {
    p <- ccv.glm.oracle(f$y$z, f$x, f$folds[, j])
    for (v in names(f$x)) {
      scores <- replicate(2, {
        shuffled <- f$x; shuffled[[v]] <- shuffled[[v]][sample.int(nrow(shuffled))]
        pred <- round(1000 * predict(p$fit, shuffled, type = 'response'))
        1 - max(round(cor(p$predictions, pred), 6), 0)
      })
      expect_equal(r$importance[v, j], round(mean(scores), 2))
    }
    ev <- !f$folds[, j]; yy <- f$y$z[ev]; pp <- p$predictions[ev]
    auc <- mean(outer(pp[yy == 1], pp[yy == 0], '>')) + .5 * mean(outer(pp[yy == 1], pp[yy == 0], '=='))
    expect_equal(r$validation['AUC', j], round(auc, 3))
    for (metric in c('KAPPA', 'TSS')) {
      cut <- r$thresholds[metric, j]; b <- pp > cut
      tp <- sum(b & yy == 1); tn <- sum(!b & yy == 0)
      fp <- sum(b & yy == 0); fn <- sum(!b & yy == 1); n <- length(yy)
      chance <- ((tp + fp)*(tp + fn) + (tn + fn)*(tn + fp))/n^2
      score <- if (metric == 'TSS') tp/(tp+fn)+tn/(tn+fp)-1 else ((tp+tn)/n-chance)/(1-chance)
      expect_equal(r$validation[metric, j], round(score, 3))
    }
  }
  expected.state <- .Random.seed
  set.seed(55)
  ecospat:::.ecospat.ccv.glm(f$y$z, f$x, f$folds, 'AUC', 2)
  expect_identical(.Random.seed, expected.state)
})

test_that('native SDM GLM rejects unsupported settings and keeps failed slots missing', {
  f <- ccv.glm.fixture()
  withr::local_dir(withr::local_tempdir())
  expect_error(ecospat:::ecospat.CCV.modeling(f$y, f$x, f$xy, DataSplitTable = f$folds,
    ESM = 'NO', models.sdm = 'GLM', modeling.options.sdm = list(), modeling.id = 'custom'), 'options')
  x <- f$x; x[,] <- 1
  expect_warning(r <- ecospat:::.ecospat.ccv.glm(f$y$z, x, f$folds[, 1, drop = FALSE], 'AUC', 0), 'unavailable')
  expect_true(all(is.na(r$predictions)))
  expect_true(all(is.na(r$validation)))
  expect_true(all(is.na(r$weights)))
})

test_that('hybrid native SDM GLM preserves ESM inputs, identities and caller RNG', {
  data('ecospat_test_niche_inv', package = 'ecospat', envir = environment())
  x <- ecospat_test_niche_inv
  a <- which(x$species_occ == 0); p <- which(x$species_occ == 1)
  x <- x[sort(c(a[round(seq(1, length(a), length.out = 60))],
    p[round(seq(1, length(p), length.out = 30))])), ]
  folds <- matrix(TRUE, 90, 2, dimnames = list(rownames(x), paste0('_allData_RUN', 1:2)))
  for (v in 0:1) {
    sites <- which(x$species_occ == v)
    folds[sites[seq(2, length(sites), 3)], 1] <- FALSE
    folds[sites[seq(1, length(sites), 4)], 2] <- FALSE
  }
  f <- list(x = setNames(x[c('aetpet', 'gdd', 'p')], c('a', 'b', 'c')),
    y = data.frame(z = rep(0:1, 45), a = rep(1:0, 45), rare = x$species_occ,
      excluded = 0, row.names = rownames(x)), xy = x[c('x', 'y')], folds = folds)
  withr::local_dir(withr::local_tempdir())
  engine <- ecospat.ESM.Modeling
  ensemble <- ecospat.ESM.EnsembleModeling
  captured <- list(); start <- NULL
  local_mocked_bindings(ecospat.ESM.Modeling = function(data, ...) {
    start <<- .Random.seed
    captured$input <<- data
    result <- engine(data, ...)
    captured$fit <<- result
    result
  }, .package = 'ecospat')
  set.seed(164); initial <- .Random.seed
  r <- ecospat:::ecospat.CCV.modeling(f$y, f$x, f$xy, DataSplitTable = f$folds,
    minNbPredictors = 7, ESM = 'YES', models.sdm = 'GLM', models.esm = 'GLM',
    VarImport = 0, modeling.id = 'hybrid')
  final <- .Random.seed
  expect_identical(start, initial)
  expect_identical(captured$input$species, 'rare')
  expect_identical(captured$input$response, as.numeric(f$y$rare))
  expect_identical(captured$input$predictors, f$x)
  expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]], c('a', 'rare', 'z'))
  assign('.Random.seed', start, envir = .GlobalEnv)
  direct <- engine(list(response = f$y$rare, predictors = f$x, species = 'rare'),
    DataSplitTable = f$folds, models = 'GLM', weighting.score = 'AUC', Prevalence = NULL,
    modeling.id = 'ccv', outdir = 'direct')
  ef <- ensemble(direct, models = 'GLM', weighting.score = 'AUC', pooled.evaluation = FALSE)
  expect_identical(.Random.seed, final)
  for (j in 1:2) {
    p <- ef$ESM.fit[[paste0('RUN', j, '_GLM_ESM')]]
    expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions['rare', seq_len(sum(f$folds[, j])), j]), unname(p[f$folds[, j]]))
    expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions['rare', seq_len(sum(!f$folds[, j])), j]), unname(p[!f$folds[, j]]))
    score <- ef$ESM.evaluations[ef$ESM.evaluations$RUN == paste0('RUN', j), c('Kappa', 'TSS', 'AUC')]
    expect_equal(unname(r$singleSpecies.ensembleEvaluationScore[, 'rare', j]), as.numeric(score[1, ]))
    for (s in c('z', 'a')) {
      oracle <- ccv.glm.oracle(f$y[[s]], f$x, f$folds[, j])
      expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[s, seq_len(sum(!f$folds[, j])), j]), unname(oracle$predictions[!f$folds[, j]]))
    }
  }
  expect_false(dir.exists('hybrid/z'))
  expect_false(dir.exists('hybrid/excluded'))
})

test_that('single SDM species and one run retain all CCV dimensions', {
  f <- ccv.glm.fixture()
  withr::local_dir(withr::local_tempdir())
  r <- ecospat:::ecospat.CCV.modeling(f$y['z'], f$x, f$xy, DataSplitTable = f$folds[, 2, drop = FALSE],
    minNbPredictors = 2, ESM = 'NO', models.sdm = 'GLM', VarImport = 0, modeling.id = 'single')
  expect_identical(dim(r$singleSpecies.ensembleEvaluationScore), c(3L, 1L, 1L))
  expect_identical(dim(r$singleSpecies.evaluationSites.ensemblePredictions), c(1L, 24L, 1L))
  p <- ccv.glm.oracle(f$y$z, f$x, f$folds[, 2])$predictions
  expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[1, , 1]), unname(p[!f$folds[, 2]]))
})

# Recorded from real biomod2 4.2-6-2 bigboss GLM fits (not the failing
# single-algorithm ensemble wrapper), using its saved historical R library.
test_that('native full GLM matches the historical effective model reference', {
  data('ecospat_test_niche_inv', package = 'ecospat', envir = environment())
  x <- ecospat_test_niche_inv
  a <- which(x$species_occ == 0); p <- which(x$species_occ == 1)
  x <- x[sort(c(a[round(seq(1, length(a), length.out = 60))],
    p[round(seq(1, length(p), length.out = 30))])), ]
  y <- x$species_occ
  folds <- matrix(TRUE, 90, 2)
  for (v in 0:1) {
    sites <- which(y == v)
    folds[sites[seq(2, length(sites), 3)], 1] <- FALSE
    folds[sites[seq(1, length(sites), 4)], 2] <- FALSE
  }
  native <- ecospat:::.ecospat.ccv.glm(y, x[c('aetpet', 'gdd', 'p')], folds, 'AUC', 0)
  historical.predictions <- structure(c(63, 1, 0, 0, 3, 0, 0, 943, 0, 0, 0, 0, 0, 69, 0,
0, 997, 0, 208, 0, 0, 878, 1, 724, 0, 0, 12, 0, 0, 3, 489, 22,
5, 2, 991, 20, 83, 997, 44, 13, 3, 971, 998, 103, 964, 991, 33,
41, 977, 99, 15, 974, 1000, 164, 74, 35, 214, 943, 1000, 128,
160, 63, 158, 986, 323, 301, 949, 626, 933, 730, 683, 883, 998,
832, 391, 385, 999, 913, 991, 308, 926, 944, 407, 555, 943, 737,
889, 940, 617, 56, 1000, 79, 0, 0, 1, 0, 0, 927, 0, 0, 0, 0,
0, 97, 0, 0, 1000, 0, 73, 0, 0, 609, 0, 647, 0, 0, 0, 0, 0, 1,
267, 6, 1, 0, 1000, 8, 10, 1000, 15, 2, 0, 930, 1000, 70, 973,
1000, 3, 29, 954, 79, 1, 890, 1000, 151, 14, 7, 201, 739, 1000,
64, 83, 5, 94, 975, 287, 326, 899, 858, 899, 762, 619, 926, 1000,
817, 364, 370, 1000, 962, 999, 340, 972, 898, 343, 670, 913,
833, 816, 684, 399, 64), dim = c(90L, 2L))

  expect_equal(unname(native$predictions), historical.predictions)
  expect_equal(unname(native$calibration), matrix(c(.769, .800, .964, .820, .822, .973), 3))
  expect_equal(unname(native$validation), matrix(c(.791, .800, .950, .506, .800, .912), 3))
  expect_equal(unname(native$thresholds), matrix(c(702, 258, 257.5, 874, 308, 306.5), 3))
  for (j in 1:2) {
    expect_equal(unname(native$fits[[j]]$prior.weights), ifelse(y[folds[, j]] == 1, 2, 1))
    expect_equal(length(coef(native$fits[[j]])), 7)
  }
})

test_that('a failed SDM run does not misassociate the remaining run', {
  f <- ccv.glm.fixture()
  oracle <- ccv.glm.oracle(f$y$z, f$x, f$folds[, 2])
  good <- ecospat:::.ecospat.ccv.glm(f$y$z, f$x, f$folds, 'AUC', 0)$fits[[2]]
  calls <- 0L
  local_mocked_bindings(glm = function(...) {
    calls <<- calls + 1L
    if (calls == 1L) stop('deliberate fit failure')
    good
  }, .package = 'stats')
  expect_warning(r <- ecospat:::.ecospat.ccv.glm(f$y$z, f$x, f$folds, 'AUC', 0), 'deliberate fit failure')
  expect_true(all(is.na(r$predictions[, 1])))
  expect_true(all(is.na(r$validation[, 1])))
  expect_true(all(is.finite(r$predictions[, 2])))
  expect_equal(unname(r$predictions[, 2]), unname(oracle$predictions))
})

test_that('nonpositive ensemble selection is retained as unavailable', {
  f <- ccv.glm.fixture()
  # Validation predictions deliberately oppose the observed response, whereas
  # calibration predictions retain useful skill. Selection must use validation.
  local_mocked_bindings(predict = function(object, newdata, ...) {
    p <- .1 + .8 * f$y$z
    p[!f$folds[, 1]] <- 1 - p[!f$folds[, 1]]
    p
  }, .package = 'stats')
  expect_warning(r <- ecospat:::.ecospat.ccv.glm(f$y$z, f$x, f$folds[, 1, drop = FALSE], 'TSS', 0), 'ensemble selection')
  expect_true(r$model.validation['TSS', 1] <= 0)
  expect_true(all(is.na(r$predictions)))
  expect_true(all(is.na(r$weights)))
})

test_that('historical numeric quadratic and factor main effects are preserved', {
  f <- ccv.glm.fixture()
  f$x$c <- factor(rep(c('dry', 'wet', 'middle', 'dry', 'middle', 'wet', 'dry'), length.out = nrow(f$x)))
  r <- ecospat:::.ecospat.ccv.glm(f$y$z, f$x, f$folds, 'AUC', 0)
  d <- data.frame(response = f$y$z, f$x)
  for (j in 1:2) {
    fit <- glm(response ~ a + I(a^2) + b + I(b^2) + c, d[f$folds[, j], ],
      family = binomial(), weights = rep(1, sum(f$folds[, j])), mustart = rep(.5, sum(f$folds[, j])),
      control = glm.control(maxit = 50, epsilon = 1e-8))
    expect_equal(unname(r$predictions[, j]), unname(round(1000 * predict(fit, d, type = 'response'))))
  }
})
