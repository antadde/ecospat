# The unconstrained public sampler supplies candidate partitions. Eligibility is
# computed independently, cell by cell, without the constrained matrix helper.
ccv.partition.oracle <- function(data, runs, method, split, pres, abs, tries, seed) {
  set.seed(seed)
  candidates <- list()
  rejected <- list()
  for (attempt in seq_len(tries)) {
    candidate <- ecospat:::ecospat.CCV.createDataSplitTable(
      runs, split, method, nrow(data))
    dimnames(candidate) <- NULL # Historical constrained output is unnamed.
    eligible <- rep(TRUE, ncol(data))
    for (species in seq_len(ncol(data))) for (run in seq_len(runs)) {
      responses <- data[candidate[, run], species]
      eligible[species] <- eligible[species] &&
        sum(responses == 1) >= pres && sum(responses == 0) >= abs
    }
    candidates[[attempt]] <- candidate
    rejected[[attempt]] <- names(data)[!eligible]
    if (all(eligible)) break
  }
  best <- which.min(lengths(rejected))
  list(partition = candidates[[best]], dropped = rejected[[best]],
       attempts = length(candidates), best = best, rng = .Random.seed)
}

ccv.check.partition <- function(data, runs, method, split, pres, abs, tries, seed) {
  oracle <- ccv.partition.oracle(data, runs, method, split, pres, abs, tries, seed)
  set.seed(seed)
  diagnostic <- if(length(oracle$dropped)) paste0(
    "The following species have insufficient calibration data in at least one run: ",
    paste(oracle$dropped, collapse = ", "), "\n") else character()
  messages <- character()
  result <- withCallingHandlers(
    ecospat:::ecospat.CCV.createDataSplitTable(runs, split, method, nrow(data),
      sp.data = data, minNbPresences = pres, minNbAbsences = abs, maxNbTry = tries),
    message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    })
  rng <- .Random.seed
  expect_identical(result, oracle$partition)
  expect_identical(dim(result), c(nrow(data), as.integer(runs)))
  expect_type(result, "logical")
  expect_identical(rng, oracle$rng)
  expect_identical(messages, diagnostic)
  oracle
}

test_that("one-species constrained partitions retain site/run dimensions", {
  one <- data.frame(species.z = rep(c(0, 1), 6), row.names = paste0("site", 12:1))
  for (runs in c(1L, 2L, 4L)) {
    oracle <- ccv.check.partition(one, runs, "split-sample", 75, 1, 1, 7, 123)
    expect_length(oracle$dropped, 0)
    expect_identical(oracle$attempts, 1L)
  }
  oracle <- ccv.check.partition(one, 3L, "cross-validation", 67, 1, 1, 7, 42)
  expect_length(oracle$dropped, 0)
  expect_identical(oracle$attempts, 1L)
})

test_that("feasible multi-species partitions preserve sampling and RNG", {
  data <- data.frame(species.z = rep(c(0, 1), 6), species.a = rep(c(1, 0, 0, 1), 3))
  for (method in c("split-sample", "cross-validation")) {
    oracle <- ccv.check.partition(data, 3L, method, 67, 1, 1, 9, 42)
    expect_length(oracle$dropped, 0)
  }
  # Rare presences require rejection of earlier candidates for this seed.
  rare <- data.frame(species.z = c(1, 1, rep(0, 6)),
                     species.a = c(0, 0, 1, 1, rep(0, 4)))
  oracle <- ccv.check.partition(rare, 2L, "split-sample", 50, 1, 1, 30, 123)
  expect_length(oracle$dropped, 0)
  expect_gt(oracle$attempts, 1)
})

test_that("impossible constraints retain the first tied best candidate and diagnostic", {
  for (sites in c(6L, 10L)) for (runs in c(1L, 3L)) {
    data <- data.frame(species.z = rep(c(0, 1), length.out = sites),
                       species.a = rep(c(1, 0), length.out = sites))
    oracle <- ccv.check.partition(data, runs, "split-sample", 50, sites, sites, 4, 19)
    expect_identical(oracle$dropped, names(data))
    expect_identical(oracle$attempts, 4L)
    expect_identical(oracle$best, 1L)
  }
})

test_that("one-species impossible cross-validation retains dimensions and RNG", {
  data <- data.frame(species.only = c(1, 0, 1, 0, 1, 0))
  oracle <- ccv.check.partition(data, 2L, "cross-validation", 50, 6, 6, 3, 42)
  expect_identical(oracle$dropped, "species.only")
  expect_identical(oracle$attempts, 3L)
  expect_identical(oracle$best, 1L)
})

test_that("partially satisfiable constraints preserve historical best-candidate selection", {
  data <- data.frame(species.z = c(1, 1, rep(0, 6)),
                     species.a = c(0, 0, 1, 1, rep(0, 4)),
                     impossible = rep(0, 8))
  oracle <- ccv.check.partition(data, 2L, "split-sample", 50, 1, 1, 12, 123)
  expect_identical(oracle$dropped, "impossible")
  expect_identical(oracle$attempts, 12L)
  expect_gt(oracle$best, 1)
})
