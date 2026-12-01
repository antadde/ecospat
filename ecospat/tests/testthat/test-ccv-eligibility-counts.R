ccv.eligibility.fixture <- function(counts = rbind(stable = c(6, 10), boundary = c(6, 6),
    esm.rescued = c(4, 10), low = c(3, 3), all.presence = c(12, 20),
    all.absence = c(0, 0), presence.only = c(8, 18), absence.only = c(2, 4),
    singleton.trap = c(4, 18)), sizes = c(12L, 20L)) {
  sites <- paste0("site", rev(seq_len(sum(sizes))))
  data <- as.data.frame(lapply(seq_len(nrow(counts)), function(s)
    unlist(lapply(seq_along(sizes), function(r) c(rep(1, counts[s, r]), rep(0, sizes[r] - counts[s, r]))))))
  names(data) <- rownames(counts); rownames(data) <- sites
  folds <- matrix(FALSE, sum(sizes), length(sizes),
    dimnames = list(sites, paste0("shared", rev(seq_along(sizes)))))
  blocks <- rep(seq_along(sizes), sizes)
  for (r in seq_along(sizes)) folds[blocks == r, r] <- TRUE
  list(data = data, folds = folds)
}

ccv.eligibility.oracle <- function(data, folds) {
  p <- a <- matrix(0, ncol(data), ncol(folds), dimnames = list(names(data), colnames(folds)))
  for (s in seq_len(ncol(data))) for (r in seq_len(ncol(folds))) {
    selected <- data[folds[, r], s]
    p[s, r] <- sum(selected == 1)
    a[s, r] <- sum(selected == 0)
  }
  sdm <- esm <- rep(TRUE, ncol(data))
  for (s in seq_len(ncol(data))) for (r in seq_len(ncol(folds))) {
    sdm[s] <- sdm[s] && p[s, r] >= 6 && a[s, r] >= 6
    esm[s] <- esm[s] && p[s, r] >= 4 && a[s, r] >= 4
  }
  list(p = p, a = a, sdm = names(data)[sdm], esm = names(data)[esm])
}

# Evaluate actual production counting and eligibility expressions, before any
# fitting/allocation/files. No replacement eligibility implementation is used.
ccv.eligibility.production <- function(fixture, mode) {
  expressions <- as.list(body(ecospat:::ecospat.CCV.modeling))[-1]
  assignment <- function(name) Filter(function(e) is.call(e) && identical(e[[1]], quote(`<-`)) &&
    identical(e[[2]], as.name(name)), expressions)
  env <- list2env(list(sp.data = fixture$data, DataSplitTable = fixture$folds,
    minNbPredictors = 2, NbPredictors = 3), parent = asNamespace("ecospat"))
  eval(assignment("create.SpRunMatrix")[[1]], env)
  eval(assignment("SpRunMatrix")[[1]], env)
  # Compute absence counts before checking class-count requirements.
  for (expression in assignment("AbsRunMatrix")) eval(expression, env)
  branch <- Filter(function(e) is.call(e) && identical(e[[1]], quote(`if`)) &&
    identical(e[[2]], substitute(ESM == m, list(m = mode))), expressions)[[1]]
  statements <- as.list(branch[[3]])[-1]
  allocation <- which(vapply(statements, function(e) is.call(e) && identical(e[[1]], quote(`<-`)) &&
    identical(e[[2]], quote(speciesData.calibration)), logical(1)))
  messages <- character()
  withCallingHandlers(eval(as.call(c(quote(`{`), statements[seq_len(allocation - 1L)])), env),
    message = function(c) {messages <<- c(messages, conditionMessage(c)); invokeRestart("muffleMessage")})
  env
}

ccv.eligibility.check <- function(fixture, mode) {
  oracle <- ccv.eligibility.oracle(fixture$data, fixture$folds)
  set.seed(123); rng <- .Random.seed
  result <- ccv.eligibility.production(fixture, mode)
  expect_equal(result$SpRunMatrix, oracle$p, tolerance = 0)
  expect_equal(result$AbsRunMatrix, oracle$a, tolerance = 0)
  expect_identical(dim(result$SpRunMatrix), c(ncol(fixture$data), ncol(fixture$folds)))
  expect_identical(dim(result$AbsRunMatrix), dim(result$SpRunMatrix))
  expected <- if (mode == "NO") oracle$sdm else if (mode == "ALL") oracle$esm else sort(union(oracle$sdm, oracle$esm))
  expect_identical(result$sp.names.ok, expected)
  if (mode == "YES") {
    expect_identical(result$sp.names.bm.ok, oracle$sdm)
    expect_identical(as.character(result$sp.names.esm.ok), setdiff(oracle$esm, oracle$sdm))
  }
  expect_identical(setdiff(names(fixture$data), result$sp.names.ok), setdiff(names(fixture$data), expected))
  expect_identical(.Random.seed, rng)
}

for (mode in c("NO", "ALL", "YES")) local({
  selected <- mode
  test_that(paste("CCV counts correct unequal-fold false exclusions in", selected), {
    ccv.eligibility.check(ccv.eligibility.fixture(), selected)
  })
  test_that(paste("CCV equal-fold exact boundaries and class failures in", selected), {
    f <- ccv.eligibility.fixture(rbind(boundary = c(6, 6), esm.boundary = c(4, 4), absence.boundary = c(8, 8),
      below = c(3, 3), trap = c(4, 10), all.presence = c(12, 12), all.absence = c(0, 0)), c(12L, 12L))
    ccv.eligibility.check(f, selected)
  })
  test_that(paste("CCV single-species eligibility retains dimensions in", selected), {
    for (counts in list(c(6, 10), c(4, 10), c(4, 18), c(0, 0), c(12, 20))) {
      f <- ccv.eligibility.fixture(matrix(counts, nrow = 1, dimnames = list("species.only", NULL)))
      ccv.eligibility.check(f, selected)
    }
  })
  test_that(paste("CCV eligibility retains one-run dimensions in", selected), {
    f <- ccv.eligibility.fixture(matrix(c(6, 4, 0), ncol = 1,
      dimnames = list(c("sdm", "esm", "excluded"), NULL)), 12L)
    ccv.eligibility.check(f, selected)
  })
})

test_that("hybrid singleton absence failures cannot be admitted by minimum presences", {
  for (sizes in list(c(12L, 20L), c(12L, 12L))) {
    trap <- if (sizes[2] == 20) 18 else 10
    for (extra in c(FALSE, TRUE)) {
      counts <- rbind(boundary = c(6, 6), trap = c(4, trap))
      if (extra) counts <- rbind(counts, excluded = c(1, 1))
      fixture <- ccv.eligibility.fixture(counts, sizes)
      ccv.eligibility.check(fixture, "YES")
      result <- ccv.eligibility.production(fixture, "YES")
      expect_false("trap" %in% result$sp.names.ok)
      expect_identical(result$sp.names.bm.ok, "boundary")
    }
  }
})

test_that("correct constrained candidates stop at the first actual all-species success", {
  data <- data.frame(z = rep(c(1, 0), 4), a = rep(c(0, 1), 4))
  set.seed(1)
  first <- ecospat:::ecospat.CCV.createDataSplitTable(3, 67, "cross-validation", 8)
  dimnames(first) <- NULL
  first.rng <- .Random.seed
  second <- ecospat:::ecospat.CCV.createDataSplitTable(3, 67, "cross-validation", 8)
  dimnames(second) <- NULL
  second.rng <- .Random.seed
  # Independent direct class counts establish why the old approximation failed.
  oracle <- ccv.eligibility.oracle(data, first)
  expect_true(all(oracle$p >= 2 & oracle$a >= 2))
  expect_true(any(min(colSums(first)) - oracle$p < 2))
  set.seed(1)
  expect_message(result <- ecospat:::ecospat.CCV.createDataSplitTable(3, 67, "cross-validation", 8,
    sp.data = data, minNbPresences = 2, minNbAbsences = 2, maxNbTry = 10), NA)
  expect_identical(result, first)
  expect_identical(.Random.seed, first.rng)
  expect_false(identical(result, second))
  expect_false(identical(.Random.seed, second.rng))
})


test_that("correct best-candidate ranking can change partitions without changing RNG", {
  data <- data.frame(z = rep(c(1, 0), 4), a = rep(c(0, 1), 4), impossible = 0)
  set.seed(1)
  candidates <- lapply(1:3, function(i) {
    candidate <- ecospat:::ecospat.CCV.createDataSplitTable(3, 67, "cross-validation", 8)
    dimnames(candidate) <- NULL
    candidate
  })
  budget.rng <- .Random.seed
  dropped <- vapply(candidates, function(candidate) {
    counts <- ccv.eligibility.oracle(data, candidate)
    sum(!apply(counts$p >= 2 & counts$a >= 2, 1, all))
  }, integer(1))
  expect_identical(which.min(dropped), 1L)
  expect_true(all(dropped >= 1))
  set.seed(1)
  expect_message(result <- ecospat:::ecospat.CCV.createDataSplitTable(3, 67, "cross-validation", 8,
    sp.data = data, minNbPresences = 2, minNbAbsences = 2, maxNbTry = 3), "impossible")
  expect_identical(result, candidates[[1]])
  expect_identical(.Random.seed, budget.rng)
})
