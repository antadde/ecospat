# Independent counts for the approved left-closed partition (final upper closed).
boyce.fixed.fixtures <- list(
  one_class = list(fit = c(0, .25, .5, .75, 1), obs = c(.5, 1), nclass = 1,
    background = 5, presence = 2, ratio = 1, HS = .5,
    selected = c(spearman = NA_real_, pearson = NA_real_, kendall = NA_real_),
    all = c(spearman = NA_real_, pearson = NA_real_, kendall = NA_real_), scales = c(1, 1000)),
  two_classes = list(fit = c(0, .25, .5, .75, 1), obs = c(.5, 1), nclass = 2,
    background = c(2, 3), presence = c(0, 2), ratio = c(0, round(5 / 3, 10)),
    HS = c(.25, .75), selected = c(spearman = 1, pearson = 1, kendall = 1),
    all = c(spearman = 1, pearson = 1, kendall = 1), scales = c(1, 1000)),
  five_classes = list(fit = c(0, .125, .25, .5, .75, .875, 1),
    obs = c(.25, rep(.5, 2), rep(.75, 3), rep(.875, 4), rep(1, 4)), nclass = 5,
    background = c(2, 1, 1, 1, 2), presence = c(0, 1, 2, 3, 8),
    ratio = c(0, .5, 1, 1.5, 2), HS = c(.1, .3, .5, .7, .9),
    selected = c(spearman = 1, pearson = 1, kendall = 1),
    all = c(spearman = 1, pearson = 1, kendall = 1), scales = c(1, 1000)),
  unequal_manual = list(fit = c(0, .25, .5, .75, 1), obs = c(.75, 1),
    nclass = c(.25, .75), background = c(1, 2, 2), presence = c(0, 0, 2),
    ratio = c(0, 0, 2.5), HS = c(.125, .5, .875),
    selected = c(spearman = 1, pearson = 1, kendall = 1),
    # Pearson uses HS midpoints: cor(c(0,0,2.5), c(.125,.5,.875)) = sqrt(3)/2.
    all = c(spearman = .866, pearson = .866, kendall = .816), scales = c(1, 1000)),
  five_binary_boundaries = list(fit = seq(0, .625, .0625),
    obs = seq(0, .625, .125), nclass = 5,
    background = c(2, 2, 2, 2, 3), presence = c(1, 1, 1, 1, 2),
    ratio = round(c(rep(11 / 12, 4), 11 / 9), 10),
    HS = c(.0625, .1875, .3125, .4375, .5625),
    selected = c(spearman = 1, pearson = 1, kendall = 1),
    all = c(spearman = .707, pearson = .707, kendall = .632), scales = c(1, 1600))
)

for (case.name in names(boyce.fixed.fixtures)) {
  test_that(paste("Boyce fixed partition counts and scores:", case.name), {
    case <- boyce.fixed.fixtures[[case.name]]
    expect_equal(sum(case$background), length(case$fit))
    expect_equal(sum(case$presence), length(case$obs))
    expect_equal(round((case$presence / length(case$obs)) /
      (case$background / length(case$fit)), 10), case$ratio)
    for (scale in case$scales) for (method in c("spearman", "pearson", "kendall")) {
      for (remove in c(TRUE, FALSE)) {
        cuts <- if (length(case$nclass) == 1) case$nclass else case$nclass * scale
        expect_no_warning(result <- ecospat::ecospat.boyce(
          case$fit * scale, case$obs * scale, nclass = cuts,
          PEplot = FALSE, rm.duplicate = remove, method = method))
        expected <- if (remove) case$selected[method] else case$all[method]
        expect_equal(result$cor, unname(expected), info = method)
        expect_equal(result$F.ratio, case$ratio)
        expect_equal(result$HS, case$HS * scale)
        expect_length(result$F.ratio, length(case$background))
        expect_named(result, c("F.ratio", "cor", "HS"))
      }
    }
  })
}

test_that("fixed classes assign each exact boundary once, including both endpoints", {
  for (k in c(1L, 2L, 5L)) {
    # k=5 uses binary-fraction boundaries on [0,.625], then [0,1000].
    bounds <- switch(as.character(k), `1` = c(0, 1), `2` = c(0, .5, 1),
      `5` = seq(0, .625, .125))
    fit <- if (k == 5) seq(0, .625, .0625) else c(0, .25, .5, .75, 1)
    counts <- switch(as.character(k), `1` = 5, `2` = c(2, 3), `5` = c(2, 2, 2, 2, 3))
    classes <- c(seq_len(k), k)
    scales <- if (k == 5) c(1, 1600) else c(1, 1000)
    for (scale in scales) for (i in seq_along(bounds)) {
      result <- ecospat::ecospat.boyce(fit * scale, bounds[i] * scale,
        nclass = k, PEplot = FALSE, rm.duplicate = FALSE)
      expected <- numeric(k)
      expected[classes[i]] <- round(length(fit) / counts[classes[i]], 10)
      expect_equal(result$F.ratio, expected)
      expect_identical(which(result$F.ratio > 0), classes[i])
      expect_equal(sum(result$F.ratio > 0), 1)
    }
  }
})

test_that("manual cuts are sorted and exact cuts belong to their right-hand class", {
  fit <- seq(0, 1, .125)
  cuts <- c(.25, .75)
  # [0,.25), [.25,.75), [.75,1] contain 2,4,3 background values.
  counts <- c(2, 4, 3)
  for (scale in c(1, 1000)) {
    for (i in seq_along(fit)) {
      class <- c(1L, 1L, 2L, 2L, 2L, 2L, 3L, 3L, 3L)[i]
      expected <- numeric(3)
      expected[class] <- round(length(fit) / counts[class], 10)
      result <- ecospat::ecospat.boyce(fit * scale, fit[i] * scale,
        nclass = cuts * scale, PEplot = FALSE, rm.duplicate = FALSE)
      expect_equal(result$F.ratio, expected)
      expect_identical(which(result$F.ratio > 0), class)
    }
    for (method in c("spearman", "pearson", "kendall")) for (remove in c(TRUE, FALSE)) {
      ordered <- ecospat::ecospat.boyce(fit * scale, c(.75, 1) * scale,
        nclass = cuts * scale, PEplot = FALSE, method = method, rm.duplicate = remove)
      unsorted <- ecospat::ecospat.boyce(fit * scale, c(.75, 1) * scale,
        nclass = rev(cuts) * scale, PEplot = FALSE, method = method, rm.duplicate = remove)
      expect_identical(unsorted, ordered)
    }
  }
})

test_that("manual threshold validation rejects invalid cuts rather than changing them", {
  fit <- c(0, .25, .5, .75, 1)
  invalid <- list(c(NA_real_, .5), c(NaN, .5), c(Inf, .5), c(-Inf, .5), c("x", ".5"))
  for (cuts in invalid) expect_error(ecospat::ecospat.boyce(fit, c(.5, 1),
    nclass = cuts, PEplot = FALSE), "finite numeric")
  expect_error(ecospat::ecospat.boyce(fit, c(.5, 1),
    nclass = c(.25, .25), PEplot = FALSE), "duplicate")
  for (cuts in list(c(0, .5), c(.5, 1), c(-.125, .5), c(.5, 1.125))) {
    expect_error(ecospat::ecospat.boyce(fit, c(.5, 1),
      nclass = cuts, PEplot = FALSE), "strictly inside")
  }
  # A scalar is still a class count, not a single manual cut.
  expect_error(ecospat::ecospat.boyce(fit, c(.5, 1), nclass = .5,
    PEplot = FALSE), "positive integer")
})

test_that("the suitability domain still includes both background and presence values", {
  for (scale in c(1, 1000)) {
    expect_no_warning(expect_warning(
      result <- ecospat::ecospat.boyce(c(.25, .5, .75) * scale, c(0, 1) * scale,
        nclass = 2, PEplot = FALSE),
      "^Presence suitability values fall outside the background range; observations and the combined suitability domain are retained$"
    ))
    expect_equal(result$HS, c(.25, .75) * scale)
    expect_equal(result$F.ratio, c(1.5, .75))
    expect_equal(result$cor, -1)
  }
})

test_that("a valid single fixed class has undefined correlation and plots by default", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (method in c("spearman", "pearson", "kendall")) for (remove in c(TRUE, FALSE)) {
    expect_no_warning(plotted <- ecospat::ecospat.boyce(c(0, .25, .5, .75, 1),
      c(.5, 1), nclass = 1, method = method, rm.duplicate = remove))
    expect_no_warning(unplotted <- ecospat::ecospat.boyce(c(0, .25, .5, .75, 1),
      c(.5, 1), nclass = 1, PEplot = FALSE, method = method, rm.duplicate = remove))
    expect_identical(plotted, unplotted)
    expect_true(is.na(plotted$cor))
    expect_equal(plotted$F.ratio, 1)
    expect_equal(plotted$HS, .5)
  }
})


test_that("Pearson midpoints stay aligned after empty intervals and duplicate runs", {
  # Five classes: background counts (2,0,1,1,1), presence (0,0,0,1,3).
  # The empty second class drops out, then the run of two zeros retains its last member.
  fit <- c(0, .125, .5, .75, 1)
  obs <- c(.75, 1, 1, 1)
  cuts <- c(.25, .375, .625, .875)
  expected.ratio <- c(0, 0, 1.25, 3.75)
  expected.HS <- c(.125, .5, .75, .9375)
  for (remove in c(FALSE, TRUE)) {
    expect_no_warning(result <- ecospat::ecospat.boyce(fit, obs,
      nclass = cuts, method = "pearson", rm.duplicate = remove, PEplot = FALSE))
    expect_equal(result$F.ratio, expected.ratio)
    expect_equal(result$HS, expected.HS)
    # Independent centred-product calculations give .838812... and .963123....
    expect_equal(result$cor, if (remove) .963 else .839)
  }
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(plotted <- ecospat::ecospat.boyce(fit, obs,
    nclass = cuts, method = "pearson", rm.duplicate = TRUE))
  expect_identical(plotted, result)
})
