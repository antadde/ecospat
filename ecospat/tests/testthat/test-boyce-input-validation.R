boyce.input.fit <- c(0, .25, .5, .75, 1)
boyce.input.obs <- c(.5, 1)

test_that("numeric suitability inputs must be finite vectors", {
  invalid <- list(NULL, "0.5", TRUE, list(.5), data.frame(x = .5),
    matrix(.5), array(.5, c(1, 1, 1)), factor("x"), .5 + 0i, new.env())
  for (value in invalid) {
    expect_error(ecospat::ecospat.boyce(value, boyce.input.obs, PEplot = FALSE), "fit.*numeric")
    expect_error(ecospat::ecospat.boyce(boyce.input.fit, value, PEplot = FALSE), "obs.*numeric")
  }
  for (value in c(NA_real_, NaN, Inf, -Inf)) {
    expect_error(ecospat::ecospat.boyce(c(0, value, 1), boyce.input.obs,
      PEplot = FALSE), "fit.*finite")
    expect_error(ecospat::ecospat.boyce(boyce.input.fit, c(.5, value),
      PEplot = FALSE), "obs.*finite")
  }
  expect_error(ecospat::ecospat.boyce(obs = boyce.input.obs), "fit.*supplied")
  expect_error(ecospat::ecospat.boyce(boyce.input.fit), "obs.*supplied")
  expect_error(ecospat::ecospat.boyce(numeric(), boyce.input.obs), "fit.*nonempty")
})

test_that("empty numeric observations retain empty diagnostics and safe plots", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (nclass in c(0, 1, 2)) for (method in c("spearman", "pearson", "kendall")) {
    expect_no_warning(a <- ecospat::ecospat.boyce(boyce.input.fit, numeric(),
      nclass = nclass, method = method, PEplot = FALSE))
    expect_no_warning(b <- ecospat::ecospat.boyce(boyce.input.fit, numeric(),
      nclass = nclass, method = method, PEplot = TRUE))
    expect_identical(a, b)
    expect_length(a$F.ratio, 0)
    expect_length(a$HS, 0)
    expect_true(is.na(a$cor))
  }
})

test_that("nclass is checked before conditions without changing valid partitions", {
  invalid <- list(NULL, numeric(), NA_real_, NaN, Inf, -Inf, "0", TRUE,
    list(2), matrix(2), 1 + 0i, c(NA_real_, .5), c(.25, Inf))
  for (value in invalid) expect_error(ecospat::ecospat.boyce(
    boyce.input.fit, boyce.input.obs, nclass = value, PEplot = FALSE), "nclass.*finite numeric")
  for (value in c(-1, .5, 1.5)) expect_error(ecospat::ecospat.boyce(
    boyce.input.fit, boyce.input.obs, nclass = value, PEplot = FALSE), "positive integer")
  for (value in list(c(.25, .25), c(0, .5), c(.5, 1), c(-1, .5))) {
    expect_error(ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
      nclass = value, PEplot = FALSE), "duplicate|strictly inside")
  }
  expect_no_warning(a <- ecospat::ecospat.boyce(boyce.input.fit, c(.75, 1),
    nclass = c(.75, .25), PEplot = FALSE))
  expect_equal(a$F.ratio, c(0, 0, 2.5))
  expect_equal(a$HS, c(.125, .5, .875))
  expect_equal(a$cor, 1)
})

test_that("moving-window width rejects invalid values instead of clamping", {
  invalid <- list(NULL, numeric(), NA_real_, NaN, Inf, -Inf, 0, -.1, 2,
    c(.1, .2), "bad", c("default", "default"), TRUE, list(.1), matrix(.1), .1 + 0i)
  for (value in invalid) expect_error(ecospat::ecospat.boyce(
    boyce.input.fit, boyce.input.obs, window.w = value, PEplot = FALSE), "window.w")
  expect_warning(expect_error(ecospat::ecospat.boyce(rep(.5, 3), c(0, 1),
    PEplot = FALSE), "default.*zero.*nondegenerate"),
    "^Presence suitability values fall outside the background range; observations and the combined suitability domain are retained$")
})

test_that("moving-window resolution must be a positive finite integer scalar", {
  invalid <- list(NULL, numeric(), NA_real_, NaN, Inf, -Inf, 0, -1, .5,
    c(1, 2), "100", TRUE, list(2), matrix(2), 1 + 0i)
  for (value in invalid) expect_error(ecospat::ecospat.boyce(
    boyce.input.fit, boyce.input.obs, res = value, PEplot = FALSE), "res.*positive integer")
  expect_no_warning(a <- ecospat::ecospat.boyce(c(0, .5, 1), 1,
    window.w = .5, res = 1, PEplot = FALSE))
  expect_equal(a$HS, c(.25, .75))
  expect_equal(a$F.ratio, c(0, 1.5))
  expect_equal(a$cor, 1)
})

test_that("fixed classes ignore irrelevant moving-window arguments", {
  reference <- ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
    nclass = 2, PEplot = FALSE)
  for (value in list(NULL, NA_real_, Inf, -1, "bad", c(1, 2), new.env())) {
    expect_no_warning(a <- ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
      nclass = 2, window.w = value, res = value, PEplot = FALSE))
    expect_identical(a, reference)
  }
})

test_that("constant predictions and full-range windows retain one undefined interval", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (method in c("spearman", "pearson", "kendall")) for (duplicate in c(TRUE, FALSE)) {
    for (plot in c(TRUE, FALSE)) {
      expect_no_warning(a <- ecospat::ecospat.boyce(rep(.5, 4), rep(.5, 2),
        method = method, rm.duplicate = duplicate, PEplot = plot))
      expect_identical(a, list(F.ratio = 1, cor = NA_real_, HS = .5))
      expect_no_warning(b <- ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
        window.w = 1, res = 1, method = method, rm.duplicate = duplicate, PEplot = plot))
      expect_identical(b, list(F.ratio = 1, cor = NA_real_, HS = .5))
    }
  }
})

test_that("boolean flags preserve numeric zero and one but reject ambiguity", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (plot in 0:1) for (duplicate in 0:1) {
    expect_no_warning(a <- ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
      nclass = 2, PEplot = plot, rm.duplicate = duplicate))
    b <- ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
      nclass = 2, PEplot = as.logical(plot), rm.duplicate = as.logical(duplicate))
    expect_identical(a, b)
  }
  invalid <- list(NULL, logical(), NA, NaN, Inf, -Inf, -1, 2, c(TRUE, FALSE),
    "TRUE", list(TRUE), matrix(TRUE), 1 + 0i)
  for (name in c("PEplot", "rm.duplicate")) for (value in invalid) {
    args <- list(fit = boyce.input.fit, obs = boyce.input.obs, nclass = 1, PEplot = FALSE)
    args[[name]] <- value
    # NULL must remain an explicit argument in do.call.
    if (is.null(value)) args[name] <- list(NULL)
    expect_error(do.call(ecospat::ecospat.boyce, args), paste0(name, ".*TRUE or FALSE"))
  }
})

test_that("methods are validated even when correlation cannot be calculated", {
  for (value in list(NULL, character(), NA_character_, "bad", "", 1,
                     c("spearman", "pearson"), list("spearman"))) {
    expect_error(ecospat::ecospat.boyce(boyce.input.fit, numeric(),
      method = value, PEplot = FALSE), "method|arg")
  }
  for (method in c("spearman", "pearson", "kendall")) {
    a <- ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
      nclass = 2, method = method, PEplot = FALSE)
    b <- ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
      nclass = 2, method = substr(method, 1, 1), PEplot = FALSE)
    expect_identical(a, b)
    expect_equal(a$cor, 1)
  }
})

test_that("finite suitability scales and names remain supported", {
  for (scale in c(1, 1000)) {
    for (method in c("spearman", "pearson", "kendall")) {
      a <- ecospat::ecospat.boyce(setNames(boyce.input.fit * scale, letters[1:5]),
        boyce.input.obs * scale, nclass = 2, method = method, PEplot = FALSE)
      expect_equal(a$F.ratio, round(c(0, 5 / 3), 10))
      expect_equal(a$HS, c(.25, .75) * scale)
      expect_equal(a$cor, 1)
    }
  }
  a <- ecospat::ecospat.boyce(boyce.input.fit - 1, boyce.input.obs - 1,
    nclass = 2, PEplot = FALSE)
  expect_equal(a$F.ratio, round(c(0, 5 / 3), 10))
  expect_equal(a$HS, c(-.75, -.25))
})

test_that("valid single-layer raster vectors and coordinates retain their behavior", {
  skip_if_not_installed("terra")
  raster <- terra::rast(nrows = 1, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 1)
  terra::values(raster) <- boyce.input.fit
  xy <- terra::xyFromCell(raster, c(3, 5))
  reference <- ecospat::ecospat.boyce(boyce.input.fit, boyce.input.obs,
    nclass = 2, PEplot = FALSE)
  for (obs in list(boyce.input.obs, xy, as.data.frame(xy))) {
    expect_no_warning(a <- ecospat::ecospat.boyce(raster, obs,
      nclass = 2, PEplot = FALSE))
    expect_identical(a, reference)
  }
})
