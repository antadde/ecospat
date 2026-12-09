boyce.raster.fixture <- function(values = c(0, .25, .5, .75, 1, NA_real_)) {
  raster <- terra::rast(nrows = 2, ncols = 3, xmin = 0, xmax = 3,
    ymin = 0, ymax = 2, crs = "EPSG:4326")
  terra::values(raster) <- values
  names(raster) <- "suitability"
  raster
}

test_that("single-layer extraction returns suitability values without identifiers", {
  raster <- boyce.raster.fixture()
  xy <- terra::xyFromCell(raster, c(3, 5, 3))
  extracted <- terra::extract(raster, xy)
  expect_identical(dim(extracted), c(3L, 1L))
  expect_identical(names(extracted), "suitability")
  expect_equal(extracted[[1]], c(.5, 1, .5))
  expected <- list(F.ratio = round(c(0, 5 / 3), 10), cor = 1,
    HS = c(.25, .75))
  for (obs in list(c(.5, 1, .5), xy, as.data.frame(xy))) {
    expect_no_warning(a <- ecospat::ecospat.boyce(raster, obs,
      nclass = 2, PEplot = FALSE))
    expect_identical(a, expected)
  }
  # Repeated coordinates remain three presence records, not two unique cells.
  xy <- terra::xyFromCell(raster, c(2, 5, 5))
  repeated <- ecospat::ecospat.boyce(raster, xy, nclass = 2, PEplot = FALSE)
  expect_equal(repeated$F.ratio, round(c(5 / 6, 10 / 9), 10))
})

test_that("missing background cells are excluded from the denominator", {
  raster <- boyce.raster.fixture(c(0, .25, .5, .75, 1, NaN))
  xy <- terra::xyFromCell(raster, c(3, 5))
  expect_no_warning(a <- ecospat::ecospat.boyce(raster, xy,
    window.w = .5, res = 2, PEplot = FALSE))
  # Three closed moving windows each contain 3/5 background cells;
  # presence frequencies are 1/2,1/2,1, independently giving 5/6,5/6,5/3.
  expect_equal(a$F.ratio, round(c(5 / 6, 5 / 6, 5 / 3), 10))
  expect_equal(a$HS, c(.25, .5, .75))
  expect_equal(a$cor, 1)
  reference <- ecospat::ecospat.boyce(c(0, .25, .5, .75, 1), c(.5, 1),
    window.w = .5, res = 2, PEplot = FALSE)
  expect_identical(a, reference)
})

test_that("multilayer rasters and unusable background values are rejected", {
  raster <- boyce.raster.fixture()
  expect_error(ecospat::ecospat.boyce(c(raster, raster + 10), c(.5, 1),
    PEplot = FALSE), "fit.*single.layer")
  empty <- terra::rast(raster)
  expect_error(ecospat::ecospat.boyce(empty, c(.5, 1), PEplot = FALSE),
    "fit.*contain values")
  for (values in list(rep(NA_real_, 6), rep(NaN, 6))) {
    expect_error(ecospat::ecospat.boyce(boyce.raster.fixture(values), .5,
      PEplot = FALSE), "fit.*usable background")
  }
  for (value in c(Inf, -Inf)) {
    expect_error(ecospat::ecospat.boyce(boyce.raster.fixture(c(0, .25, .5, .75, 1, value)),
      .5, PEplot = FALSE), "fit.*infinite")
  }
})

test_that("coordinate observations must be finite numeric two-column tables", {
  raster <- boyce.raster.fixture()
  invalid <- list(matrix(1, ncol = 1), matrix(1, ncol = 3),
    matrix("1", ncol = 2), matrix(TRUE, ncol = 2),
    matrix(1 + 0i, ncol = 2), data.frame(x = "1", y = 1),
    data.frame(x = factor("1"), y = 1), data.frame(x = TRUE, y = 1),
    data.frame(x = I(matrix(1, 1, 2)), y = 1))
  for (obs in invalid) expect_error(ecospat::ecospat.boyce(raster, obs,
    PEplot = FALSE), "obs.*two.column numeric")
  for (value in c(NA_real_, NaN, Inf, -Inf)) {
    expect_error(ecospat::ecospat.boyce(raster, matrix(c(value, 1), ncol = 2),
      PEplot = FALSE), "obs.*coordinates.*finite")
  }
})

test_that("invalid presence locations are never silently dropped", {
  raster <- boyce.raster.fixture()
  valid <- terra::xyFromCell(raster, 3)
  masked <- terra::xyFromCell(raster, 6)
  expect_error(ecospat::ecospat.boyce(raster, rbind(valid, c(100, 100)),
    PEplot = FALSE), "obs.*coordinates.*inside")
  expect_error(ecospat::ecospat.boyce(raster, rbind(valid, masked),
    PEplot = FALSE), "obs.*extract.*finite")
  for (obs in list(NULL, "0.5", TRUE, list(.5), c(.5, NA), c(.5, Inf), 1 + 0i)) {
    expect_error(ecospat::ecospat.boyce(raster, obs, PEplot = FALSE), "obs.*finite numeric")
  }
})

test_that("empty raster observations preserve empty diagnostics and plotting", {
  raster <- boyce.raster.fixture()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  reference <- ecospat::ecospat.boyce(c(0, .25, .5, .75, 1), numeric(), PEplot = FALSE)
  for (obs in list(numeric(), matrix(numeric(), ncol = 2),
                   data.frame(x = numeric(), y = numeric()))) {
    expect_no_warning(a <- ecospat::ecospat.boyce(raster, obs, PEplot = FALSE))
    expect_no_warning(b <- ecospat::ecospat.boyce(raster, obs, PEplot = TRUE))
    expect_identical(a, reference)
    expect_identical(b, a)
  }
})

test_that("valid raster plots and undefined scores retain their diagnostics", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  raster <- boyce.raster.fixture()
  xy <- terra::xyFromCell(raster, c(3, 5))
  expect_no_warning(a <- ecospat::ecospat.boyce(raster, xy, nclass = 2))
  expect_identical(a, ecospat::ecospat.boyce(raster, xy, nclass = 2, PEplot = FALSE))
  constant <- boyce.raster.fixture(rep(.5, 6))
  expect_no_warning(a <- ecospat::ecospat.boyce(constant,
    terra::xyFromCell(constant, c(1, 1))))
  expect_identical(a, list(F.ratio = 1, cor = NA_real_, HS = .5))
  # Direct suitability vectors need not be subsets of sampled background.
  gap <- boyce.raster.fixture(c(0, .25, .75, 1, NA, NA))
  expect_no_warning(expect_warning(a <- ecospat::ecospat.boyce(gap,
    c(.25, .5), nclass = 4),
    "^Boyce index is undefined: positive presence frequency with zero expected frequency$"))
  expect_equal(a$F.ratio, c(0, 2, Inf, 0))
  expect_equal(a$HS, c(.125, .375, .625, .875))
  expect_true(is.na(a$cor))
  expect_no_warning(expect_warning(b <- ecospat::ecospat.boyce(gap,
    c(.25, .5), nclass = 4, PEplot = FALSE),
    "^Boyce index is undefined: positive presence frequency with zero expected frequency$"))
  expect_identical(a, b)
  sampled <- boyce.raster.fixture(c(.25, .5, .75, NA, NA, NA))
  expect_no_warning(expect_warning(a <- ecospat::ecospat.boyce(sampled,
    c(0, 1), nclass = 2, PEplot = FALSE),
    "^Presence suitability values fall outside the background range; observations and the combined suitability domain are retained$"))
  expect_equal(a$F.ratio, c(1.5, .75))
  expect_equal(a$cor, -1)
})
