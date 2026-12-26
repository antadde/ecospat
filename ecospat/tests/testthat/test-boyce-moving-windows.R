test_that("moving Boyce windows retain the historical grid and cover the upper tail", {
  fit <- seq(0, 1, length.out = 201)
  width <- .1
  steps <- 20
  starts <- seq(0, .9, by = .9 / steps)
  ends <- starts + width
  ends[length(ends)] <- 1
  result <- ecospat::ecospat.boyce(fit, 1, window.w = width,
    res = steps, PEplot = FALSE)
  counts <- vapply(seq_along(starts), function(i)
    sum(fit >= starts[i] & fit <= ends[i]), integer(1))
  presence <- as.integer(1 >= starts & 1 <= ends)

  expect_length(result$HS, steps + 1)
  expect_equal(result$HS, (starts + ends) / 2)
  expect_equal(head(result$HS, -1), head(starts, -1) + width / 2)
  expect_equal(result$F.ratio, round(presence / (counts / length(fit)), 10))
  expect_equal(tail(result$HS, 1), .95)
  expect_gt(tail(result$F.ratio, 1), 0)
  expect_equal(result$cor, 1)
})

test_that("upper endpoint coverage is retained on probability and scaled suitability", {
  for (scale in c(1, 1000)) {
    # Binary-fraction positions give exact endpoints and independent counts.
    fit <- c(0, .125, .25, .375, .5, .625, .75, .875, 1) * scale
    result <- ecospat::ecospat.boyce(fit, scale, window.w = .5 * scale,
      res = 4, PEplot = FALSE)
    expect_length(result$HS, 5)
    expect_equal(result$HS, c(.25, .375, .5, .625, .75) * scale)
    expect_equal(result$F.ratio, c(0, 0, 0, 0, 1.8))
    expect_equal(result$cor, 1)
  }
})

test_that("restoring only the terminal window resolves the deterministic sign reversal", {
  result <- ecospat::ecospat.boyce(seq(0, 1, .1), c(0, .9, 1),
    window.w = .3, res = 5, PEplot = FALSE)
  # Independent P14A control: original interior positions unchanged, last restored.
  # The old displaced grid returned -1; these ratios retain three run endpoints
  # with ranks 2, 1, 3, giving Spearman correlation +0.5.
  expect_length(result$HS, 6)
  expect_equal(result$HS, c(.15, .29, .43, .57, .71, .85))
  expect_equal(result$F.ratio, round(c(11 / 9, 0, 0, 0, 0, 11 / 6), 10))
  expect_equal(result$cor, .5)
})

test_that("moving-window scores match all twenty independent P14A coverage controls", {
  data("ecospat_test_data", package = "ecospat")
  # P14A restored only the terminal interval on the original 101-position grid,
  # then independently counted P/E and retained the existing duplicate rule.
  expected <- c(Agrostis_capillaris = .600, Leontodon_hispidus_sl = .781,
    Dactylis_glomerata = .954, Trifolium_repens_sstr = .955,
    Geranium_sylvaticum = .852, Ranunculus_acris_sl = .912,
    Prunella_vulgaris = .407, Veronica_chamaedrys = .842,
    Taraxacum_officinale_aggr = .954, Plantago_lanceolata = .886,
    Potentilla_erecta = .302, Carex_sempervirens = .840,
    Soldanella_alpina = .813, Cynosurus_cristatus = .345,
    Campanula_scheuchzeri = .792, Festuca_pratensis_sl = .718,
    Bromus_erectus_sstr = .733, Saxifraga_oppositifolia = .914,
    Daucus_carota = .818, Pritzelago_alpina_sstr = .621)
  for (species in names(expected)) {
    fit <- ecospat_test_data[[paste0("glm_", species)]]
    obs <- fit[ecospat_test_data[[species]] == 1]
    result <- ecospat::ecospat.boyce(fit, obs, PEplot = FALSE)
    expect_equal(result$cor, unname(expected[species]), info = species)
  }
})

test_that("vector thresholds and fixed counts use the approved partition", {
  fit <- c(0, .25, .5, .75, 1)
  obs <- c(.75, 1)
  expect_no_warning(result <- ecospat::ecospat.boyce(fit, obs,
    nclass = c(.25, .75), PEplot = FALSE))
  expect_equal(result$HS, c(.125, .5, .875))
  expect_equal(result$F.ratio, c(0, 0, 2.5))
  expect_equal(result$cor, 1)

  # P14D replaces the temporary P14B legacy geometry with two proper classes.
  # [0,.5) and [.5,1] have background counts 2,3 and presence counts 0,2.
  fixed <- ecospat::ecospat.boyce(fit, c(.5, 1), nclass = 2, PEplot = FALSE)
  expect_equal(fixed$HS, c(.25, .75))
  expect_equal(fixed$F.ratio, round(c(0, 5 / 3), 10))
})

test_that("the Boyce public signature and return fields remain unchanged", {
  expect_identical(formals(ecospat::ecospat.boyce),
    as.pairlist(alist(fit = , obs = , nclass = 0, window.w = "default", res = 100,
      PEplot = TRUE, rm.duplicate = TRUE, method = "spearman")))
  result <- ecospat::ecospat.boyce(seq(0, 1, .1), c(.9, 1), PEplot = FALSE)
  expect_named(result, c("F.ratio", "cor", "HS"))
  expect_type(result$cor, "double")
  expect_length(result$cor, 1)
})
