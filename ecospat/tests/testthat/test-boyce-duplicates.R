# Counts are hand-calculated for the accepted res+1 moving-window grid.
# Correlations below use only the last position in each consecutive equal run.
boyce.duplicate.fixtures <- list(
  terminal_ones = list(
    fit = c(0, .1, .25, .5, .75, .9, 1),
    obs = c(0, 0, 0, .5, .5, .5, 1), width = .5, res = 2,
    ratio = c(1.5, 1, 1), HS = c(.25, .5, .75),
    selected = c(spearman = -1, pearson = -1, kendall = -1),
    all = c(spearman = -.866, pearson = -.866, kendall = -.816)),
  unique_terminal_one = list(
    fit = c(0, .1, .25, .5, .75, .9, 1),
    obs = c(0, 0, 0, .9, .9, 1, 1), width = .5, res = 2,
    ratio = c(.75, 0, 1), HS = c(.25, .5, .75),
    selected = c(spearman = .5, pearson = .240, kendall = .333),
    all = c(spearman = .5, pearson = .240, kendall = .333)),
  nonconsecutive_repeat = list(
    fit = c(0, .125, .375, .625, .875, 1),
    obs = c(0, .125, .375, .375, .875, 1), width = .25, res = 3,
    ratio = c(1, 2, 0, 1), HS = c(.125, .375, .625, .875),
    selected = c(spearman = -.316, pearson = -.316, kendall = -.183),
    all = c(spearman = -.316, pearson = -.316, kendall = -.183)),
  terminal_other_ratio = list(
    fit = c(0, .125, .375, .625, .875, 1),
    obs = c(rep(.125, 3), rep(.625, 5), rep(.875, 10)),
    width = .25, res = 3,
    ratio = c(.5, 0, round(5 / 3, 10), round(5 / 3, 10)),
    HS = c(.125, .375, .625, .875),
    selected = c(spearman = .5, pearson = .808, kendall = .333),
    all = c(spearman = .738, pearson = .791, kendall = .548)),
  constant_ones = list(
    fit = c(0, .125, .375, .625, .875, 1),
    obs = c(0, .125, .375, .625, .875, 1), width = .25, res = 3,
    ratio = rep(1, 4), HS = c(.125, .375, .625, .875),
    selected = c(spearman = NA_real_, pearson = NA_real_, kendall = NA_real_),
    all = c(spearman = NA_real_, pearson = NA_real_, kendall = NA_real_)),
  constant_zero = list(
    # The coarse grid has an interior gap containing the presence at .5.
    fit = c(0, .125, .5, .875, 1), obs = .5, width = .25, res = 1, uncovered = TRUE,
    ratio = c(0, 0), HS = c(.125, .875),
    selected = c(spearman = NA_real_, pearson = NA_real_, kendall = NA_real_),
    all = c(spearman = NA_real_, pearson = NA_real_, kendall = NA_real_))
)

for (case.name in names(boyce.duplicate.fixtures)) {
  test_that(paste("Boyce consecutive duplicate selection:", case.name), {
    case <- boyce.duplicate.fixtures[[case.name]]
    for (method in c("spearman", "pearson", "kendall")) {
      calculate <- function(remove) ecospat::ecospat.boyce(
        case$fit, case$obs, window.w = case$width, res = case$res,
        PEplot = FALSE, rm.duplicate = remove, method = method)
      if (isTRUE(case$uncovered)) {
        coverage.warning <- "^Boyce index is undefined: moving windows leave 1 fit and 1 obs values uncovered; increase res or window.w$"
        expect_no_warning(expect_warning(selected <- calculate(TRUE), coverage.warning))
        expect_no_warning(expect_warning(all <- calculate(FALSE), coverage.warning))
      } else {
        expect_no_warning(selected <- calculate(TRUE))
        if (is.na(case$all[method])) {
          expect_warning(all <- calculate(FALSE), "the standard deviation is zero")
        } else {
          expect_no_warning(all <- calculate(FALSE))
        }
      }
      expect_equal(selected$cor, unname(case$selected[method]), info = method)
      expect_equal(all$cor, unname(case$all[method]), info = method)
      expect_equal(selected$F.ratio, case$ratio)
      expect_equal(selected$HS, case$HS)
      expect_identical(selected$F.ratio, all$F.ratio)
      expect_identical(selected$HS, all$HS)
      expect_named(selected, c("F.ratio", "cor", "HS"))
    }
  })
}
