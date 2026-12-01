response_example <- function(folder) {
  data <- expand.grid(a = c(-1, 0, 2), b = c(0, 2, 6), c = c(-2, 0, 1), d = c(1, 2, 5))
  training <- data[rep(seq_len(nrow(data)), each = 4), ]
  training$response <- rep(c(0, 0, 0, 1), nrow(data))
  low <- stats::glm(response ~ c + I(c^2) + d + I(d^2), data = training, family = stats::binomial())
  training$response <- 1 - training$response
  high <- stats::glm(response ~ a + I(a^2) + c + I(c^2), data = training, family = stats::binomial())
  list(models = list(backend = "native", models = "GLM", data = list(predictors = data),
    pairs = matrix(c("c", "d", "a", "c"), 2, dimnames = list(NULL, c("6", "2"))),
    mymodels = list(`6` = list(Full = low, RUN1 = high), `2` = list(Full = high, RUN1 = low)),
    modeling.id = "curves", NbRunEval = 1, wd = folder),
    ensemble = list(weights = c(GLM.ESM.BIOMOD.6 = 1, GLM.ESM.BIOMOD.2 = 3),
                    ESM.evaluations = data.frame(technique = "GLM")))
}

test_that("response curves retain Full models, weighted rounding and graphics state", {
  folder <- tempfile("ecospat-response-test-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  x <- response_example(folder)
  saveRDS("user output", file.path(folder, "proj_data.fixed.1.RData"))
  before <- list.files(folder, recursive = TRUE)
  temporary <- list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(2, 1), mar = c(3, 4, 2, 1))
  graphical <- graphics::par(no.readonly = TRUE)
  set.seed(127)
  rng <- .Random.seed
  curves <- ecospat.ESM.responsePlot(x$ensemble, x$models)
  expect_named(curves, c("a", "b", "c", "d"))
  expect_true(all(vapply(curves, function(y) identical(dim(y), c(1000L, 2L)), logical(1))))
  expect_identical(names(curves$a), c("data.fixed[, i]", "GLM"))
  expect_identical(rownames(curves$a), as.character(seq_len(1000)))
  # Rounded member predictions are 250 and 750; weights 1 and 3 give 625.
  expect_true(all(vapply(curves, function(y) all(y$GLM == 625), logical(1))))
  expect_identical(.Random.seed, rng)
  expect_equal(graphics::par(no.readonly = TRUE), graphical)
  expect_identical(ecospat.ESM.responsePlot(x$ensemble, x$models), curves)
  expect_identical(.Random.seed, rng)
  expect_identical(list.files(folder, recursive = TRUE), before)
  expect_identical(list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE), temporary)
  expect_identical(readRDS(file.path(folder, "proj_data.fixed.1.RData")), "user output")
})

test_that("environmental gradients and scalar reference statistics retain their meaning", {
  folder <- tempfile("ecospat-response-test-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  x <- response_example(folder)
  x$models$mymodels$`6`$Full$coefficients[] <- c(-.6, .2, .05, -.1, .03)
  x$models$mymodels$`2`$Full$coefficients[] <- c(.4, -.2, .04, .1, -.02)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  for (statistic in c("median", "mean", "min", "max")) {
    curves <- ecospat.ESM.responsePlot(x$ensemble, x$models, statistic)
    reference <- vapply(x$models$data$predictors, match.fun(statistic), numeric(1))
    for (variable in names(curves)) {
      gradient <- seq(min(x$models$data$predictors[[variable]]), max(x$models$data$predictors[[variable]]), length.out = 1000)
      expect_equal(curves[[variable]][, 1], gradient)
      environment <- as.data.frame(t(reference))[rep(1, 1000), ]
      environment[[variable]] <- gradient
      first <- with(environment, round(1000 * stats::plogis(-.6 + .2*c + .05*c^2 - .1*d + .03*d^2)))
      second <- with(environment, round(1000 * stats::plogis(.4 - .2*a + .04*a^2 + .1*c - .02*c^2)))
      expect_equal(curves[[variable]]$GLM, (first + 3 * second) / 4)
    }
  }
  expect_identical(ecospat.ESM.responsePlot(x$ensemble, x$models, function(z) mean(z)),
                   ecospat.ESM.responsePlot(x$ensemble, x$models, "mean"))
  x$models$data$predictors$b <- 3
  constant <- ecospat.ESM.responsePlot(x$ensemble, x$models)
  expect_identical(constant$b[, 1], rep(3, 1000))
  expect_length(unique(constant$b$GLM), 1)
  x$models$pairs <- x$models$pairs[, "2", drop = FALSE]
  x$ensemble$weights <- c(GLM.ESM.BIOMOD.2 = 1)
  single <- ecospat.ESM.responsePlot(x$ensemble, x$models)
  expect_identical(dim(single$a), c(1000L, 2L))
  x$models$mymodels$`2`$Full$coefficients[] <- 0
  expect_true(all(ecospat.ESM.responsePlot(x$ensemble, x$models)$a$GLM == 500))
})

test_that("missing models and prediction failures identify members and clean temporary files", {
  folder <- tempfile("ecospat-response-test-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  x <- response_example(folder)
  temporary <- list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE)
  bad <- x$models
  bad$mymodels$`2`$Full <- NULL
  expect_error(ecospat.ESM.responsePlot(x$ensemble, bad), "GLM pair 2: missing or invalid Full-data model")
  bad$mymodels$`2`$Full <- list()
  expect_error(ecospat.ESM.responsePlot(x$ensemble, bad), "GLM pair 2: missing or invalid Full-data model")
  bad$mymodels$`2`$Full <- x$models$mymodels$`2`$Full
  bad$mymodels$`2`$Full$family <- NULL
  expect_error(ecospat.ESM.responsePlot(x$ensemble, bad), "GLM pair 2: Full-data response prediction failed")
  expect_identical(list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE), temporary)
  expect_identical(list.files(folder), character())
  expect_error(ecospat.ESM.responsePlot(x$ensemble, x$models, function(z) c(min(z), max(z))), "one finite numeric reference")
  x$ensemble$weights["GLM.ESM.BIOMOD.5"] <- 1
  expect_error(ecospat.ESM.responsePlot(x$ensemble, x$models), "GLM pair 5: no stored predictor-pair mapping")
})

test_that("nonfinite plotting values are retained without invalid axis limits", {
  folder <- tempfile("ecospat-response-test-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  x <- response_example(folder)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  testthat::local_mocked_bindings(ecospat.ESM.EnsembleProjection = function(...) {
    data.frame(GLM = c(NA_real_, Inf, rep(625, 998)))
  })
  curves <- ecospat.ESM.responsePlot(x$ensemble, x$models)
  expect_true(is.na(curves$a$GLM[1]))
  expect_identical(curves$a$GLM[2], Inf)
  testthat::local_mocked_bindings(ecospat.ESM.EnsembleProjection = function(...) {
    data.frame(GLM = rep(NA_real_, 1000))
  })
  expect_error(ecospat.ESM.responsePlot(x$ensemble, x$models), "No finite response-curve predictions")
  expect_identical(list.files(folder), character())
})

test_that("an entirely missing predictor curve does not prevent other panels", {
  folder <- tempfile("ecospat-response-test-")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  x <- response_example(folder)
  temporary <- list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(2, 1), mar = c(3, 4, 2, 1))
  graphical <- graphics::par(no.readonly = TRUE)
  testthat::local_mocked_bindings(ecospat.ESM.EnsembleProjection = function(ESM.prediction.output, ...) {
    value <- if (ESM.prediction.output$name.env == "data.fixed.2") NA_real_ else 625
    data.frame(GLM = rep(value, 1000))
  })
  curves <- ecospat.ESM.responsePlot(x$ensemble, x$models)
  expect_identical(curves$b$GLM, rep(NA_real_, 1000))
  expect_true(all(vapply(curves[c("a", "c", "d")], function(y) all(y$GLM == 625), logical(1))))
  expect_equal(graphics::par(no.readonly = TRUE), graphical)
  expect_identical(list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE), temporary)
  expect_identical(list.files(folder), character())

  testthat::local_mocked_bindings(ecospat.ESM.EnsembleProjection = function(...) {
    data.frame(GLM = rep(NA_real_, 1000))
  })
  expect_error(ecospat.ESM.responsePlot(x$ensemble, x$models), "No finite response-curve predictions")
  expect_equal(graphics::par(no.readonly = TRUE), graphical)
  expect_identical(list.files(tempdir(), pattern = "^ecospat-response-", full.names = TRUE), temporary)
  expect_identical(list.files(folder), character())
})

test_that("retired response-plot inputs fail before loading, temporary files or graphics", {
  withr::local_dir(withr::local_tempdir())
  withr::local_preserve_seed()
  s4 <- methods::new("MethodDefinition",.Data=function(...)NULL)
  cases <- list(list(model=s4,ensemble=list()),
    list(model=list(data=s4,wd="retired"),ensemble=list()),
    list(model=list(backend="biomod2",wd="retired"),ensemble=list()),
    list(model=list(backend="native"),ensemble=s4))
  if(requireNamespace("biomod2",quietly=TRUE)) {
    cases <- c(cases,list(list(model=methods::new("BIOMOD.models.out"),ensemble=list())))
    local_mocked_bindings(BIOMOD_LoadModels=function(...)stop("unexpected model loading"),.package="biomod2")
  }
  local_mocked_bindings(ecospat.ESM.Projection=function(...)stop("unexpected projection"),.package="ecospat")
  for(case in cases) {
    temporary <- list.files(tempdir(),pattern="^ecospat-response-",full.names=TRUE)
    device <- grDevices::dev.cur(); previous <- getwd()
    set.seed(752); rng <- .Random.seed
    expect_error(ecospat::ecospat.ESM.responsePlot(case$ensemble,case$model,
      fixed.var.metric=function(z)stop("unexpected reference calculation")),
      "requires native modeling and ensemble output lists.*legacy S4/biomod2 response plots are no longer supported")
    expect_identical(.Random.seed,rng)
    expect_identical(getwd(),previous)
    expect_identical(grDevices::dev.cur(),device)
    expect_identical(list.files(all.files=TRUE,no..=TRUE),character())
    expect_identical(list.files(tempdir(),pattern="^ecospat-response-",full.names=TRUE),temporary)
  }
})

test_that("plotting failures retain graphics handling and clean temporary workspaces", {
  withr::local_preserve_seed()
  folder <- tempfile("ecospat-response-plot-error-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  x <- response_example(folder)
  saveRDS("user output",file.path(folder,"keep.rds"))
  files <- list.files(folder,recursive=TRUE)
  temporary <- list.files(tempdir(),pattern="^ecospat-response-",full.names=TRUE)
  previous <- getwd()
  grDevices::pdf(NULL);on.exit(grDevices::dev.off(),add=TRUE)
  graphics::par(mfrow=c(2,1),mar=c(3,4,2,1))
  graphical <- graphics::par(no.readonly=TRUE)
  local_mocked_bindings(plot.new=function(...)stop("controlled plotting failure"),.package="graphics")
  set.seed(753);rng <- .Random.seed
  expect_error(ecospat::ecospat.ESM.responsePlot(x$ensemble,x$models),"controlled plotting failure")
  expect_identical(.Random.seed,rng)
  # R's pre-frame error unwinding can set par("new") after on.exit restoration.
  # The pre-retirement implementation does the same; preserve that device detail.
  restorable <- setdiff(names(graphical),"new")
  expect_equal(graphics::par(no.readonly=TRUE)[restorable],graphical[restorable])
  expect_identical(getwd(),previous)
  expect_identical(list.files(folder,recursive=TRUE),files)
  expect_identical(readRDS(file.path(folder,"keep.rds")),"user output")
  expect_identical(list.files(tempdir(),pattern="^ecospat-response-",full.names=TRUE),temporary)
})

test_that("native response-plot help matches its unchanged public signature", {
  path <- system.file("man","ecospat.ESM.responsePlot.Rd",package="ecospat")
  rd <- if(nzchar(path))tools::parse_Rd(path)else tools::Rd_db("ecospat")[["ecospat.ESM.responsePlot.Rd"]]
  expect_length(tools::checkRd(rd),0L)
  tag <- function(name)Filter(function(x)identical(attr(x,"Rd_tag"),name),rd)
  signature <- trimws(paste(unlist(tag("\\usage")),collapse=""))
  documented <- eval(parse(text=paste0("function",substring(signature,nchar("ecospat.ESM.responsePlot")+1L)," NULL")))
  expect_identical(formals(documented),formals(ecospat::ecospat.ESM.responsePlot))
})
