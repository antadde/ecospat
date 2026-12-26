test_that("native optional defaults retain metadata, automatic splits and serialization", {
  withr::local_preserve_seed()
  input <- esm.native.only.fixture()
  folder <- tempfile("esm-native-defaults-")
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  if(requireNamespace("biomod2",quietly=TRUE))
    local_mocked_bindings(BIOMOD_Modeling=function(...)stop("unexpected biomod2 fitting"),.package="biomod2")
  set.seed(752)
  expect_no_warning(fit <- ecospat::ecospat.ESM.Modeling(input,NbRunEval=1,DataSplit=75,
    models="GLM",weighting.score="AUC",outdir=folder))
  expect_named(fit,c("backend","modeling.id","models","calib.lines","NbRunEval","data",
    "which.biva","pairs","mymodels","predictions","case.weights","weighting.score","wd","failures"))
  expect_identical(fit$backend,"native")
  expect_identical(fit$data,input)
  expect_identical(dim(fit$pairs),c(2L,3L))
  expect_identical(colnames(fit$calib.lines),c("RUN1","Full"))
  expect_true(all(fit$calib.lines[,"Full"]))
  expect_identical(list.files(folder,all.files=TRUE,no..=TRUE),character())
  file <- tempfile(fileext=".rds")
  on.exit(unlink(file),add=TRUE)
  saveRDS(fit,file);reloaded <- readRDS(file)
  expect_identical(reloaded$predictions,fit$predictions)
  expect_identical(reloaded$calib.lines,fit$calib.lines)
  for(pair in names(fit$mymodels)) {
    expect_equal(unname(predict(reloaded$mymodels[[pair]]$Full,input$predictors,type="response")),
      unname(fit$predictions[[pair]][,"Full"]))
  }
  rd <- ecospat.expect.shared.help("ecospat.ESM.Modeling", "esm_modeling")
  expect_length(tools::checkRd(rd), 0L)
})

test_that("native ESM modeling help example runs and cleans up its workspace", {
  withr::local_preserve_seed()
  rd <- ecospat.test.rd("esm_modeling")
  file <- tempfile(fileext=".R");on.exit(unlink(file),add=TRUE)
  tools::Rd2ex(rd,out=file)
  expect_false(any(grepl("biomod2|donttest|dontrun",readLines(file))))
  before <- list.files(tempdir(),pattern="^ecospat-native-example-",full.names=TRUE)
  previous <- getwd()
  expect_no_warning(expect_warning(
    invisible(capture.output(sys.source(file,envir=new.env(parent=asNamespace("ecospat"))))),
    "^Automatic pooled evaluation partial: Incomplete held-out coverage or undefined pooled metrics$"))
  expect_identical(getwd(),previous)
  expect_identical(list.files(tempdir(),pattern="^ecospat-native-example-",full.names=TRUE),before)
})

test_that("native ensemble help matches the preserved public defaults", {
  rd <- ecospat.expect.shared.help("ecospat.ESM.EnsembleModeling", "esm_ensemble_modeling")
  expect_length(tools::checkRd(rd), 0L)
})

test_that("native projection help matches its unchanged public signature", {
  rd <- ecospat.expect.shared.help("ecospat.ESM.Projection", "esm_projection")
  expect_length(tools::checkRd(rd), 0L)
})
