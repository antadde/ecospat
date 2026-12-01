test_that("retired S4 and non-list inputs fail before fitting, files or RNG", {
  withr::local_dir(withr::local_tempdir())
  withr::local_preserve_seed()
  # Built-in methods class exercises rejection without needing biomod2 classes.
  inputs <- list(methods::new("MethodDefinition",.Data=function(...)NULL),NULL,1:4,matrix(0,2,2))
  if(requireNamespace("biomod2",quietly=TRUE))
    inputs <- c(inputs,list(methods::new("BIOMOD.formated.data")))
  local_mocked_bindings(glm=function(...)stop("unexpected fitting"),.package="stats")
  for(input in inputs) {
    set.seed(751); before <- .Random.seed
    expect_error(ecospat::ecospat.ESM.Modeling(input,outdir="retired"),
      "requires native list input.*legacy S4/BIOMOD.formated.data inputs are no longer supported")
    expect_identical(.Random.seed,before)
    expect_identical(list.files(all.files=TRUE,no..=TRUE),character())
  }
})

test_that("retired ensemble inputs fail before loading, evaluation, files or RNG", {
  withr::local_dir(withr::local_tempdir())
  withr::local_preserve_seed()
  s4 <- methods::new("MethodDefinition",.Data=function(...)NULL)
  inputs <- list(s4,list(wd="retired",data=s4,models.="not-loaded.models.out"),
    list(backend="biomod2",wd="retired"),NULL,1:3)
  if(requireNamespace("biomod2",quietly=TRUE)) {
    inputs <- c(inputs,list(methods::new("BIOMOD.models.out")))
    local_mocked_bindings(get_predictions=function(...)stop("unexpected legacy prediction loading"),
      get_evaluations=function(...)stop("unexpected legacy evaluation loading"),.package="biomod2")
  }
  local_mocked_bindings(.ecospat.evaluationScores=function(...)stop("unexpected evaluation"),.package="ecospat")
  for(input in inputs) {
    set.seed(751);rng <- .Random.seed;previous <- getwd()
    # Missing weighting.score must not hide the retired-input error.
    expect_error(ecospat::ecospat.ESM.EnsembleModeling(input),
      "requires a native modeling output.*legacy S4/biomod2 ensemble inputs are no longer supported")
    expect_identical(.Random.seed,rng)
    expect_identical(getwd(),previous)
    expect_identical(list.files(all.files=TRUE,no..=TRUE),character())
  }
})

test_that("legacy projection inputs are rejected before loading, files or RNG", {
  withr::local_dir(withr::local_tempdir())
  withr::local_preserve_seed()
  s4 <- methods::new("MethodDefinition",.Data=function(...)NULL)
  inputs <- list(s4,list(wd="retired",data=s4,models="GLM"),
    list(backend="biomod2",wd="retired"),NULL,1:3)
  if(requireNamespace("biomod2",quietly=TRUE)) {
    inputs <- c(inputs,list(methods::new("BIOMOD.models.out")))
    local_mocked_bindings(BIOMOD_LoadModels=function(...)stop("unexpected model loading"),
      predict=function(...)stop("unexpected legacy prediction"),.package="biomod2")
  }
  local_mocked_bindings(predict=function(...)stop("unexpected native prediction"),.package="stats")
  for(input in inputs) for(parallel in c(FALSE,TRUE)) {
    set.seed(752); rng <- .Random.seed; previous <- getwd()
    # new.env is intentionally not forced before rejecting the retired input.
    expect_error(ecospat::ecospat.ESM.Projection(input,parallel=parallel),
      "requires a native fitted object.*legacy S4/biomod2 projection inputs are no longer supported")
    expect_identical(.Random.seed,rng)
    expect_identical(getwd(),previous)
    expect_identical(list.files(all.files=TRUE,no..=TRUE),character())
  }
})

test_that("native projection parallel and cleanup errors remain early and unchanged", {
  withr::local_dir(withr::local_tempdir())
  withr::local_preserve_seed()
  m <- b1.fixture("not-created",algorithms="GLM")
  for(option in c("parallel","cleanup")) {
    set.seed(753); rng <- .Random.seed
    args <- list(ESM.modeling.output=m)
    args[[option]] <- TRUE
    expect_error(do.call(ecospat::ecospat.ESM.Projection,args),
      "Native projection requires fitted algorithms and sequential prediction")
    expect_identical(.Random.seed,rng)
    expect_identical(list.files(all.files=TRUE,no..=TRUE),character())
  }
})
