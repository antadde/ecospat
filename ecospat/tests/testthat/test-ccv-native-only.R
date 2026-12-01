# Public rejection checks must not need a biomod2 oracle or namespace mock.
test_that("unsupported SDM members are rejected before fitting, files or partition RNG", {
  withr::local_dir(withr::local_tempdir())
  withr::local_preserve_seed()
  i <- seq_len(48)
  y <- data.frame(a=rep(0:1,24))
  x <- data.frame(a=sin(i),b=cos(i),c=i/48)
  xy <- data.frame(x=i,y=i)
  local_mocked_bindings(
    .ecospat.ccv.sdm=function(...)stop("unexpected SDM fitting"),
    .ecospat.ccv.sdm.ensemble=function(...)stop("unexpected ensemble fitting"),
    ecospat.ESM.Modeling=function(...)stop("unexpected ESM fitting"),
    ecospat.CCV.createDataSplitTable=function(...)stop("unexpected partition generation"),
    .package="ecospat")
  unsupported <- c("CTA","ANN","SRE","FDA","MARS","MAXENT","MAXNET")
  for(route in c("NO","ALL","YES")) for(algorithm in unsupported) for(mixed in c(FALSE,TRUE)) {
    models <- if(mixed) c("GLM",algorithm,"RF") else algorithm
    set.seed(75); rng <- .Random.seed
    id <- paste(route,algorithm,mixed,sep="-")
    expect_error(ecospat::ecospat.CCV.modeling(y,x,xy,models.sdm=models,ESM=route,
      minNbPredictors=2,modeling.id=id),
      paste0("Unsupported CCV SDM algorithm\\(s\\): ",algorithm,"; supported native SDM algorithms are GLM, GAM, RF and GBM"))
    expect_identical(.Random.seed,rng)
    expect_identical(list.files(all.files=TRUE,no..=TRUE),character())
  }
  for(models in list(NA_character_,"",2,"unknown"))
    expect_error(ecospat::ecospat.CCV.modeling(y,x,xy,models.sdm=models,modeling.id="invalid"),
      "Unsupported CCV SDM algorithm")
  for(route in c("NO","YES")) for(models in list(character(),NULL))
    expect_error(ecospat::ecospat.CCV.modeling(y,x,xy,models.sdm=models,ESM=route,modeling.id="empty"),
      "requires at least one algorithm")
  expect_identical(list.files(all.files=TRUE,no..=TRUE),character())
})

test_that("ALL ignores empty SDM selections and never fits standard SDMs", {
  withr::local_dir(withr::local_tempdir())
  withr::local_preserve_seed()
  i <- seq_len(48)
  y <- data.frame(a=rep(0:1,24),b=rep(1:0,24))
  x <- data.frame(a=y$a+1.5*sin(i),b=y$a+1.5*cos(i),c=y$a+1.5*sin(i/3))
  fold <- matrix(i<=12,48,1,dimnames=list(NULL,"_allData_RUN1"))
  local_mocked_bindings(
    .ecospat.ccv.sdm=function(...)stop("unexpected SDM fitting"),
    .ecospat.ccv.sdm.ensemble=function(...)stop("unexpected ensemble fitting"),.package="ecospat")
  results <- list()
  for(j in 1:3) {
    models <- list(c("GLM","RF"),character(),NULL)[[j]]
    set.seed(75); rng <- .Random.seed
    expect_no_warning(results[[j]] <- ecospat::ecospat.CCV.modeling(y,x,data.frame(x=i,y=i),
      DataSplitTable=fold,minNbPredictors=3,models.sdm=models,ESM="ALL",VarImport=0,
      modeling.id=paste0("all-",j)))
    expect_identical(.Random.seed,rng)
    expect_length(results[[j]],12L)
  }
  for(j in 2:3) for(field in c("DataSplitTable","singleSpecies.ensembleEvaluationScore",
    "singleSpecies.ensembleVariableImportance","singleSpecies.calibrationSites.ensemblePredictions",
    "singleSpecies.evaluationSites.ensemblePredictions","allSites.averagePredictions.cali","allSites.averagePredictions.eval"))
    expect_identical(results[[j]][[field]],results[[1]][[field]])
})
