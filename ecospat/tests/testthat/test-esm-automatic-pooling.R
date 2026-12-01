auto_pool_fixture <- function(folder, algorithms = "GLM") {
  # Independent probabilities: held-out means .5,.4,.8,.2 (site e never held out).
  m <- b1.fixture(folder, algorithms, pairs = "2")
  ids <- letters[1:5]
  m$data <- list(response = c(1,1,0,0,1), species = "auto-pool",
    predictors = data.frame(x = 1:5, y = 5:1, row.names = ids))
  m$calib.lines <- cbind(matrix(c(FALSE,FALSE,FALSE,TRUE,TRUE,
    FALSE,TRUE,TRUE,FALSE,TRUE),5,2,dimnames=list(ids,c("fold_b","fold_a"))),Full=TRUE)
  p <- cbind(fold_b=c(.9,.4,.8,.3,.7),fold_a=c(.1,.7,.3,.2,.6),Full=rep(.5,5))
  rownames(p)<-ids
  m$predictions <- lapply(m$predictions,function(x)p)
  m
}

test_that("automatic pooling preserves old fields, known arithmetic, RNG and persistence", {
  withr::local_preserve_seed()
  folder <- tempfile("esm-auto-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  for(algorithms in list("GLM",c("GLM","GAM","RF","GBM"))) {
    m <- auto_pool_fixture(folder, algorithms)
    set.seed(820);rng <- .Random.seed
    old.warnings <- capture_warnings(old <- ecospat.ESM.EnsembleModeling(m,threshold=0,pooled.evaluation=FALSE))
    warnings <- capture_warnings(new <- ecospat.ESM.EnsembleModeling(m,threshold=0))
    explicit.warnings <- capture_warnings(explicit <- ecospat.ESM.EnsembleEvaluation(m,old))
    expect_identical(new[names(old)[names(old)!="pooled.evaluation"]],old[names(old)!="pooled.evaluation"])
    expect_identical(new$pooled.evaluation$result,explicit)
    expect_identical(.Random.seed,rng)
    expect_identical(old$pooled.evaluation,list(status="disabled",result=NULL,reason="Pooled evaluation explicitly disabled"))
    expect_identical(new$pooled.evaluation$status,"partial")
    expect_true(length(warnings)>=length(old.warnings)+length(explicit.warnings))
    expect_equal(unname(explicit$ESM.fit[,"Fit_GLM"]),c(.5,.4,.8,.2))
    expect_identical(rownames(explicit$ESM.fit),letters[1:4])
    expect_equal(explicit$ESM.evaluations["GLM","AUC"],.5)
    # Independent rank AUC: run 1 = .5, run 2 = 0; pooled AUC is .5.
    rank.auc <- vapply(seq_len(m$NbRunEval),function(j) {
      rows <- !m$calib.lines[,j];obs <- m$data$response[rows]
      pred <- m$predictions[[1]][rows,j]
      differences <- outer(pred[obs==1],pred[obs==0],"-")
      mean(differences>0)+.5*mean(differences==0)
    },numeric(1))
    expect_equal(rank.auc,c(.5,0))
    expect_equal(mean(rank.auc),.25)
    # Corrected run scoring retains the second run AUC of 0.
    expect_equal(mean(new$ESM.evaluations$AUC[new$ESM.evaluations$technique=="GLM"]),.25)
    expect_false(explicit$ESM.evaluations["GLM","AUC"]==.25)
    expect_named(new$pooled.evaluation,c("status","result","reason"))
    files <- list.files(folder,full.names=TRUE)
    expect_length(files,1L)
    saved <- new.env();load(files,saved)
    expect_identical(saved$output,new)
    # Historical objects lacking the new field remain accepted by the standalone evaluator.
    legacy <- old[names(old)!="pooled.evaluation"]
    expect_identical(suppressWarnings(ecospat.ESM.EnsembleEvaluation(m,legacy)),explicit)
    # Reordering observations and native run names preserves the pooling contract.
    reordered <- m
    reordered$data$predictors <- m$data$predictors[5:1,,drop=FALSE]
    reordered$data$response <- rev(m$data$response)
    reordered$calib.lines <- m$calib.lines[5:1,c("fold_a","fold_b","Full")]
    reordered$predictions <- lapply(m$predictions,function(p)p[5:1,c("fold_a","fold_b","Full")])
    r <- suppressWarnings(ecospat.ESM.EnsembleModeling(reordered,threshold=0))
    expect_equal(r$pooled.evaluation$result$ESM.fit[letters[1:4],],explicit$ESM.fit)
    expect_equal(r$pooled.evaluation$result$ESM.evaluations,explicit$ESM.evaluations)
  }
})

test_that("computed status requires full coverage and finite metrics", {
  folder <- tempfile("esm-auto-complete-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  m <- b1.fixture(folder,"GLM")
  warnings <- capture_warnings(x <- ecospat.ESM.EnsembleModeling(m))
  expect_length(warnings,0L)
  expect_identical(x$pooled.evaluation$status,"computed")
  expect_null(x$pooled.evaluation$reason)
  expect_true(all(is.finite(x$pooled.evaluation$result$ESM.evaluations)))
  # One run covering every site is evaluated without assuming sequential native labels.
  m$NbRunEval <- 1L
  m$calib.lines <- m$calib.lines[,c("fold_b","Full")]
  m$predictions <- lapply(m$predictions,function(p)p[,c("fold_b","Full")])
  m$mymodels <- lapply(m$mymodels,function(p)p[c("fold_b","Full")])
  warnings <- capture_warnings(one <- ecospat.ESM.EnsembleModeling(m))
  expect_identical(one$pooled.evaluation$status,"partial")
  expect_true(any(grepl("Automatic pooled evaluation partial",warnings)))
})

test_that("automatic pooling classifies actual partial and unavailable results", {
  folder<-tempfile("esm-auto-status-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  m<-b1.fixture(folder,"GLM")
  real <- ecospat.ESM.EnsembleEvaluation
  # Perturb only retained validation predictions at the integration boundary.
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation=function(m,e,...) {
    e$ESM.fit[1,"RUN2_GLM_ESM"]<-NA_real_
    real(m,e,...)
  },.package="ecospat")
  warnings<-capture_warnings(partial<-ecospat.ESM.EnsembleModeling(m))
  expect_identical(partial$pooled.evaluation$status,"partial")
  expect_true(any(grepl("missing held-out predictions reduce coverage",warnings)))
  expect_false(anyDuplicated(warnings)>0)
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation=function(m,e,...) {
    e$ESM.fit[,-1]<-500
    real(m,e,...)
  },.package="ecospat")
  warnings<-capture_warnings(undefined<-ecospat.ESM.EnsembleModeling(m))
  expect_identical(undefined$pooled.evaluation$status,"partial")
  expect_true(any(grepl("undefined boyce",warnings)))
  expect_true(any(is.finite(undefined$pooled.evaluation$result$ESM.evaluations)))
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation=function(m,e,...) {
    e$ESM.fit[,-1]<-NA_real_
    real(m,e,...)
  },.package="ecospat")
  warnings<-capture_warnings(none<-ecospat.ESM.EnsembleModeling(m))
  expect_identical(none$pooled.evaluation$status,"unavailable")
  expect_null(none$pooled.evaluation$result)
  expect_match(none$pooled.evaluation$reason,"No usable held-out")
  expect_true(any(grepl("Automatic pooled evaluation unavailable",warnings)))
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation=function(m,e,...) {
    m$calib.lines[,]<-TRUE
    real(m,e,...)
  },.package="ecospat")
  expect_warning(nohold<-ecospat.ESM.EnsembleModeling(m),"no observations were held out")
  expect_identical(nohold$pooled.evaluation$status,"unavailable")
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation=function(m,e,...) {
    e$ESM.fit[,1]<-1
    real(m,e,...)
  },.package="ecospat")
  warnings<-capture_warnings(all.undefined<-ecospat.ESM.EnsembleModeling(m))
  expect_identical(all.undefined$pooled.evaluation$status,"unavailable")
  expect_null(all.undefined$pooled.evaluation$result)
  expect_match(all.undefined$pooled.evaluation$reason,"All pooled evaluation metrics")
  mixed<-b1.fixture(folder,c("GLM","RF"))
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation=function(m,e,...) {
    e$weights.EF[,2]<-0
    real(m,e,...)
  },.package="ecospat")
  expect_warning(zero<-ecospat.ESM.EnsembleModeling(mixed),"positive finite ensemble weights")
  expect_identical(zero$pooled.evaluation$status,"unavailable")
  local_mocked_bindings(ecospat.ESM.EnsembleEvaluation=function(...)stop("unexpected programming error"),.package="ecospat")
  expect_error(ecospat.ESM.EnsembleModeling(m),"unexpected programming error")
  expect_no_warning(disabled<-ecospat.ESM.EnsembleModeling(m,pooled.evaluation=FALSE))
  expect_identical(disabled$pooled.evaluation$status,"disabled")
  for(flag in list(NA,1,c(TRUE,FALSE),NULL))
    expect_error(ecospat.ESM.EnsembleModeling(m,pooled.evaluation=flag),"single logical")
})
