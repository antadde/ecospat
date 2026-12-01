# Shared data constructors and the existing independent direct-fit check.

ccv.sdm.fixture <- function() {
  i <- seq_len(144)
  x <- data.frame(a=sin(i*1.7), b=cos(i*.37), c=(i%%37)/37,
    d=sin(i*.13), e=cos(i*.77))
  y <- withr::with_seed(32, data.frame(z=rbinom(144,1,plogis(-1.7+2*x$a-2*x$b)),
    a=rbinom(144,1,plogis(-1+2*x$c)),excluded=0))
  rownames(x)<-rownames(y)<-paste0('site',i)
  folds<-cbind(i%%3!=0,i%%4!=1)
  dimnames(folds)<-list(rownames(x),paste0('_allData_RUN',1:2))
  list(x=x,y=y,folds=folds,xy=data.frame(x=i,y=i))
}

esm.native.only.fixture <- function() {
  set.seed(17)
  i <- seq_len(120)
  x <- data.frame(a=sin(i/7),b=cos(i/11),c=sin(i/13))
  y <- rbinom(120,1,plogis(.3+x$a-x$b))
  list(response=y,predictors=x,species="native_only")
}

esm.check.direct.fit <- function(selected) {
  withr::local_preserve_seed()
  if(selected == "RF") skip_if_not_installed("randomForest")
  input <- esm.native.only.fixture()
  x <- input$predictors; y <- input$response
  folds <- matrix(seq_along(y) %% 4 != 0,ncol=1,
    dimnames=list(rownames(x),"shared"))
  # Independently calculate full-dataset prevalence weights at default 0.5.
  prevalence <- mean(y)
  w <- round(if(prevalence < .5) ifelse(y == 1,(1-prevalence)/prevalence,1)*10 else
    ifelse(y == 0,prevalence/(1-prevalence),1)*10)
  folder <- tempfile("esm-direct-");on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  set.seed(753)
  expect_no_warning(fit <- ecospat::ecospat.ESM.Modeling(input,DataSplitTable=folds,
    models=selected,weighting.score="AUC",which.biva=2L,outdir=folder))
  final.rng <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  expect_equal(fit$case.weights,w)
  expect_identical(fit$pairs[,"2"],c("a","c"))
  expect_identical(fit$calib.lines,cbind(folds,Full=TRUE))
  set.seed(753)
  for(run in c("shared","Full")) {
    cal <- if(run == "Full") rep(TRUE,length(y)) else folds[,1]
    d <- data.frame(response=y,a=x$a,c=x$c)
    reference <- switch(selected,
      GLM=stats::glm(response ~ a + I(a^2) + c + I(c^2),data=d[cal,],
        family=stats::binomial("logit"),weights=w[cal],mustart=rep(.5,sum(cal)),
        na.action=stats::na.fail,control=stats::glm.control(epsilon=1e-8,maxit=50)),
      GAM=mgcv::gam(response ~ s(a) + s(c),data=d[cal,],
        family=stats::binomial("logit"),weights=w[cal],method="GCV.Cp",
        optimizer=c("outer","newton"),na.action=stats::na.fail,
        control=mgcv::gam.control(epsilon=1e-6,maxit=100,trace=FALSE)),
      RF=randomForest::randomForest(factor(response,levels=0:1) ~ a + c,
        data=d[cal,],weights=w[cal],ntree=500,mtry=2,nodesize=5,
        replace=TRUE,sampsize=sum(cal),na.action=stats::na.fail),
      GBM={
        invisible(capture.output(z <- gbm::gbm(response ~ a + c,data=d[cal,],
          distribution="bernoulli",weights=w[cal],n.trees=2500,interaction.depth=7,
          n.minobsinnode=5,shrinkage=.001,bag.fraction=.5,train.fraction=1,
          cv.folds=3,keep.data=FALSE,verbose=FALSE,class.stratify.cv=NULL,n.cores=1)))
        z$n.trees_optim <- gbm::gbm.perf(z,method="cv",plot.it=FALSE);z
      })
    native <- fit$mymodels[["2"]][[run]]
    if(selected %in% c("GLM","GAM")) {
      expect_equal(unname(coef(native)),unname(coef(reference)),tolerance=1e-10)
      expect_identical(native$prior.weights,reference$prior.weights)
    }
    if(selected == "GAM") {
      expect_equal(native$sp,reference$sp,tolerance=1e-10)
      expect_equal(native$edf,reference$edf,tolerance=1e-10)
    }
    if(selected == "RF") {
      expect_identical(native$forest,reference$forest)
      expect_identical(native$votes,reference$votes)
    }
    if(selected == "GBM") {
      expect_identical(native$cv.error,reference$cv.error)
      expect_identical(native$trees,reference$trees)
      expect_equal(native$n.trees_optim,reference$n.trees_optim)
    }
    p <- if(selected == "RF") predict(reference,x,type="prob")[,"1"] else
      if(selected == "GBM") predict(reference,x,type="response",n.trees=reference$n.trees_optim) else
      predict(reference,x,type="response")
    expect_equal(unname(fit$predictions[["2"]][,run]),as.numeric(p),tolerance=1e-12)
  }
  expect_identical(get(".Random.seed", envir = .GlobalEnv, inherits = FALSE),final.rng)
  expect_identical(list.files(folder,all.files=TRUE,no..=TRUE),character())
  file <- tempfile(fileext=".rds");on.exit(unlink(file),add=TRUE)
  saveRDS(fit,file);reloaded <- readRDS(file)
  expect_identical(reloaded$predictions,fit$predictions)
  full <- reloaded$mymodels[["2"]]$Full
  p <- if(selected == "RF") predict(full,x,type="prob")[,"1"] else
    if(selected == "GBM") predict(full,x,type="response",n.trees=full$n.trees_optim) else
    predict(full,x,type="response")
  expect_equal(as.numeric(p),unname(fit$predictions[["2"]][,"Full"]),tolerance=1e-12)
}
