ccv.normalization.fixture <- function() {
  i<-seq_len(36)
  x<-data.frame(a=sin(i*1.7),b=cos(i*.37),c=(i%%9)/9,row.names=paste0("site",rev(i)))
  y<-data.frame(sdm.z=rep(0:1,18),sdm.a=rep(1:0,18),
    esm.r=c(rep(0:1,8),rep(0,8),rep(0:1,6)),excluded=0,row.names=rownames(x))
  folds<-cbind(i<=24,i<=30)
  dimnames(folds)<-list(rownames(x),c("shared.z","shared.a"))
  list(x=x,y=y,folds=folds,xy=data.frame(x=i,y=i))
}

ccv.normalization.members <- function(f,scores=c(GLM=.334,GAM=.334,RF=.333)) {
  setNames(lapply(names(scores),function(a) {
    p<-outer(seq_len(nrow(f$x)),1:2,function(i,j)100*((i+j+match(a,names(scores)))%%11))
    dimnames(p)<-dimnames(f$folds)
    score<-matrix(scores[a],3,2,dimnames=list(c("KAPPA","TSS","AUC"),colnames(f$folds)))
    list(fits=list(list(),list()),predictions=p,calibration=score,validation=score,
      thresholds=score,predictor.names=setNames(names(f$x),names(f$x)))
  }),names(scores))
}

# Independent arithmetic: iterate observations and include only positive-weight
# members with finite predictions. Do not invoke the production weighted helper.
ccv.normalization.oracle <- function(p,w,rounded=TRUE) {
  vapply(seq_len(nrow(p)),function(i) {
    keys<-names(w)[is.finite(p[i,names(w)]) & w>0]
    value<-if(length(keys)) sum(p[i,keys]*w[keys])/sum(w[keys]) else NA_real_
    if(rounded)round(value) else value
  },numeric(1))
}

test_that("native CCV weights normalize globally and over finite row members", {
  p<-rbind(c(1000,1000,1000),c(0,0,0),c(100,500,900),c(NA,500,900),
           c(100,NaN,900),c(100,Inf,-Inf),c(NA,NA,NA),c(NaN,Inf,-Inf))
  colnames(p)<-c("GLM","GAM","RF")
  for(w in list(c(GLM=.333,GAM=.333,RF=.333),c(GLM=.2,GAM=.3,RF=.5),
                c(GLM=.334,GAM=.334,RF=.333))) {
    expected<-ccv.normalization.oracle(p,w)
    expect_equal(unname(ecospat:::.ecospat.ccv.weighted(p,w)),expected)
    expect_equal(unname(ecospat:::.ecospat.ccv.weighted(p[,3:1],w[3:1])),expected)
    expect_equal(unname(ecospat:::.ecospat.ccv.weighted(p/1000,w,FALSE)),
                 ccv.normalization.oracle(p/1000,w,FALSE))
    expect_true(all(expected[is.finite(expected)]>=0 & expected[is.finite(expected)]<=1000))
  }
  w<-c(GLM=.2,GAM=.3,RF=.5)
  expect_identical(unname(ecospat:::.ecospat.ccv.weighted(p[1:3,],w)),
                   round(as.numeric(p[1:3,names(w)]%*%w)))
  single<-matrix(c(0,1000,NA),3,1,dimnames=list(NULL,"GLM"))
  expect_equal(unname(ecospat:::.ecospat.ccv.weighted(single,c(GLM=.333))),c(0,1000,NA))
})

test_that("native ensemble selection remains distinct from missing observations", {
  f<-ccv.normalization.fixture();members<-ccv.normalization.members(f)
  for(a in names(members)) members[[a]]$predictions[c(1,3),]<-NA_real_
  members$GLM$predictions[2,]<-Inf
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)members[[algorithm]],.package="ecospat")
  for(order in list(names(members),rev(names(members)))) {
    out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$sdm.z,f$x,f$folds,"TSS",0,order)
    for(j in 1:2) {
      rounded<-round(c(GLM=.334,GAM=.334,RF=.333)/1.001,3)
      effective<-rounded/sum(rounded)
      expect_equal(out$weights[,j],effective[order])
      expect_equal(sum(out$weights[,j]),1)
      expect_true(all(out$status[,j]=="selected"))
      p<-vapply(order,function(a)members[[a]]$predictions[,j],numeric(nrow(f$x)))
      expect_equal(unname(out$predictions[,j]),ccv.normalization.oracle(p,effective[order]))
      expect_true(all(is.na(out$predictions[c(1,3),j])))
      expected<-ecospat:::.ecospat.ccv.evaluate(f$y$sdm.z[f$folds[,j]],out$predictions[f$folds[,j],j])
      expect_equal(unname(out$calibration[,j]),round(expected$score,3))
      expect_equal(unname(out$validation[,j]),round(ecospat:::.ecospat.ccv.evaluate(
        f$y$sdm.z[!f$folds[,j]],out$predictions[!f$folds[,j],j],expected$cutoff)$score,3))
    }
  }
  # Entire failed/rejected members still follow the established selection policy.
  members$GLM$fits<-list(NULL,NULL)
  members$GAM$validation["TSS",]<-0
  out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$sdm.z,f$x,f$folds,"TSS",0,names(members))
  expect_true(all(out$status["GLM",]=="fit_failed"))
  expect_true(all(out$status["GAM",]=="rejected"))
  expect_true(all(out$weights["RF",]==1))
  expect_equal(out$predictions,members$RF$predictions)
  members$RF$predictions[4,]<-1001
  warnings<-testthat::capture_warnings(expect_error(ecospat:::.ecospat.ccv.sdm.ensemble(
    f$y$sdm.z,f$x,f$folds,"TSS",0,names(members)),"no eligible members in any calibration run"))
  expect_length(warnings,2)
})

test_that("permutation probabilities preserve unavailable observations without clipping", {
  member<-list(fits=list(list()),predictor.names=c(a="a"))
  p<-c(.1,NA,Inf,NaN)
  local_mocked_bindings(predict=function(...)p,.package="stats")
  value<-ecospat:::.ecospat.ccv.sdm.probability(member,1,data.frame(a=1:4),"GLM")
  expect_identical(value,p)
  p<-c(.1,NA,1.001,.9)
  expect_error(ecospat:::.ecospat.ccv.sdm.probability(member,1,data.frame(a=1:4),"GLM"),"invalid GLM")
})

test_that("ensemble permutation importance uses the same locally normalized arithmetic", {
  f<-ccv.normalization.fixture();members<-ccv.normalization.members(f)
  probability<-function(data,a,j) {
    p<-plogis(match(a,names(members))*data$a+j*data$b+data$c)
    p[data$a>.3 & a=="GLM"]<-NA_real_
    p[data$b>.4 & a=="RF"]<-Inf
    p[nrow(data)]<-NA_real_
    p
  }
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)members[[algorithm]],
    .ecospat.ccv.sdm.probability=function(member,run,predictors,algorithm)
      probability(predictors,algorithm,run),.package="ecospat")
  set.seed(78)
  out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$sdm.z,f$x,f$folds,"TSS",2,names(members))
  final<-.Random.seed
  set.seed(78)
  w<-c(GLM=.334,GAM=.334,RF=.333)/1.001
  for(j in 1:2) {
    direct<-function(x)ccv.normalization.oracle(vapply(names(w),function(a)
      probability(x,a,j),numeric(nrow(x))),w,FALSE)
    reference<-direct(f$x)
    expect_true(is.na(tail(reference,1)))
    importance<-matrix(NA_real_,2,3)
    for(r in 1:2)for(v in seq_along(f$x)) {
      x<-f$x;x[[v]]<-x[[v]][sample.int(nrow(x))]
      importance[r,v]<-1-max(round(cor(reference,direct(x),use="pairwise.complete.obs"),6),0)
    }
    expect_equal(unname(out$importance[,j]),round(colMeans(importance),2))
  }
  expect_identical(.Random.seed,final)
})

test_that("public native SDM and hybrid outputs normalize weights and remain valid community inputs", {
  f<-ccv.normalization.fixture();members<-ccv.normalization.members(f)
  for(a in names(members)) members[[a]]$predictions[,]<-1000
  engine<-ecospat:::.ecospat.ccv.sdm.ensemble;seen<-list()
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)members[[algorithm]],
    .ecospat.ccv.sdm.ensemble=function(...) {
      out<-engine(...);seen[[length(seen)+1L]]<<-out;out
    },.package="ecospat")
  if (requireNamespace("biomod2", quietly = TRUE)) local_mocked_bindings(BIOMOD_FormatingData=function(...)stop("unexpected biomod2 call"),.package="biomod2")
  withr::local_dir(withr::local_tempdir())
  for(route in c("NO","YES")) {
    fit<-function()ecospat::ecospat.CCV.modeling(f$y,f$x,f$xy,
      DataSplitTable=f$folds,minNbPredictors=4,ESM=route,models.sdm=names(members),
      models.esm="GLM",VarImport=0,modeling.id=route)
    if(route=="YES") expect_warning(record<-fit(),"Bivariate GLMs excluded by the AUC threshold: 3") else
      expect_no_warning(record<-fit())
    expect_length(record,12)
    expect_identical(record$DataSplitTable,f$folds)
    for(type in c("calibration","evaluation")) {
      p<-record[[paste0("singleSpecies.",type,"Sites.ensemblePredictions")]]
      mask<-if(type=="calibration")f$folds else !f$folds
      for(j in 1:2) {
        expect_true(all(p[c("sdm.z","sdm.a"),seq_len(sum(mask[,j])),j]==1000))
        expect_true(all(is.finite(p[,seq_len(sum(mask[,j])),j])))
        expect_true(all(p[,seq_len(sum(mask[,j])),j]>=0 & p[,seq_len(sum(mask[,j])),j]<=1000))
      }
    }
    expect_identical(record$output.files, character())
    expect_identical(ccv.test.roundtrip(record), record)
    expect_length(list.files(route,recursive=TRUE,pattern="\\.rds$"),0L)
    # The previous 1001 / 1000 probability error is resolved without clipping.
    expect_no_warning(prob<-ecospat::ecospat.CCV.communityEvaluation.prob(record))
    expect_length(prob,3)
    warnings<-testthat::capture_warnings(binary<-ecospat::ecospat.CCV.communityEvaluation.bin(record,
      thresholds="FIXED",community.metrics="SR.deviation"))
    expect_length(warnings,0L)
    expect_false(dir.exists(file.path(record$modeling.id,"Thresholding")))
    expect_true(all(binary$PA.allSites[c("sdm.z","sdm.a"),,,]==1))
    expect_true(all(is.na(binary$PA.allSites["excluded",,,])))
  }
  for(out in seen) {
    expect_equal(colSums(out$weights),c(shared.z=1,shared.a=1))
    expect_equal(out$raw.weights[,1],c(GLM=.334,GAM=.334,RF=.333))
    expect_true(all(out$status=="selected"))
    expect_equal(unname(out$calibration["AUC",]),c(.5,.5))
    expect_equal(unname(out$validation["AUC",]),c(.5,.5))
  }
})

test_that("public missing rows remain NA in downstream evaluation", {
  f<-ccv.normalization.fixture();members<-ccv.normalization.members(f)
  for(a in names(members))members[[a]]$predictions[1,]<-NA_real_
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)members[[algorithm]],.package="ecospat")
  withr::local_dir(withr::local_tempdir())
  record<-ecospat::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    minNbPredictors=4,ESM="NO",models.sdm=names(members),VarImport=0,modeling.id="missing")
  expect_true(all(is.na(record$singleSpecies.calibrationSites.ensemblePredictions[,1,])))
  expect_identical(record$speciesData.full,f$y)
  expect_no_warning(result<-ecospat::ecospat.CCV.communityEvaluation.prob(record))
  value<-result$CommunityEvaluationMetrics.CalibrationSites
  expect_true(all(is.na(value[1,setdiff(dimnames(value)[[2]],"SR.obs"),])))
  expect_equal(unname(value[1,"SR.obs",]),c(1,1))
})

test_that("actual ensemble member prediction keeps partial rows without changing standalone GLM", {
  f<-ccv.normalization.fixture();original<-stats::predict
  local_mocked_bindings(predict=function(object,...) {
    p<-original(object,...)
    if(inherits(object,"glm"))p[c(1,25)]<-NA_real_
    p
  },.package="stats")
  expect_no_warning(member<-ecospat:::.ecospat.ccv.sdm(f$y$sdm.z,f$x,f$folds,"AUC",0,
                                                    algorithm="GLM",members.only=TRUE))
  expect_true(all(is.na(member$predictions[c(1,25),])))
  expect_true(all(is.finite(member$predictions[-c(1,25),])))
  warnings<-testthat::capture_warnings(single<-ecospat:::.ecospat.ccv.sdm(
    f$y$sdm.z,f$x,f$folds,"AUC",0,algorithm="GLM"))
  expect_length(warnings,2)
  expect_true(all(grepl("nonfinite or constant predictions",warnings)))
  expect_true(all(is.na(single$predictions)))
  for(j in 1:2) {
    raw<-original(member$fits[[j]],data.frame(response=f$y$sdm.z,
      setNames(f$x,names(member$predictor.names))),type="response")
    expect_equal(unname(member$predictions[-c(1,25),j]),unname(round(1000*raw[-c(1,25)])))
  }
})

test_that("GBM member-only prediction validation distinguishes partial from invalid probabilities", {
  f<-ccv.normalization.fixture();fold<-matrix(TRUE,36,1,dimnames=list(rownames(f$x),"calibration"))
  p<-(1:36)/37;p[c(1,25)]<-NA_real_
  local_mocked_bindings(gbm=function(...)structure(list(n.trees=2500,cv.error=rep(1,2500)),class="gbm"),
    gbm.perf=function(...)1,.package="gbm")
  local_mocked_bindings(predict=function(...)p,.package="stats")
  expect_no_warning(member<-ecospat:::.ecospat.ccv.sdm(f$y$sdm.z,f$x,fold,"AUC",0,
    algorithm="GBM",members.only=TRUE))
  expect_equal(unname(member$predictions[,1]),round(1000*p))
  expect_warning(single<-ecospat:::.ecospat.ccv.sdm(f$y$sdm.z,f$x,fold,"AUC",0,
    algorithm="GBM"),"finite probabilities for every site")
  expect_true(all(is.na(single$predictions)))
  p[3]<-1.001
  expect_warning(invalid<-ecospat:::.ecospat.ccv.sdm(f$y$sdm.z,f$x,fold,"AUC",0,
    algorithm="GBM",members.only=TRUE),"finite probabilities for every site")
  expect_true(all(is.na(invalid$predictions)))
})
