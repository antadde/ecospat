ccv.ensemble.fixture <- function() {
  i<-seq_len(144)
  x<-data.frame(a=sin(i*1.7),b=cos(i*.37),c=(i%%37)/37)
  y<-withr::with_seed(32,data.frame(z=rbinom(144,1,plogis(-1.7+2*x$a-2*x$b)),
    a=rbinom(144,1,plogis(-1+2*x$c)),excluded=0))
  rownames(x)<-rownames(y)<-paste0('site',144:1)
  folds<-cbind(i%%3!=0,i%%4!=1)
  dimnames(folds)<-list(rownames(x),c('_allData_RUN1','_allData_RUN2'))
  list(x=x,y=y,folds=folds,xy=data.frame(x=i,y=i))
}

ccv.ensemble.scores <- function(y,p,cutoff=NULL) {
  statistic<-function(t){
    tab<-table(factor(p>t,levels=c(FALSE,TRUE)),factor(y,levels=0:1))
    tn<-tab[1,1];fn<-tab[1,2];fp<-tab[2,1];tp<-tab[2,2];n<-sum(tab)
    expected<-sum(rowSums(tab)*colSums(tab))/n^2
    c(KAPPA=(sum(diag(tab))/n-expected)/(1-expected),TSS=tp/(tp+fn)+tn/(tn+fp)-1)
  }
  if(is.null(cutoff)){
    grid<-unique(round(seq(max(0,min(p)),min(if(max(p)<=1)1 else 1000,max(p)),length.out=100)))
    values<-vapply(grid,statistic,numeric(2))
    best<-apply(values,1,max)
    cutoff<-vapply(1:2,function(k)median(grid[values[k,]==best[k]]),numeric(1))
  }else best<-c(statistic(cutoff[1])[1],statistic(cutoff[2])[2])
  auc<-mean(outer(p[y==1],p[y==0],'>'))+.5*mean(outer(p[y==1],p[y==0],'=='))
  values<-sort(unique(p));roc<-c(-Inf,(head(values,-1)+tail(values,-1))/2,Inf)
  youden<-vapply(roc,function(t)statistic(t)[2],numeric(1))
  list(score=setNames(round(c(best,auc),3),c('KAPPA','TSS','AUC')),
    cutoff=c(cutoff[1:2],roc[which.max(youden)]))
}

ccv.ensemble.direct <- function(y,x,folds,algorithm) {
  w<-rep(1,length(y))
  if(sum(y==0)>sum(y==1))w[y==1]<-round(sum(y==0)/sum(y==1)) else w[y==0]<-round(sum(y==1)/sum(y==0))
  formula<-switch(algorithm,GLM=response~a+I(a^2)+b+I(b^2)+c+I(c^2),
    GAM=as.formula('response~s(a)+s(b)+s(c)',env=asNamespace('mgcv')),response~a+b+c)
  data<-data.frame(response=if(algorithm=='RF')factor(y,levels=0:1) else y,x)
  fits<-vector('list',ncol(folds));p<-matrix(NA_real_,nrow(x),ncol(folds))
  cal.score<-val.score<-threshold<-matrix(NA_real_,3,ncol(folds),dimnames=list(c('KAPPA','TSS','AUC'),colnames(folds)))
  for(j in seq_len(ncol(folds))){
    cal<-folds[,j];args<-list(formula=formula,data=data[cal,,drop=FALSE])
    fit<-switch(algorithm,
      GLM=do.call(stats::glm,c(args,list(family=binomial(),weights=w[cal],mustart=rep(.5,sum(cal)),control=glm.control(maxit=50,epsilon=1e-8)))),
      GAM=do.call(mgcv::gam,c(args,list(family=binomial(),weights=w[cal],method='GCV.Cp',optimizer=c('outer','newton'),control=mgcv::gam.control(epsilon=1e-6,maxit=100)))),
      RF=do.call(randomForest::randomForest,c(args,list(ntree=500,mtry=2,nodesize=5,replace=TRUE,sampsize=sum(cal),strata=data$response[cal]))),
      GBM={
        invisible(capture.output(fit<-do.call(gbm::gbm,c(args,list(weights=w[cal],distribution='bernoulli',
          n.trees=2500,interaction.depth=7,n.minobsinnode=5,shrinkage=.001,bag.fraction=.5,train.fraction=1,
          cv.folds=3,class.stratify.cv=NULL,keep.data=FALSE,verbose=FALSE,n.cores=1)))))
        fit$n.trees_optim<-gbm::gbm.perf(fit,method='cv',plot.it=FALSE);fit
      })
    fits[[j]]<-fit
    q<-ccv.ensemble.raw(fit,x,algorithm)
    p[,j]<-round(1000*q)
    sc<-ccv.ensemble.scores(y[cal],p[cal,j]);cal.score[,j]<-sc$score;threshold[,j]<-sc$cutoff
    val.score[,j]<-ccv.ensemble.scores(y[!cal],p[!cal,j],sc$cutoff)$score
  }
  list(fits=fits,predictions=p,calibration=cal.score,validation=val.score,thresholds=threshold)
}

ccv.ensemble.raw <- function(fit,x,a) {
  as.numeric(if(a=='RF')predict(fit,x,type='prob')[,'1'] else if(a=='GBM')
    predict(fit,x,type='response',n.trees=fit$n.trees_optim) else predict(fit,x,type='response'))
}

ccv.ensemble.fake <- function(f=ccv.ensemble.fixture()) {
  alg<-c('GLM','GAM','RF','GBM');i<-seq_len(nrow(f$x))
  setNames(lapply(seq_along(alg),function(k){
    score<-matrix(rep(c(.2,.4,.6,.8)[k],6),3,2,dimnames=list(c('KAPPA','TSS','AUC'),colnames(f$folds)))
    pred<-cbind(50+(i*7+k*83)%%850,80+(i*13+k*61)%%810)
    dimnames(pred)<-list(rownames(f$x),colnames(f$folds))
    list(fits=list(list(),list()),predictions=pred,calibration=score,validation=score,
      predictor.names=setNames(names(f$x),paste0('x',seq_along(f$x))))
  }),alg)
}

test_that('all supported combinations and algorithm orders use named weighted arithmetic',{
  f<-ccv.ensemble.fixture();fake<-ccv.ensemble.fake(f);calls<-character()
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm,members.only){
    expect_true(members.only);calls<<-c(calls,algorithm);fake[[algorithm]]
  },.package='ecospat')
  alg<-names(fake)
  combinations<-unlist(lapply(2:4,function(n)combn(alg,n,simplify=FALSE)),recursive=FALSE)
  permutations<-function(x)if(length(x)==1)list(x) else unlist(lapply(x,function(a)
    lapply(permutations(setdiff(x,a)),function(z)c(a,z))),recursive=FALSE)
  for(models in c(combinations,permutations(alg))){
    calls<-character()
    out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',0,models)
    expect_identical(calls,models)
    expect_identical(rownames(out$weights),models)
    for(j in 1:2){
      scores<-vapply(models,function(a)fake[[a]]$validation['TSS',j],numeric(1))
      w<-round(scores/sum(scores),3);w<-w/sum(w)
      expected<-vapply(seq_len(nrow(f$x)),function(i)round(sum(vapply(models,function(a)fake[[a]]$predictions[i,j],numeric(1))*w)),numeric(1))
      expect_equal(unname(out$predictions[,j]),expected)
      expect_equal(out$weights[,j],w)
      cal<-f$folds[,j];sc<-ccv.ensemble.scores(f$y$z[cal],expected[cal])
      expect_equal(out$calibration[,j],sc$score)
      expect_equal(unname(out$thresholds[,j]),unname(sc$cutoff))
      expect_equal(out$validation[,j],ccv.ensemble.scores(f$y$z[!cal],expected[!cal],sc$cutoff)$score)
    }
    expect_true(all(out$status=='selected'))
  }
})

test_that('rounded weights are normalized and missing rows remain unavailable',{
  p<-matrix(c(1000,1000,NA,NA,1000,NA,NA,NA,1000,NA,NA,NA),4,3,dimnames=list(NULL,c('RF','GLM','GAM')))
  w<-c(GLM=.333,GAM=.333,RF=.333)
  expect_equal(ecospat:::.ecospat.ccv.weighted(p,w),c(1000,1000,NA,NA))
  expect_equal(ecospat:::.ecospat.ccv.weighted(p[,c('GAM','RF','GLM')],w[c('RF','GAM','GLM')]),c(1000,1000,NA,NA))
  expect_equal(ecospat:::.ecospat.ccv.weighted(p/1000,w,FALSE),c(1,1,NA,NA))
  # Renormalization prevents the historical upper-bound inflation.
  expect_equal(ecospat:::.ecospat.ccv.weighted(matrix(1000,1,3,dimnames=list(NULL,names(w))),
    c(GLM=.334,GAM=.334,RF=.333)),1000)
})

test_that('ensemble member rejection, failure, missingness and dataset selection are distinct',{
  f<-ccv.ensemble.fixture();fake<-ccv.ensemble.fake(f)
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)fake[[algorithm]],.package='ecospat')
  models<-names(fake)
  fake$GLM$validation['TSS',]<-0
  fake$GAM$validation['TSS',]<--.2
  fake$RF$validation['TSS',]<-c(NA,Inf)
  out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',0,models)
  expect_true(all(out$status[c('GLM','GAM'),]=='rejected'))
  expect_true(all(out$status['RF',]=='invalid_score'))
  expect_equal(unname(out$weights['GBM',]),c(1,1))
  expect_equal(out$predictions,fake$GBM$predictions)
  # Preserve a missing run slot, rather than shifting the list.
  fake$GLM$fits<-list(NULL,list())
  fake$GAM<-NULL
  fake$RF$predictions[,]<-NA
  out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',0,models)
  expect_identical(out$status['GLM',1],'fit_failed')
  expect_true(all(out$status['GAM',]=='missing'))
  expect_true(all(out$status['RF',]=='prediction_failed'))
  for(a in names(fake))fake[[a]]$validation[,]<-NA
  out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',0,models)
  expect_identical(out$selection.dataset,'calibration')
  expect_true(all(out$weights['GBM',]>0))
  fake$GBM$validation['AUC',2]<-.7
  fake$GBM$validation['TSS',]<-NA
  warnings<-character()
  expect_error(withCallingHandlers(ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',0,models),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
    'no eligible members in any calibration run')
  expect_true(any(grepl('no eligible members',warnings)))

})

for(models in list(c('GLM','RF'),c('GAM','GBM'),c('GLM','GAM','RF','GBM')))local({
  chosen<-models
  test_that(paste('real ensemble fits, scores, importance and RNG match independent oracles',paste(chosen,collapse='+')) ,{
    f<-ccv.ensemble.fixture();engine<-ecospat:::.ecospat.ccv.sdm
    starts<-ends<-list()
    local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm){
      starts[[algorithm]]<<-.Random.seed;out<-engine(...,algorithm=algorithm)
      ends[[algorithm]]<<-.Random.seed;out
    },.package='ecospat')
    set.seed(113)
    out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'AUC',2,chosen)
    final<-.Random.seed
    direct<-setNames(lapply(chosen,function(a){
      assign('.Random.seed',starts[[a]],envir=.GlobalEnv)
      z<-ccv.ensemble.direct(f$y$z,f$x,f$folds,a)
      expect_identical(.Random.seed,ends[[a]])
      expect_equal(unname(out$members[[a]]$predictions),z$predictions)
      expect_equal(out$members[[a]]$validation,z$validation)
      expect_equal(out$members[[a]]$calibration,z$calibration)
      expect_equal(out$members[[a]]$thresholds,z$thresholds)
      z
    }),chosen)
    for(j in 1:2){
      scores<-vapply(chosen,function(a)direct[[a]]$validation['AUC',j],numeric(1));selected<-chosen[is.finite(scores)&scores>0]
      expect_identical(chosen[out$status[,j]=='selected'],selected)
      expect_equal(out$raw.weights[,j],scores)
      w<-round(scores[selected]/sum(scores[selected]),3);w<-w/sum(w)
      expect_equal(out$weights[selected,j],w)
      p<-vapply(seq_len(nrow(f$x)),function(i)round(sum(vapply(selected,function(a)direct[[a]]$predictions[i,j],numeric(1))*w)),numeric(1))
      expect_equal(unname(out$predictions[,j]),p)
      legacy.w<-round(scores[selected]/sum(scores[selected]),3)
      legacy.p<-vapply(seq_len(nrow(f$x)),function(i)
        round(sum(vapply(selected,function(a)direct[[a]]$predictions[i,j],numeric(1))*legacy.w)),numeric(1))
      cat('Approved normalization',paste(chosen,collapse='+'),'run',j,
        'legacy weight sum',sum(legacy.w),'effective sum',sum(w),
        'changed predictions',sum(p!=legacy.p),'max absolute change',max(abs(p-legacy.p)),'\n')
      cat('Rounded/effective weights:',paste(names(w),legacy.w,format(w,digits=10),collapse='; '),'\n')
      cal<-f$folds[,j];sc<-ccv.ensemble.scores(f$y$z[cal],p[cal])
      expect_equal(out$calibration[,j],sc$score)
      expect_equal(unname(out$thresholds[,j]),unname(sc$cutoff))
      expect_equal(out$validation[,j],ccv.ensemble.scores(f$y$z[!cal],p[!cal],sc$cutoff)$score)
      legacy.cal<-ccv.ensemble.scores(f$y$z[cal],legacy.p[cal])
      legacy.val<-ccv.ensemble.scores(f$y$z[!cal],legacy.p[!cal],legacy.cal$cutoff)
      cat('Normalization calibration/validation score changes:',
        paste(out$calibration[,j]-legacy.cal$score,collapse=','),'/',
        paste(out$validation[,j]-legacy.val$score,collapse=','),'\n')
      predict.all<-function(x){
        prob<-vapply(selected,function(a)ccv.ensemble.raw(direct[[a]]$fits[[j]],x,a),numeric(nrow(x)))
        as.numeric(prob[,sort(selected),drop=FALSE]%*%w[sort(selected)])
      }
      ref<-predict.all(f$x);values<-matrix(NA_real_,2,ncol(f$x))
      for(r in 1:2)for(v in seq_along(f$x)){
        x<-f$x;x[[v]]<-x[[v]][sample.int(nrow(x))]
        values[r,v]<-1-max(round(cor(ref,predict.all(x)),6),0)
      }
      expect_equal(unname(out$importance[,j]),round(colMeans(values),2))
    }
    expect_identical(.Random.seed,final)
  })
})

test_that('partial member/run failures retain available members without invented scores',{
  f<-ccv.ensemble.fixture();fake<-ccv.ensemble.fake(f);failure<-FALSE
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm){
    if(failure && algorithm=='GLM')stop('deliberate algorithm failure')
    fake[[algorithm]]
  },.package='ecospat')
  fake$GLM$predictions[,1]<-NA
  fake$RF$validation['TSS',1]<-NA
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',0,c('GLM','RF')),'no eligible members')
  expect_true(all(is.na(out$predictions[,1])))
  expect_true(all(is.finite(out$predictions[,2])))
  expect_identical(out$status['GLM',1],'prediction_failed')
  expect_true(is.na(out$raw.weights['RF',1]))
  failure<-TRUE
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',0,c('GLM','GBM')),'deliberate algorithm failure')
  expect_true(all(out$status['GLM',]=='failed'))
  expect_true(all(is.na(out$raw.weights['GLM',])))
  expect_equal(unname(out$weights['GBM',]),c(1,1))
})

test_that('ensemble importance recomputes raw fixed-weight predictions for every permutation',{
  f<-ccv.ensemble.fixture();fake<-ccv.ensemble.fake(f);models<-c('RF','GLM','GAM')
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)fake[[algorithm]],.package='ecospat')
  calls<-list()
  probability<-function(member,run,predictors,algorithm){
    calls[[length(calls)+1L]]<<-list(a=algorithm,j=run,x=predictors)
    plogis((match(algorithm,names(fake))-.5)*predictors$a + run*predictors$b + predictors$c^2)
  }
  local_mocked_bindings(.ecospat.ccv.sdm.probability=probability,.package='ecospat')
  set.seed(78)
  out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',2,models)
  final<-.Random.seed
  expect_length(calls,2*length(models)*(1+2*ncol(f$x)))
  set.seed(78)
  for(j in 1:2){
    w<-out$weights[models,j]
    direct<-function(x){
      p<-vapply(models,function(a)plogis((match(a,names(fake))-.5)*x$a+j*x$b+x$c^2),numeric(nrow(x)))
      as.numeric(p%*%w)
    }
    ref<-direct(f$x);values<-matrix(NA_real_,2,ncol(f$x))
    for(r in 1:2)for(v in seq_along(f$x)){
      x<-f$x;x[[v]]<-x[[v]][sample.int(nrow(x))]
      values[r,v]<-1-max(round(cor(ref,direct(x)),6),0)
    }
    expect_equal(unname(out$importance[,j]),round(colMeans(values),2))
  }
  expect_identical(.Random.seed,final)
  # No member is refitted and no weights are recomputed during permutation.
  expect_equal(out$weights[,1],round(c(RF=.6,GLM=.2,GAM=.4)/1.2,3))
})

test_that('SDM ensembles preserve public arrays, saved files and single-run dimensions',{
  f<-ccv.ensemble.fixture();core<-ecospat:::.ecospat.ccv.sdm.ensemble;captured<-list()
  local_mocked_bindings(.ecospat.ccv.sdm.ensemble=function(response,...){
    result<-core(response,...);captured[[paste(response,collapse='')]]<<-result;result
  },.package='ecospat')
  if (requireNamespace("biomod2", quietly = TRUE)) local_mocked_bindings(BIOMOD_FormatingData=function(...)stop('unexpected biomod2 execution'),.package='biomod2')
  withr::local_dir(withr::local_tempdir())
  set.seed(411)
  r<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=2,
    ESM='NO',models.sdm=c('GLM','GAM','RF','GBM'),VarImport=1,modeling.id='full')
  expect_length(r,12);expect_identical(r$output.files, character())
  expect_false(dir.exists('full'))
  expect_identical(r$DataSplitTable,f$folds)
  expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]],c('z','a'))
  expect_true(all(is.nan(r$allSites.averagePredictions.eval[,'excluded'])))
  for(s in c('z','a')){
    expected<-captured[[paste(f$y[[s]],collapse='')]]
    expect_equal(unname(r$singleSpecies.ensembleEvaluationScore[,s,]),unname(expected$validation))
    expect_equal(unname(r$singleSpecies.ensembleVariableImportance[,s,]),unname(expected$importance))
    for(j in 1:2){
      cal<-f$folds[,j]
      expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions[s,seq_len(sum(cal)),j]),unname(expected$predictions[cal,j]))
      expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[s,seq_len(sum(!cal)),j]),unname(expected$predictions[!cal,j]))
    }
  }
  expect_identical(ccv.test.roundtrip(r), r)
  one<-ecospat:::ecospat.CCV.modeling(f$y['z'],f$x,f$xy,DataSplitTable=f$folds[,2,drop=FALSE],minNbPredictors=2,
    ESM='NO',VarImport=0,modeling.id='one')
  expect_identical(dim(one$singleSpecies.ensembleEvaluationScore),c(3L,1L,1L))
  expect_identical(dim(one$singleSpecies.evaluationSites.ensemblePredictions),c(1L,36L,1L))
  expect_false(dir.exists('one'))
  expect_error(ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,ESM='NO',
    models.sdm=c('GLM','RF'),parallel=TRUE,modeling.id='parallel'),'sequential')
  expect_error(ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,ESM='NO',
    models.sdm=c('GLM','GLM'),modeling.id='duplicate'),'unique')
})

test_that('hybrid native SDM ensembles coexist with ESMs using actual caller RNG',{
  f<-ccv.ensemble.fixture()
  f$y<-data.frame(sdm.z=f$y$a,esm.r=f$y$z,excluded=0,sdm.a=1-f$y$a,row.names=rownames(f$x))
  core<-ecospat:::.ecospat.ccv.sdm.ensemble;esm<-ecospat.ESM.Modeling
  ensemble.starts<-list();captured<-list();esm.starts<-list();species<-character()
  local_mocked_bindings(.ecospat.ccv.sdm.ensemble=function(response,...){
    key<-paste(response,collapse='');ensemble.starts[[key]]<<-.Random.seed
    result<-core(response,...);captured[[key]]<<-result;result
  },ecospat.ESM.Modeling=function(data,...){
    esm.starts[[data$species]]<<-.Random.seed;species<<-c(species,data$species);esm(data,...)
  },.package='ecospat')
  if (requireNamespace("biomod2", quietly = TRUE)) local_mocked_bindings(BIOMOD_FormatingData=function(...)stop('unexpected biomod2 execution'),.package='biomod2')
  withr::local_dir(withr::local_tempdir())
  set.seed(144)
  r<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=12,
    ESM='YES',models.sdm=c('GLM','GAM','RF','GBM'),models.esm=c('GLM','RF'),VarImport=1,modeling.id='hybrid')
  final<-.Random.seed
  expect_identical(species,'esm.r')
  expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]],c('esm.r','sdm.a','sdm.z'))
  expect_false(dir.exists('hybrid/sdm.z'));expect_false(dir.exists('hybrid/sdm.a'))
  expect_false(dir.exists('hybrid/excluded'))
  for(s in c('sdm.z','sdm.a')){
    key<-paste(f$y[[s]],collapse='');assign('.Random.seed',ensemble.starts[[key]],envir=.GlobalEnv)
    direct<-core(as.numeric(f$y[[s]]),f$x,f$folds,'AUC',1,c('GLM','GAM','RF','GBM'))
    for(field in setdiff(names(direct),'members'))expect_identical(direct[[field]],captured[[key]][[field]])
    expect_equal(unname(r$singleSpecies.ensembleVariableImportance[,s,]),unname(direct$importance))
    expect_equal(unname(r$singleSpecies.ensembleEvaluationScore[,s,]),unname(direct$validation))
    for(j in 1:2){
      cal<-f$folds[,j]
      expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions[s,seq_len(sum(cal)),j]),unname(direct$predictions[cal,j]))
      expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[s,seq_len(sum(!cal)),j]),unname(direct$predictions[!cal,j]))
    }
  }
  expect_identical(.Random.seed,esm.starts$esm.r)
  direct<-esm(list(response=f$y$esm.r,predictors=f$x,species='esm.r'),DataSplitTable=f$folds,
    weighting.score='AUC',models=c('GLM','RF'),Prevalence=NULL,modeling.id='ccv',outdir='direct-esm')
  ef<-ecospat.ESM.EnsembleModeling(direct,weighting.score='AUC',models=c('GLM','RF'), pooled.evaluation = FALSE)
  expect_identical(.Random.seed,final)
  for(j in 1:2){
    cal<-f$folds[,j];p<-ef$ESM.fit[[paste0('RUN',j,'_EF_ESM')]]
    expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions['esm.r',seq_len(sum(cal)),j]),unname(p[cal]))
    expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions['esm.r',seq_len(sum(!cal)),j]),unname(p[!cal]))
    score<-ef$ESM.evaluations[ef$ESM.evaluations$RUN==paste0('RUN',j)&ef$ESM.evaluations$technique=='EF',c('Kappa','TSS','AUC')]
    expect_equal(unname(r$singleSpecies.ensembleEvaluationScore[,'esm.r',j]),as.numeric(score[1,]))
  }
})

test_that('biomod2 4.2-6-2 fitted references and EMwmean methods remain reproducible',{
  skip_if_not_installed('biomod2')
  skip_if(package_version(getNamespaceVersion('biomod2'))!=package_version('4.2-6-2'),
    'Historical reference requires biomod2 4.2-6-2; production does not')
  f<-ccv.ensemble.fixture();models<-c('GLM','GAM','RF','GBM')
  withr::local_dir(withr::local_tempdir())
  attach(list(ModelsTable=biomod2::ModelsTable),name='p5-historical-options')
  on.exit(detach('p5-historical-options'),add=TRUE)
  foreach::registerDoSEQ()
  formatted<-biomod2::BIOMOD_FormatingData(resp.var=f$y$z,expl.var=f$x,resp.xy=f$xy,resp.name='historical',na.rm=FALSE)
  warnings<-character()
  collect<-function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}
  options<-withCallingHandlers(biomod2::bm_ModelingOptions(data.type='binary',models=models,
    strategy='bigboss',bm.format=formatted),warning=collect)
  # Correct only the known gam::s namespace artifact. All other effective
  # historical settings are retained, with corrected weighted CV in gbm >=2.3.
  gam<-grep('^GAM',names(options@options),value=TRUE)
  options@options[[gam]]@args.values[[1]]$formula<-as.formula('historical~s(a)+s(b)+s(c)',env=asNamespace('mgcv'))
  seeds<-new.env();seeds$value<-setNames(vector('list',4),models)
  record<-function(a){force(a);function(){seeds$value[[a]][[length(seeds$value[[a]])+1L]]<-.Random.seed}}
  specifications<-list(GLM=c('glm','stats'),GAM=c('gam','mgcv'),RF=c('randomForest','randomForest'),GBM=c('gbm','gbm'))
  traced<-character()
  withr::defer(for(a in traced)untrace(specifications[[a]][1],where=asNamespace(specifications[[a]][2])))
  for(a in models){
    trace(specifications[[a]][1],where=asNamespace(specifications[[a]][2]),tracer=record(a),print=FALSE)
    traced<-c(traced,a)
  }
  old<-withCallingHandlers(biomod2::BIOMOD_Modeling(bm.format=formatted,models=models,
    metric.eval=c('KAPPA','TSS','ROC'),CV.strategy='user.defined',CV.user.table=f$folds,OPT.user=options,
    prevalence=NULL,modeling.id='ccv',var.import=0,seed.val=123,scale.models=FALSE),warning=collect)
  for(a in models)untrace(specifications[[a]][1],where=asNamespace(specifications[[a]][2]))
  traced<-character()
  expect_true(all(grepl('Only one GAM|CV.do.full.model.*disabled|transpose=TRUE.*deprecated',warnings)))
  evaluations<-biomod2::get_evaluations(old)
  built<-biomod2::get_built_models(old)
  wrappers<-setNames(lapply(built,function(n){biomod2::BIOMOD_LoadModels(old,full.name=n);get(n)}),built)
  matched<-list();max.probability.difference<-0
  for(a in models){
    expect_length(seeds$value[[a]],2)
    matched[[a]]<-list(fits=vector('list',2),predictions=matrix(NA_real_,144,2),
      calibration=matrix(NA_real_,3,2,dimnames=list(c('KAPPA','TSS','AUC'),NULL)),
      validation=matrix(NA_real_,3,2,dimnames=list(c('KAPPA','TSS','AUC'),NULL)))
    for(j in 1:2){
      name<-paste0('historical_allData_RUN',j,'_',a)
      historical<-biomod2::get_formal_model(wrappers[[name]])
      assign('.Random.seed',seeds$value[[a]][[j]],envir=.GlobalEnv)
      native<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds[,j,drop=FALSE],'AUC',0,algorithm=a,members.only=TRUE)
      expected<-as.numeric(if(a=='GBM')predict(historical,f$x,type='response',n.trees=wrappers[[name]]@n.trees_optim) else
        if(a=='RF')predict(historical,f$x,type='prob')[,'1'] else predict(historical,f$x,type='response'))
      raw<-ecospat:::.ecospat.ccv.sdm.probability(native,1,f$x,a)
      max.probability.difference<-max(max.probability.difference,max(abs(raw-expected)))
      expect_equal(raw,expected,tolerance=1e-12)
      expect_equal(as.numeric(native$predictions[,1]),round(1000*expected))
      if(a %in% c('GLM','GAM'))expect_equal(unname(coef(native$fits[[1]])),unname(coef(historical)),tolerance=1e-10)
      if(a=='GBM'){
        expect_identical(native$fits[[1]]$cv.error,historical$cv.error)
        expect_equal(native$fits[[1]]$n.trees_optim,wrappers[[name]]@n.trees_optim)
      }
      ev<-evaluations[evaluations$full.name==name,]
      ev<-ev[match(c('KAPPA','TSS','ROC'),ev$metric.eval),]
      expect_equal(unname(native$calibration[,1]),ev$calibration)
      expect_equal(unname(native$validation[,1]),ev$validation)
      matched[[a]]$fits[[j]]<-native$fits[[1]]
      matched[[a]]$predictions[,j]<-native$predictions[,1]
      matched[[a]]$calibration[,j]<-native$calibration[,1]
      matched[[a]]$validation[,j]<-native$validation[,1]
      matched[[a]]$predictor.names<-native$predictor.names
    }
  }
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)matched[[algorithm]],.package='ecospat')
  original.sample<-base::sample.int;plans<-list()
  local_mocked_bindings(sample.int=function(n,...){
    value<-original.sample(n,...);plans[[length(plans)+1L]]<<-value;value
  },.package='base')
  plan.index<-0L
  local_mocked_bindings(.randomise_data=function(expl.var,v,...){
    plan.index<<-plan.index+1L
    out<-expl.var;out[[v]]<-out[[v]][plans[[plan.index]]];out
  },.package='biomod2')
  for(algorithms in list(c('GLM','RF'),c('GAM','GBM'),models)){
    # Exercise the complete historical wrapper too, explicitly testing its
    # holdout-threshold defect against the intended calibration-cutoff oracle.
    chosen<-built[sub('.*_','',built)%in%algorithms]
    historical.output<-withCallingHandlers(tryCatch(biomod2::BIOMOD_EnsembleModeling(old,
      models.chosen=chosen,em.by='PA+run',metric.select='ROC',metric.select.thresh=NULL,
      metric.eval=c('KAPPA','TSS','ROC'),em.algo='EMwmean',EMwmean.decay='proportional',var.import=0),
      error=function(e)e),warning=collect)
    if(inherits(historical.output,'error')){
      expect_match(conditionMessage(historical.output),'undefined columns|argument of length 0')
      cat('Historical wrapper',paste(algorithms,collapse='+'),'error:',conditionMessage(historical.output),'\n')
    }
    plans<-list();plan.index<-0L;set.seed(99)
    result<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'AUC',2,algorithms)
    for(j in 1:2){
      selected<-algorithms[result$status[,j]=='selected']
      names<-paste0('historical_allData_RUN',j,'_',selected)
      scores<-vapply(selected,function(a)matched[[a]]$validation['AUC',j],numeric(1))
      w<-round(round(scores,3)/sum(round(scores,3)),3)
      historical<-methods::new('EMwmean_biomod2_model',model=names,model_name='reference',
        model_class='EMwmean',dir_name='.',resp_name='historical',modeling.id='ccv',expl_var_names=names(f$x),
        penalization_scores=setNames(w,names))
      predictions<-as.data.frame(setNames(lapply(selected,function(a)matched[[a]]$predictions[,j]),names))
      p<-biomod2::predict(historical,predictions,data_as_formal_predictions=TRUE,on_0_1000=TRUE)
      effective<-w/sum(w)
      native.p<-round(as.numeric(as.matrix(predictions)%*%effective)/sum(effective))
      expect_equal(as.numeric(result$predictions[,j]),native.p)
      expect_equal(result$weights[selected,j],effective)
      expect_equal(as.numeric(p),round(as.numeric(as.matrix(predictions)%*%w)))
      cat('Approved normalization versus historical',paste(algorithms,collapse='+'),'run',j,
        'weight sum',sum(w),'max prediction change',max(abs(native.p-as.numeric(p))),'\n')
      if(!inherits(historical.output,'error')){
        pred<-biomod2::get_predictions(historical.output,model.as.col=TRUE)
        column<-grep(paste0('_RUN',j,'(_|$)'),colnames(pred))
        expect_length(column,1)
        expect_equal(as.numeric(p),as.numeric(pred[,column]))
        ev<-biomod2::get_evaluations(historical.output)
        ev<-ev[grepl(paste0('_RUN',j,'(_|$)'),ev$full.name),]
        ev<-ev[match(c('KAPPA','TSS','ROC'),ev$metric.eval),]
        legacy.cal<-ccv.ensemble.scores(f$y$z[f$folds[,j]],p[f$folds[,j]])
        expect_equal(unname(legacy.cal$score),ev$calibration)
        expect_equal(unname(legacy.cal$cutoff),ev$cutoff)
        expect_equal(unname(ccv.ensemble.scores(f$y$z[!f$folds[,j]],p[!f$folds[,j]])$score['AUC']),ev$validation[3])
        # The legacy wrapper's ["cutoff", metric] lookup returns NULL, so
        # Kappa/TSS validation thresholds are incorrectly reoptimized on holdout.
        held.out<-ccv.ensemble.scores(f$y$z[!f$folds[,j]],p[!f$folds[,j]])
        expect_equal(ev$validation,unname(held.out$score))
        cat('Legacy validation minus calibration-cutoff validation',paste(algorithms,collapse='+'),
          'run',j,':',paste(ev$validation-result$validation[,j],collapse=', '),'\n')
      }
      sc<-ccv.ensemble.scores(f$y$z[f$folds[,j]],native.p[f$folds[,j]])
      expect_equal(result$calibration[,j],sc$score)
      expect_equal(result$validation[,j],ccv.ensemble.scores(f$y$z[!f$folds[,j]],native.p[!f$folds[,j]],sc$cutoff)$score)
      importance<-biomod2::bm_VariablesImportance(historical,f$x,nb.rep=2,do.progress=FALSE,seed.val=123)
      means<-tapply(importance$var.imp,importance$expl.var,mean)
      expect_equal(unname(result$importance[,j]),as.numeric(round(means[names(f$x)],2)))
    }
  }
  cat('Matched historical member maximum probability difference:',max.probability.difference,'\n')
  # Capture, rather than reproduce, the historical singleton dimension defect.
  only<-methods::new('EMwmean_biomod2_model',model=built[1],penalization_scores=1)
  single<-biomod2::predict(only,setNames(data.frame(matched$GLM$predictions[,1]),built[1]),data_as_formal_predictions=TRUE,on_0_1000=TRUE)
  expect_length(single,1)
  empty<-methods::new('EMwmean_biomod2_model',model=character(),penalization_scores=numeric())
  expect_error(biomod2::predict(empty,data.frame(),data_as_formal_predictions=TRUE),'no single model')
})

test_that('actual fit and prediction failures leave a usable RF ensemble',{
  f<-ccv.ensemble.fixture()
  local_mocked_bindings(glm=function(...)stop('deliberate GLM fit failure'),.package='stats')
  warnings<-capture_warnings(out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'AUC',0,c('GLM','RF')))
  expect_length(warnings,2)
  expect_true(all(out$status['GLM',]=='fit_failed'))
  expect_true(all(is.na(out$raw.weights['GLM',])))
  expect_true(all(out$weights['RF',]==1))
  expect_true(all(is.finite(out$predictions)))
})

test_that('actual member prediction failure does not discard other members',{
  f<-ccv.ensemble.fixture();original<-stats::predict
  local_mocked_bindings(predict=function(object,...){
    if(inherits(object,'glm'))stop('deliberate member prediction failure')
    original(object,...)
  },.package='stats')
  warnings<-capture_warnings(out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'AUC',0,c('GLM','RF')))
  expect_length(warnings,2)
  expect_true(all(out$status['GLM',]=='prediction_failed'))
  expect_true(all(out$weights['RF',]==1))
  expect_true(all(is.finite(out$predictions)))
})

test_that('one selected member retains observation dimensions and ensemble importance',{
  f<-ccv.ensemble.fixture();fake<-ccv.ensemble.fake(f);seen<-character()
  fake$GLM$validation['TSS',]<-0
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)fake[[algorithm]],
    .ecospat.ccv.sdm.probability=function(member,run,predictors,algorithm){
      seen<<-c(seen,algorithm);plogis(predictors$a+run*predictors$c)
    },.package='ecospat')
  out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',1,c('GLM','GBM'))
  expect_identical(dim(out$predictions),c(144L,2L))
  expect_equal(out$predictions,fake$GBM$predictions)
  expect_identical(unique(seen),'GBM')
  expect_true(all(is.finite(out$importance)))
  expect_true(all(out$weights['GBM',]==1))
})

test_that('no eligible ensemble produces a clear public failure without fabricated files',{
  f<-ccv.ensemble.fixture();fake<-ccv.ensemble.fake(f)
  for(a in names(fake))fake[[a]]$validation[,]<-0
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)fake[[algorithm]],.package='ecospat')
  withr::local_dir(withr::local_tempdir());before<-getwd();warnings<-character()
  expect_error(withCallingHandlers(ecospat:::ecospat.CCV.modeling(f$y['z'],f$x,f$xy,
    DataSplitTable=f$folds,minNbPredictors=2,ESM='NO',VarImport=0,modeling.id='none'),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),
    'no eligible members in any calibration run')
  expect_identical(getwd(),before)
  expect_length(warnings,2)
  expect_false(file.exists('none.ccv.modeling.RData'))
  expect_length(list.files('none'),0)
})

test_that('failed ensemble permutation predictions retain weights and fitted results',{
  f<-ccv.ensemble.fixture();fake<-ccv.ensemble.fake(f)
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)fake[[algorithm]],
    .ecospat.ccv.sdm.probability=function(member,run,predictors,algorithm){
      if(algorithm=='RF' && !identical(predictors,f$x))stop('deliberate ensemble permutation failure')
      plogis(predictors$a+run*predictors$c)
    },.package='ecospat')
  warnings<-capture_warnings(out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,'TSS',1,c('GLM','RF')))
  expect_length(warnings,6)
  expect_true(all(grepl('ensemble importance unavailable',warnings)))
  expect_true(all(is.na(out$importance)))
  expect_true(all(is.finite(out$predictions)))
  expect_true(all(out$status=='selected'))
  expect_equal(unname(out$weights[,1]),c(.25,.75))
})

test_that('selection metrics and reordered metric rows keep weight identities',{
  f<-ccv.ensemble.fixture();fake<-ccv.ensemble.fake(f)
  values<-list(GLM=c(KAPPA=.1,TSS=.2,AUC=.9),RF=c(KAPPA=.9,TSS=.8,AUC=.1))
  for(a in names(values)){
    fake[[a]]$validation[,]<-values[[a]]
    fake[[a]]$validation<-fake[[a]]$validation[c('AUC','KAPPA','TSS'),,drop=FALSE]
  }
  local_mocked_bindings(.ecospat.ccv.sdm=function(...,algorithm)fake[[algorithm]],.package='ecospat')
  for(metric in c('KAPPA','TSS','AUC')){
    out<-ecospat:::.ecospat.ccv.sdm.ensemble(f$y$z,f$x,f$folds,metric,0,c('RF','GLM'))
    w<-c(RF=values$RF[metric],GLM=values$GLM[metric]);names(w)<-c('RF','GLM')
    expect_equal(out$weights[,1],w)
    expect_equal(out$raw.weights[,1],w)
    expected<-round(fake$RF$predictions[,1]*w['RF']+fake$GLM$predictions[,1]*w['GLM'])
    expect_equal(as.numeric(out$predictions[,1]),as.numeric(expected))
  }
})
