ccv.gbm.oracle <- function(y,x,cal) {
  w<-rep(1,length(y))
  if(sum(y==0)>sum(y==1)) w[y==1]<-round(sum(y==0)/sum(y==1)) else
    w[y==0]<-round(sum(y==1)/sum(y==0))
  d<-data.frame(response=y,x,weights=w)
  formula<-reformulate(names(x),response='response')
  invisible(capture.output(fit<-gbm::gbm(formula,data=d[cal,,drop=FALSE],weights=weights,
    distribution='bernoulli',n.trees=2500,interaction.depth=7,n.minobsinnode=5,
    shrinkage=.001,bag.fraction=.5,train.fraction=1,cv.folds=3,
    class.stratify.cv=NULL,keep.data=FALSE,verbose=FALSE,n.cores=1)))
  fit$n.trees_optim<-gbm::gbm.perf(fit,method='cv',plot.it=FALSE)
  list(fit=fit,probabilities=as.numeric(predict(fit,x,type='response',n.trees=fit$n.trees_optim)))
}

ccv.gbm.check <- function(f,mode,id) {
  withr::local_dir(withr::local_tempdir())
  engine<-ecospat:::.ecospat.ccv.sdm; recorded<-list(); states<-list()
  local_mocked_bindings(.ecospat.ccv.sdm=function(response,...){
    key<-paste(response,collapse='');states[[key]]<<-.Random.seed
    out<-engine(response,...); recorded[[key]]<<-out;out
  },.package='ecospat')
  set.seed(152)
  r<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    minNbPredictors=2,ESM=mode,models.sdm='GBM',models.esm='GLM',VarImport=0,modeling.id=id)
  final<-.Random.seed
  expect_length(r,12);expect_identical(r$output.files, character())
  expect_identical(r$DataSplitTable,f$folds)
  expect_identical(r$output.files, character())
  expect_false(dir.exists(id)) # No species/model directories.
  for(s in setdiff(names(f$y),'excluded')) {
    key<-paste(f$y[[s]],collapse=''); assign('.Random.seed',states[[key]],envir=.GlobalEnv)
    out<-recorded[[key]]
    oracles<-lapply(seq_len(ncol(f$folds)),function(j)ccv.gbm.oracle(f$y[[s]],f$x,f$folds[,j]))
    for(j in seq_len(ncol(f$folds))) {
      cal<-f$folds[,j]; oracle<-oracles[[j]]
      actual<-out$fits[[j]]
      expect_identical(actual$distribution$name,'bernoulli')
      for(field in c('n.trees','interaction.depth','shrinkage','n.minobsinnode','bag.fraction',
        'train.fraction','cv.folds','cv.error','train.error','trees','c.splits','var.type'))
        expect_equal(actual[[field]],oracle$fit[[field]])
      expect_equal(actual$n.trees_optim,which.min(actual$cv.error))
      expect_equal(actual$n.trees_optim,oracle$fit$n.trees_optim)
      expect_equal(as.numeric(predict(actual,setNames(f$x,paste0('x',seq_along(f$x))),type='response',
        n.trees=actual$n.trees_optim)),oracle$probabilities)
      expected<-round(1000*oracle$probabilities)
      expect_equal(unname(out$predictions[,j]),expected)
      expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions[s,seq_len(sum(cal)),j]),expected[cal])
      expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[s,seq_len(sum(!cal)),j]),expected[!cal])
      expect_equal(r$singleSpecies.ensembleEvaluationScore[,s,j],out$validation[,j])
      expect_equal(unname(out$weights[j]),1)
    }
  }
  # Replay just the actual independent fit/predict sequence, without diagnostic
  # predictions above, to verify the complete species-level RNG schedule.
  set.seed(152)
  for(s in intersect(names(f$y),dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]]))
    for(j in seq_len(ncol(f$folds))) ccv.gbm.oracle(f$y[[s]],f$x,f$folds[,j])
  expect_identical(.Random.seed,final)
  expect_true(all(is.na(r$singleSpecies.ensembleVariableImportance)))
  if('excluded'%in%names(f$y)) expect_true(all(is.nan(r$allSites.averagePredictions.eval[,'excluded'])))
  expect_equal(ccv.test.roundtrip(r), r)
  invisible(r)
}

for(mode in c('NO','YES')) local({
  selected<-mode
  test_that(paste('native full GBM preserves CCV predictions and contracts in',selected),{
    r<-ccv.gbm.check(ccv.sdm.fixture(),selected,'gbm')
    expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]],if(selected=='YES') c('a','z') else c('z','a'))
  })
})

test_that('GBM factors, unused levels, single species and single runs are preserved',{
  f<-ccv.sdm.fixture()
  f$x$c<-factor(rep(c('dry','wet','middle','dry','wet'),length.out=144),levels=c('wet','middle','dry','unused'))
  f$x$d<-ordered(rep(c('low','high','mid'),48),levels=c('low','mid','high'))
  f$y<-f$y['z'];f$folds<-f$folds[,2,drop=FALSE]
  r<-ccv.gbm.check(f,'NO','factor')
  expect_identical(dim(r$singleSpecies.ensembleEvaluationScore),c(3L,1L,1L))
})

test_that('GBM permutation importance, validation scores and RNG have independent oracles',{
  f<-ccv.sdm.fixture(); set.seed(52)
  out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds,'AUC',2,algorithm='GBM')
  final<-.Random.seed;set.seed(52)
  oracles<-lapply(1:2,function(j)ccv.gbm.oracle(f$y$z,f$x,f$folds[,j]))
  for(j in 1:2){
    reference<-round(1000*oracles[[j]]$probabilities)
    for(v in names(f$x)){
      imp<-replicate(2,{
        shuffled<-f$x;shuffled[[v]]<-shuffled[[v]][sample.int(nrow(shuffled))]
        p<-round(1000*predict(oracles[[j]]$fit,shuffled,type='response',n.trees=oracles[[j]]$fit$n.trees_optim))
        1-max(round(cor(reference,p),6),0)
      })
      expect_equal(out$importance[v,j],round(mean(imp),2))
    }
    idx<-!f$folds[,j];y<-f$y$z[idx];p<-reference[idx]
    auc<-mean(outer(p[y==1],p[y==0],'>'))+.5*mean(outer(p[y==1],p[y==0],'=='))
    expect_equal(out$validation['AUC',j],round(auc,3))
    for(k in 1:2){
      b<-p>out$thresholds[k,j];tp<-sum(b&y==1);tn<-sum(!b&y==0);fp<-sum(b&y==0);fn<-sum(!b&y==1)
      n<-length(y);chance<-((tp+fp)*(tp+fn)+(tn+fn)*(tn+fp))/n^2
      score<-if(k==1)((tp+tn)/n-chance)/(1-chance) else tp/(tp+fn)+tn/(tn+fp)-1
      expect_equal(out$validation[k,j],round(score,3))
    }
  }
  expect_identical(.Random.seed,final)
})

test_that('native GBM SDMs coexist with native ESMs using the actual sequential RNG state',{
  data('ecospat_test_niche_inv',package='ecospat',envir=environment())
  x<-ecospat_test_niche_inv;a<-which(x$species_occ==0);p<-which(x$species_occ==1)
  x<-x[sort(c(a[round(seq(1,length(a),length.out=60))],p[round(seq(1,length(p),length.out=30))])),]
  f<-list(x=setNames(x[c('aetpet','gdd','p')],c('a','b','c')),
    y=data.frame(z=rep(0:1,45),a=rep(1:0,45),rare=x$species_occ,excluded=0,row.names=rownames(x)),
    xy=x[c('x','y')],folds=matrix(TRUE,90,2,dimnames=list(rownames(x),paste0('_allData_RUN',1:2))))
  for(v in 0:1){s<-which(x$species_occ==v);f$folds[s[seq(2,length(s),3)],1]<-FALSE;f$folds[s[seq(1,length(s),4)],2]<-FALSE}
  # Give SDM species a predictor signal and balanced counts in each shared
  # fold combination. A constant GBM at its CV optimum is correctly unavailable.
  group<-interaction(f$folds[,1],f$folds[,2])
  z<-numeric(nrow(x))
  for(g in levels(group)){
    sites<-which(group==g);sites<-sites[order(x$gdd[sites])]
    z[sites[seq_len(floor(length(sites)/2))]]<-1
  }
  f$y$z<-z;f$y$a<-1-z
  engine<-ecospat.ESM.Modeling;sdm<-ecospat:::.ecospat.ccv.sdm
  starts<-list();sdm.starts<-list();calls<-character();sdm.results<-list()
  local_mocked_bindings(ecospat.ESM.Modeling=function(data,...){
    starts[[data$species]]<<-.Random.seed;calls<<-c(calls,data$species);engine(data,...)
  },.ecospat.ccv.sdm=function(response,...){
    key<-paste(response,collapse='');sdm.starts[[key]]<<-.Random.seed
    out<-sdm(response,...);sdm.results[[key]]<<-out;out
  },.package='ecospat')
  withr::local_dir(withr::local_tempdir())
  for(algorithms in list('GLM',c('GLM','RF'))){
    id<-paste0('mixed-',length(algorithms));calls<-character()
    set.seed(512)
    r<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=7,
      ESM='YES',models.sdm='GBM',models.esm=algorithms,VarImport=0,modeling.id=id)
    final<-.Random.seed
    expect_identical(calls,'rare')
    expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]],c('a','rare','z'))
    expect_false(dir.exists(file.path(id,'z')));expect_false(dir.exists(file.path(id,'excluded')))
    for(s in c('z','a')){
      key<-paste(f$y[[s]],collapse='');assign('.Random.seed',sdm.starts[[key]],envir=.GlobalEnv)
      for(j in 1:2){
        cal<-f$folds[,j];oracle<-ccv.gbm.oracle(f$y[[s]],f$x,cal)
        expected<-round(1000*oracle$probabilities)
        expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions[s,seq_len(sum(cal)),j]),expected[cal])
        expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[s,seq_len(sum(!cal)),j]),expected[!cal])
        expect_equal(r$singleSpecies.ensembleEvaluationScore[,s,j],sdm.results[[key]]$validation[,j])
      }
    }
    expect_identical(.Random.seed,starts$rare)
    assign('.Random.seed',starts$rare,envir=.GlobalEnv)
    direct<-engine(list(response=as.numeric(f$y$rare),predictors=f$x,species='rare'),
      DataSplitTable=f$folds,models=algorithms,weighting.score='AUC',Prevalence=NULL,modeling.id='ccv',outdir=paste0(id,'-direct'))
    ef<-ecospat.ESM.EnsembleModeling(direct,models=algorithms,weighting.score='AUC', pooled.evaluation = FALSE)
    expect_identical(.Random.seed,final)
    technique<-if(length(algorithms)>1)'EF' else algorithms
    for(j in 1:2){
      cal<-f$folds[,j];p<-ef$ESM.fit[[paste0('RUN',j,'_',technique,'_ESM')]]
      expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions['rare',seq_len(sum(cal)),j]),unname(p[cal]))
      expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions['rare',seq_len(sum(!cal)),j]),unname(p[!cal]))
      score<-ef$ESM.evaluations[ef$ESM.evaluations$RUN==paste0('RUN',j)&ef$ESM.evaluations$technique==technique,c('Kappa','TSS','AUC')]
      expect_equal(unname(r$singleSpecies.ensembleEvaluationScore[,'rare',j]),as.numeric(score[1,]))
    }
  }
})

test_that('public GBM failures, importance and persistence preserve CCV contracts',{
  f<-ccv.sdm.fixture();f$y<-f$y['z']
  withr::local_dir(withr::local_tempdir())
  set.seed(912)
  first<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=2,
    ESM='NO',models.sdm='GBM',VarImport=2,modeling.id='first')
  state<-.Random.seed
  set.seed(912)
  second<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=2,
    ESM='NO',models.sdm='GBM',VarImport=2,modeling.id='second')
  expect_identical(.Random.seed,state)
  for(field in setdiff(names(first),'modeling.id')) expect_identical(first[[field]],second[[field]])
  expect_true(all(is.finite(first$singleSpecies.ensembleVariableImportance)))
  expect_false(dir.exists('first'))
  original<-gbm::gbm;n<-0L
  local_mocked_bindings(gbm=function(formula,data,weights,...){
    n<<-n+1L;if(n==1L)stop('missing GBM run')
    w<-eval(substitute(weights),data,parent.frame())
    do.call(original,c(list(formula=formula,data=data,weights=w),list(...)))
  },.package='gbm')
  expect_warning(failed<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=2,
    ESM='NO',models.sdm='GBM',VarImport=0,modeling.id='failed'),'missing GBM run')
  expect_true(all(is.na(failed$singleSpecies.calibrationSites.ensemblePredictions[,,1])))
  expect_true(all(is.na(failed$singleSpecies.ensembleEvaluationScore[,,1])))
  expect_true(all(is.finite(failed$singleSpecies.calibrationSites.ensemblePredictions[,seq_len(sum(f$folds[,2])),2])))
  expect_false(dir.exists('failed'))
})


test_that('GBM receives actual historical weights and CV configuration',{
  f<-ccv.sdm.fixture();original<-gbm::gbm;calls<-list()
  local_mocked_bindings(gbm=function(formula,data,weights,...){
    w<-eval(substitute(weights),data,parent.frame())
    calls[[length(calls)+1L]]<<-list(data=data,weights=w,args=list(...))
    do.call(original,c(list(formula=formula,data=data,weights=w),list(...)))
  },.package='gbm')
  set.seed(73)
  out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds,'AUC',0,algorithm='GBM')
  # Direct arithmetic uses full-species prevalence before calibration subset.
  w<-ifelse(f$y$z==1,round(sum(f$y$z==0)/sum(f$y$z==1)),1)
  expect_true(any(w>1));expect_length(calls,2)
  for(j in 1:2){
    expect_identical(calls[[j]]$weights,w[f$folds[,j]])
    expect_equal(unname(as.matrix(calls[[j]]$data[paste0('x',1:5)])),unname(as.matrix(f$x[f$folds[,j],])))
    expect_identical(calls[[j]]$data$response,f$y$z[f$folds[,j]])
    expect_identical(calls[[j]]$args,list(distribution='bernoulli',n.trees=2500,
      interaction.depth=7,n.minobsinnode=5,shrinkage=.001,bag.fraction=.5,
      train.fraction=1,cv.folds=3,class.stratify.cv=NULL,keep.data=FALSE,verbose=FALSE,n.cores=1))
    expect_equal(out$fits[[j]]$n.trees_optim,which.min(out$fits[[j]]$cv.error))
  }
})

test_that('invalid GBM fits and CV curves remain unavailable',{
  f<-ccv.sdm.fixture();fold<-f$folds[,1,drop=FALSE]
  set.seed(42)
  good<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM')$fits[[1]]
  member<-NULL
  local_mocked_bindings(gbm=function(...)member,.package='gbm')
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM'),'did not return a fitted model')
  expect_true(all(is.na(out$predictions)))
  for(curve in list(NULL,rep(NA_real_,2500),rep(Inf,2500),1:20)){
    member<-good;member$cv.error<-curve
    expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM'),'finite CV loss curve')
    expect_true(all(is.na(out$predictions)));expect_true(all(is.na(out$weights)))
  }
})

test_that('GBM never substitutes a tree count when CV selection is invalid',{
  f<-ccv.sdm.fixture();fold<-f$folds[,1,drop=FALSE]
  set.seed(42)
  good<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM')$fits[[1]]
  bad<-NULL
  local_mocked_bindings(gbm=function(...)good,gbm.perf=function(...)bad,.package='gbm')
  for(value in list(NULL,NA_real_,Inf,0,2501,1e20,1.5,c(1,2))){
    bad<-value
    expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM'),'valid optimal tree count')
    expect_true(all(is.na(out$predictions)));expect_true(all(is.na(out$validation)))
  }
})

test_that('GBM validates training data and insufficient CV data explicitly',{
  f<-ccv.sdm.fixture();fold<-f$folds[,1,drop=FALSE]
  expect_error(ecospat:::.ecospat.ccv.sdm(f$y$z[-1],f$x,fold,'AUC',0,algorithm='GBM'),'aligned')
  bad<-fold;bad[1]<-NA
  expect_error(ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,bad,'AUC',0,algorithm='GBM'),'logical calibration')
  bad.y<-f$y$z;bad.y[1]<-2
  expect_error(ecospat:::.ecospat.ccv.sdm(bad.y,f$x,fold,'AUC',0,algorithm='GBM'),'binary')
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm(rep(0,144),f$x,fold,'AUC',0,algorithm='GBM'),'both response classes')
  expect_true(all(is.na(out$predictions)))
  small<-fold;small[,1]<-seq_len(144)<=30
  set.seed(71);before<-.Random.seed
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,small,'AUC',0,algorithm='GBM'),'Insufficient calibration data')
  expect_identical(.Random.seed,before)
  expect_true(all(is.na(out$predictions)))
  withr::local_dir(withr::local_tempdir())
  expect_error(ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    ESM='NO',models.sdm='GBM',modeling.options.sdm=list(),modeling.id='options'),'options')
  expect_error(ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    ESM='NO',models.sdm='GBM',parallel=TRUE,modeling.id='parallel'),'sequential')
})

test_that('GBM suppresses only routine CV progress and preserves diagnostics',{
  f<-ccv.sdm.fixture();fold<-f$folds[,1,drop=FALSE]
  set.seed(13)
  output<-capture.output(expect_no_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM')))
  expect_length(output,0)
  local_mocked_bindings(gbm=function(...){
    cat('CV: 1\n\n  \t\nUseful GBM diagnostic\n')
    warning('GBM scientific warning')
    stop('GBM fitting error')
  },.package='gbm')
  warnings<-character()
  output<-capture.output(out<-withCallingHandlers(
    ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM'),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}))
  expect_identical(output,'Useful GBM diagnostic')
  expect_true(any(grepl('GBM scientific warning',warnings,fixed=TRUE)))
  expect_true(any(grepl('GBM fitting error',warnings,fixed=TRUE)))
  expect_true(all(is.na(out$predictions)))
})

test_that('GBM rejects invalid probabilities and keeps failed importance missing',{
  f<-ccv.sdm.fixture();fold<-f$folds[,1,drop=FALSE]
  set.seed(42)
  good<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM')$fits[[1]]
  result<-NULL
  local_mocked_bindings(gbm=function(...)good,.package='gbm')
  local_mocked_bindings(predict=function(...)result,.package='stats')
  for(p in list(rep(-1e-9,144),rep(1+1e-9,144),rep(NA_real_,144),rep(Inf,144),rep(.4,143))){
    result<-p
    expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM'),'finite probabilities for every site')
    expect_true(all(is.na(out$predictions)))
  }
  result<-rep(.5,144)
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM'),'constant predictions')
  expect_true(all(is.na(out$predictions)))
  result<-ifelse(f$y$z==1,.9,.1);result[!fold[,1]]<-1-result[!fold[,1]]
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'TSS',0,algorithm='GBM'),'ensemble selection')
  expect_true(all(is.na(out$predictions)));expect_true(all(is.na(out$weights)))
})

test_that('corrected GBM CV keeps weights aligned with its unstratified folds',{
  f<-ccv.sdm.fixture();cal<-f$folds[,1];fold<-f$folds[,1,drop=FALSE]
  original.group<-getFromNamespace('getCVgroup','gbm');original.fit<-gbm::gbm.fit
  grouping<-NULL;entry<-NULL;members<-list()
  local_mocked_bindings(getCVgroup=function(distribution,class.stratify.cv,y,i.train,cv.folds,group){
    entry<<-.Random.seed
    g<-original.group(distribution,class.stratify.cv,y,i.train,cv.folds,group)
    grouping<<-list(args=list(class.stratify.cv=class.stratify.cv,cv.folds=cv.folds),group=g)
    g
  },gbm.fit=function(...){
    a<-list(...);members[[length(members)+1L]]<<-a;do.call(original.fit,a)
  },.package='gbm')
  set.seed(913);before<-.Random.seed
  out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM')
  expect_identical(entry,before)
  expect_false(grouping$args$class.stratify.cv)
  expect_equal(grouping$args$cv.folds,3)
  assign('.Random.seed',entry,envir=.GlobalEnv)
  expect_identical(grouping$group,sample(rep(1:3,length.out=sum(cal))))
  expect_length(members,4) # Three CV members and the final calibration fit.
  w<-ifelse(f$y$z==1,round(sum(f$y$z==0)/sum(f$y$z==1)),1)[cal]
  for(k in 1:3){
    index<-order(grouping$group==k)
    expect_identical(members[[k]]$w,w[index])
    expect_identical(unname(members[[k]]$y),f$y$z[cal][index])
    expect_identical(names(members[[k]]$y),rownames(f$x)[cal][index])
    expect_equal(unname(as.matrix(members[[k]]$x)),unname(as.matrix(f$x[cal,][index,])))
    expect_equal(members[[k]]$nTrain,sum(grouping$group!=k))
  }
  expect_identical(members[[4]]$w,w)
  expect_equal(out$fits[[1]]$n.trees_optim,which.min(out$fits[[1]]$cv.error))
})

test_that('GBM permutation failures stay missing and retain predictions and scores',{
  f<-ccv.sdm.fixture();fold<-f$folds[,1,drop=FALSE]
  set.seed(42)
  good<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',0,algorithm='GBM')
  probability<-as.numeric(predict(good$fits[[1]],setNames(f$x,paste0('x',1:5)),
    type='response',n.trees=good$fits[[1]]$n.trees_optim))
  calls<-0L;warnings<-character()
  local_mocked_bindings(gbm=function(...)good$fits[[1]],.package='gbm')
  local_mocked_bindings(predict=function(...){
    calls<<-calls+1L
    if(calls>1L)stop('deliberate permutation failure')
    probability
  },.package='stats')
  out<-withCallingHandlers(ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,fold,'AUC',1,algorithm='GBM'),
    warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
  expect_length(warnings,5)
  expect_true(all(grepl('GBM permutation importance unavailable',warnings,fixed=TRUE)))
  expect_true(all(is.na(out$importance)))
  expect_identical(out$predictions,good$predictions)
  expect_identical(out$validation,good$validation)
})

test_that('GBM requires the corrected weighted CV implementation',{
  f<-ccv.sdm.fixture()
  local_mocked_bindings(packageVersion=function(pkg)numeric_version('2.2.2'),.package='utils')
  expect_error(ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds,'AUC',0,algorithm='GBM'),
    'requires gbm >= 2.3.0',fixed=TRUE)
})
