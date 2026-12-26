# Independent full-predictor classifier; deliberately no prevalence weights.
ccv.rf.oracle <- function(y,x,cal) {
  d<-data.frame(response=factor(y,levels=0:1),x)
  fit<-randomForest::randomForest(response~.,data=d[cal,,drop=FALSE],
    ntree=500,mtry=2,nodesize=5,replace=TRUE,sampsize=sum(cal),strata=d$response[cal])
  list(fit=fit,probabilities=as.numeric(predict(fit,x,type='prob')[,'1']))
}

ccv.rf.check <- function(f,mode,id) {
  withr::local_dir(withr::local_tempdir())
  engine<-ecospat:::.ecospat.ccv.sdm; recorded<-list(); states<-list()
  local_mocked_bindings(.ecospat.ccv.sdm=function(response,...){
    key<-paste(response,collapse='');states[[key]]<<-.Random.seed
    out<-engine(response,...); recorded[[key]]<<-out;out
  },.package='ecospat')
  set.seed(152)
  r<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    minNbPredictors=2,ESM=mode,models.sdm='RF',models.esm='GLM',VarImport=0,modeling.id=id)
  final<-.Random.seed
  expect_length(r,12);expect_identical(r$output.files, character())
  expect_identical(r$DataSplitTable,f$folds)
  expect_identical(r$output.files, character())
  expect_false(dir.exists(id)) # No species/model directories.
  for(s in setdiff(names(f$y),'excluded')) {
    key<-paste(f$y[[s]],collapse=''); assign('.Random.seed',states[[key]],envir=.GlobalEnv)
    out<-recorded[[key]]
    oracles<-lapply(seq_len(ncol(f$folds)),function(j)ccv.rf.oracle(f$y[[s]],f$x,f$folds[,j]))
    for(j in seq_len(ncol(f$folds))) {
      cal<-f$folds[,j]; oracle<-oracles[[j]]
      actual<-out$fits[[j]]
      expect_identical(actual$type,'classification')
      expect_equal(actual$ntree,500);expect_equal(actual$mtry,2)
      for(field in c('ndbigtree','treemap','nodestatus','bestvar','xbestsplit','nodepred','pid'))
        expect_equal(unname(actual$forest[[field]]),unname(oracle$fit$forest[[field]]))
      expect_equal(actual$err.rate,oracle$fit$err.rate)
      expect_equal(actual$votes,oracle$fit$votes)
      expect_equal(as.numeric(predict(actual,setNames(f$x,paste0('x',seq_along(f$x))),type='prob')[,'1']),oracle$probabilities)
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
    for(j in seq_len(ncol(f$folds))) ccv.rf.oracle(f$y[[s]],f$x,f$folds[,j])
  expect_identical(.Random.seed,final)
  expect_true(all(is.na(r$singleSpecies.ensembleVariableImportance)))
  if('excluded'%in%names(f$y)) expect_true(all(is.nan(r$allSites.averagePredictions.eval[,'excluded'])))
  expect_equal(ccv.test.roundtrip(r), r)
  invisible(r)
}

for(mode in c('NO','YES')) local({
  selected<-mode
  test_that(paste('native full RF preserves CCV predictions and contracts in',selected),{
    r<-ccv.rf.check(ccv.sdm.fixture(),selected,'rf')
    expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]],if(selected=='YES') c('a','z') else c('z','a'))
  })
})

test_that('RF factors, unused levels, single species and single runs are preserved',{
  f<-ccv.sdm.fixture()
  f$x$c<-factor(rep(c('dry','wet','middle','dry','wet'),length.out=144),levels=c('wet','middle','dry','unused'))
  f$x$d<-ordered(rep(c('low','high','mid'),48),levels=c('low','mid','high'))
  f$y<-f$y['z'];f$folds<-f$folds[,2,drop=FALSE]
  r<-ccv.rf.check(f,'NO','factor')
  expect_identical(dim(r$singleSpecies.ensembleEvaluationScore),c(3L,1L,1L))
})

test_that('RF fitting receives historical unweighted bootstrap settings',{
  f<-ccv.sdm.fixture(); calls<-list()
  original<-randomForest::randomForest
  local_mocked_bindings(randomForest=function(formula,data,...){
    calls[[length(calls)+1L]]<<-list(data=data,args=list(...))
    do.call(original,c(list(formula=formula,data=data),list(...)))
  },.package='randomForest')
  set.seed(72)
  ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds,'AUC',0,algorithm='RF')
  expect_length(calls,2)
  for(j in 1:2){
    a<-calls[[j]]$args
    expect_null(a$weights);expect_null(a$classwt)
    expect_equal(a$ntree,500);expect_equal(a$mtry,2);expect_equal(a$nodesize,5)
    expect_true(a$replace);expect_equal(a$sampsize,sum(f$folds[,j]))
    expect_identical(calls[[j]]$data$response,factor(f$y$z[f$folds[,j]],levels=0:1))
    expect_identical(a$strata,calls[[j]]$data$response)
  }
})

test_that('RF permutation importance, validation scores and RNG have independent oracles',{
  f<-ccv.sdm.fixture(); set.seed(52)
  out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds,'AUC',2,algorithm='RF')
  final<-.Random.seed;set.seed(52)
  oracles<-lapply(1:2,function(j)ccv.rf.oracle(f$y$z,f$x,f$folds[,j]))
  for(j in 1:2){
    reference<-round(1000*oracles[[j]]$probabilities)
    for(v in names(f$x)){
      imp<-replicate(2,{
        shuffled<-f$x;shuffled[[v]]<-shuffled[[v]][sample.int(nrow(shuffled))]
        p<-round(1000*predict(oracles[[j]]$fit,shuffled,type='prob')[,'1'])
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

test_that('failed RF runs remain unavailable without fallback',{
  f<-ccv.sdm.fixture();original<-randomForest::randomForest;count<-0L
  local_mocked_bindings(randomForest=function(...){
    count<<-count+1L;if(count==1L)stop('deliberate RF failure')
    do.call(original,list(...))
  },.package='randomForest')
  set.seed(12)
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds,'AUC',0,algorithm='RF'),'deliberate RF failure')
  expect_true(all(is.na(out$predictions[,1])));expect_true(all(is.na(out$validation[,1])))
  expect_true(all(is.finite(out$predictions[,2])))
  expect_null(out$fits[[1]]);expect_s3_class(out$fits[[2]],'randomForest')
})

test_that('native RF SDMs coexist with native ESMs using the actual sequential RNG state',{
  data('ecospat_test_niche_inv',package='ecospat',envir=environment())
  x<-ecospat_test_niche_inv;a<-which(x$species_occ==0);p<-which(x$species_occ==1)
  x<-x[sort(c(a[round(seq(1,length(a),length.out=60))],p[round(seq(1,length(p),length.out=30))])),]
  f<-list(x=setNames(x[c('aetpet','gdd','p')],c('a','b','c')),
    y=data.frame(z=rep(0:1,45),a=rep(1:0,45),rare=x$species_occ,excluded=0,row.names=rownames(x)),
    xy=x[c('x','y')],folds=matrix(TRUE,90,2,dimnames=list(rownames(x),paste0('_allData_RUN',1:2))))
  for(v in 0:1){s<-which(x$species_occ==v);f$folds[s[seq(2,length(s),3)],1]<-FALSE;f$folds[s[seq(1,length(s),4)],2]<-FALSE}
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
      ESM='YES',models.sdm='RF',models.esm=algorithms,VarImport=0,modeling.id=id)
    final<-.Random.seed
    expect_identical(calls,'rare')
    expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]],c('a','rare','z'))
    expect_false(dir.exists(file.path(id,'z')));expect_false(dir.exists(file.path(id,'excluded')))
    for(s in c('z','a')){
      key<-paste(f$y[[s]],collapse='');assign('.Random.seed',sdm.starts[[key]],envir=.GlobalEnv)
      for(j in 1:2){
        cal<-f$folds[,j];oracle<-ccv.rf.oracle(f$y[[s]],f$x,cal)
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

test_that('public RF failures, importance and persistence preserve CCV contracts',{
  f<-ccv.sdm.fixture();f$y<-f$y['z']
  withr::local_dir(withr::local_tempdir())
  set.seed(912)
  first<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=2,
    ESM='NO',models.sdm='RF',VarImport=2,modeling.id='first')
  state<-.Random.seed
  set.seed(912)
  second<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=2,
    ESM='NO',models.sdm='RF',VarImport=2,modeling.id='second')
  expect_identical(.Random.seed,state)
  for(field in setdiff(names(first),'modeling.id')) expect_identical(first[[field]],second[[field]])
  expect_true(all(is.finite(first$singleSpecies.ensembleVariableImportance)))
  expect_false(dir.exists('first'))
  original<-randomForest::randomForest;n<-0L
  local_mocked_bindings(randomForest=function(...){n<<-n+1L;if(n==1L)stop('missing RF run');do.call(original,list(...))},.package='randomForest')
  expect_warning(failed<-ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=2,
    ESM='NO',models.sdm='RF',VarImport=0,modeling.id='failed'),'missing RF run')
  expect_true(all(is.na(failed$singleSpecies.calibrationSites.ensemblePredictions[,,1])))
  expect_true(all(is.na(failed$singleSpecies.ensembleEvaluationScore[,,1])))
  expect_true(all(is.finite(failed$singleSpecies.calibrationSites.ensemblePredictions[,seq_len(sum(f$folds[,2])),2])))
  expect_false(dir.exists('failed'))
})

test_that('RF keeps unweighted sampling and uses full-forest rather than OOB calibration predictions',{
  f<-ccv.sdm.fixture();cal<-f$folds[,1]
  set.seed(222)
  native<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds[,1,drop=FALSE],'AUC',0,algorithm='RF')
  expect_true(any(abs(native$predictions[cal,1]/1000-native$fits[[1]]$votes[,'1'])>.001))
  set.seed(222)
  y<-f$y$z;w<-ifelse(y==1,round(sum(y==0)/sum(y==1)),1)
  expect_true(any(w>1))
  weighted<-randomForest::randomForest(response~.,data=data.frame(response=factor(y),f$x)[cal,],
    ntree=500,mtry=2,nodesize=5,replace=TRUE,sampsize=sum(cal),weights=w[cal])
  expect_false(identical(unname(native$fits[[1]]$forest$xbestsplit),unname(weighted$forest$xbestsplit)))
})

test_that('RF ensemble rejection and degenerate predictions stay explicitly unavailable',{
  f<-ccv.sdm.fixture();cal<-f$folds[,1]
  local_mocked_bindings(predict=function(object,newdata,type,...){
    p<-ifelse(f$y$z==1,.9,.1);p[!cal]<-1-p[!cal]
    cbind('0'=1-p,'1'=p)
  },.package='stats')
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds[,1,drop=FALSE],'TSS',0,algorithm='RF'),'ensemble selection')
  expect_equal(out$model.validation['TSS',1],-1)
  expect_true(all(is.na(out$predictions)));expect_true(all(is.na(out$weights)))
})

test_that('RF reports probability failures and unsupported execution settings',{
  f<-ccv.sdm.fixture()
  local_mocked_bindings(predict=function(...)stop('RF prediction failed'),.package='stats')
  expect_warning(out<-ecospat:::.ecospat.ccv.sdm(f$y$z,f$x,f$folds[,1,drop=FALSE],'AUC',0,algorithm='RF'),'RF prediction failed')
  expect_true(all(is.na(out$predictions)))
  withr::local_dir(withr::local_tempdir())
  expect_error(ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    ESM='NO',models.sdm='RF',modeling.options.sdm=list(),modeling.id='options'),'options')
  expect_error(ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    ESM='NO',models.sdm='RF',parallel=TRUE,modeling.id='parallel'),'sequential')
})
