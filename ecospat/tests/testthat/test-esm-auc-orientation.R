# Fixed probabilities and rank oracles, independent of the production AUC result.
auc_oriented <- function(y,p) {
  h <- outer(p[y==1],p[y==0],function(a,b)(a>b)+.5*(a==b))
  c(AUC=mean(h),SE=sqrt(var(rowMeans(h))/nrow(h)+var(colMeans(h))/ncol(h)))
}
auc_run_fixture <- function(folder,p,algorithms="GLM") {
  m<-b1.fixture(folder,algorithms,"1");n<-8L;ids<-as.character(1:n)
  m$data<-list(response=rep(c(0,0,1,1),2),species="auc",
    predictors=data.frame(a=1:n,b=n:1,row.names=ids))
  m$pairs<-matrix(c("a","b"),2,dimnames=list(NULL,"1"))
  m$calib.lines<-cbind(fold_b=1:n<=4,fold_a=1:n>4,Full=TRUE);rownames(m$calib.lines)<-ids
  prediction<-matrix(rep(c(.1,.2,.8,.9),6),8,3,dimnames=list(ids,colnames(m$calib.lines)))
  prediction[5:8,1]<-p
  m$predictions<-lapply(m$predictions,function(x)prediction)
  m
}

# Full six-pair example from P8.3; small-range members keep their ranks while
# the full-range member determines each algorithm's ordering.
auc_control_fixture <- function(folder) {
  m<-b1.fixture(folder,c("GLM","RF"),as.character(1:6));n<-20L;y<-rep(0:1,10)
  ids<-paste0("obs",1:n);runs<-c("fold_b","fold_a","Full")
  m$data<-list(response=y,predictors=data.frame(a=1:n,b=n:1,c=sin(1:n),d=cos(1:n),row.names=ids),species="orientation")
  m$calib.lines<-cbind(fold_b=1:n<=10,fold_a=1:n>10,Full=TRUE);rownames(m$calib.lines)<-ids
  for(key in names(m$predictions)) {
    alg<-sub("\\..*","",key);pair<-sub("^[^.]+\\.","",key)
    dominant<-(alg=="GLM"&&pair=="1")||(alg=="RF"&&pair=="6")
    mat<-matrix(NA_real_,n,3,dimnames=list(ids,runs))
    for(j in 1:3) for(block in list(1:10,11:20)) {
      ranks<-if(alg=="GLM"&&dominant&&j==1)c(1,2,3,4,8) else if(alg=="GLM"&&dominant)6:10 else if(alg=="RF"&&!dominant)c(4,5,6,8,9) else c(2,4,6,8,10)
      v<-numeric(10);v[y[block]==1]<-sort(ranks)/11;v[y[block]==0]<-setdiff(1:10,ranks)/11
      mat[block,j]<-v*if(dominant)1 else .011
    }
    m$predictions[[key]]<-mat
  }
  m
}

test_that("ensemble-run and Full AUC preserve direction, ties, SE and other metrics", {
  withr::local_preserve_seed()
  folder<-tempfile("auc-direction-");dir.create(folder);on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  examples<-list(perfect=c(.1,.2,.8,.9),reversed=c(.9,.8,.2,.1),constant=rep(.5,4),
    below=c(.5,.9,.2,.7),above=c(.1,.5,.3,.9),ties=c(.5,.8,.5,.2))
  known<-c(1,0,.5,.25,.75,.125);y<-c(0,0,1,1)
  set.seed(8401);seed<-.Random.seed
  for(i in seq_along(examples)) {
    p<-examples[[i]];oracle<-auc_oriented(y,p)
    expect_equal(unname(oracle["AUC"]),known[i],tolerance=1e-14)
    m<-auc_run_fixture(folder,p,c("GLM","GAM","RF","GBM"))
    warnings<-capture_warnings(e<-ecospat.ESM.EnsembleModeling(m,threshold=0,pooled.evaluation=FALSE))
    row<-subset(e$ESM.evaluations,RUN=="RUN1" & technique=="GLM")
    expect_equal(row$AUC,round(known[i],3))
    expect_equal(row$SomersD,round(2*known[i]-1,3))
    expect_equal(row$AUC.sd,round(unname(oracle["SE"]),3))
    full<-list(ESM.fit=data.frame(resp.var=y,Full_GLM_ESM=p*1000))
    warnings<-capture_warnings(th<-ecospat.ESM.threshold(full))
    expect_equal(th$AUC,known[i],tolerance=1e-14)
    expect_equal(th$SomersD,2*known[i]-1,tolerance=1e-14)
    expect_equal(th$AUC.sd,unname(oracle["SE"]),tolerance=1e-14)
    data<-data.frame(id=1:4,resp=y,p=p)
    cutoff<-as.numeric(PresenceAbsence::optimal.thresholds(data,opt.methods="MaxSens+Spec")[-1])
    reference<-PresenceAbsence::presence.absence.accuracy(data,threshold=cutoff)
    cols<-c("sensitivity","specificity","Kappa","sensitivity.sd","specificity.sd","Kappa.sd","AUC.sd")
    expect_equal(th[cols],reference[cols],ignore_attr=TRUE)
    expect_equal(th$TSS.th,cutoff)
    expect_equal(th$TSS,reference$sensitivity+reference$specificity-1)
    expect_identical(.Random.seed,seed)
    # Constant inputs must not acquire a new zero-variance correlation warning.
    if(i==3L) expect_false(any(grepl("standard deviation is zero",warnings)))
  }
})

test_that("invalid Full inputs retain NA and existing warning behavior", {
  for(case in list(list(y=c(1,1,1,1),p=c(.1,.2,.8,.9)),
                  list(y=c(0,0,1,1),p=c(NA,.2,.8,.9)),
                  list(y=c(0,0,1,NA),p=c(.1,.2,.8,.9)))) {
    warnings<-capture_warnings(x<-ecospat.ESM.threshold(list(ESM.fit=data.frame(resp.var=case$y,Full_GLM_ESM=1000*case$p))))
    expect_true(any(grepl("undefined accuracy scores",warnings)))
    expect_true(all(is.na(x[c("AUC","SomersD","AUC.sd")])))
  }
})

test_that("corrected algorithm weights, EF predictions and contributions match fixed arithmetic", {
  folder<-tempfile("auc-impact-");dir.create(folder);on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  m<-auc_control_fixture(folder)
  warnings<-capture_warnings(e<-ecospat.ESM.EnsembleModeling(m))
  expect_equal(as.numeric(e$weights.EF[,2]),c(.56,.6),tolerance=1e-12)
  expect_equal(unname(e$weights),c(.56,rep(.6,5),rep(.68,5),.6),tolerance=1e-12)
  expected.contribution<-data.frame(GLM=c(rep((.56+1.2)/1.8,2),rep(1.8/(.56+1.2),2)),
    RF=c(rep(2.04/(1.36+.6),2),rep((1.36+.6)/2.04,2)),row.names=letters[1:4])
  expected.contribution$EF<-(.56*expected.contribution$GLM+.6*expected.contribution$RF)/1.16
  expect_equal(ecospat.ESM.VarContrib(m,e),expected.contribution,tolerance=1e-12)
  for(j in 1:2) {
    means<-lapply(c("GLM","RF"),function(a){w<-if(a=="GLM")c(.56,rep(.6,5)) else c(rep(.68,5),.6)
      p<-sapply(m$predictions[paste(a,1:6,sep=".")],function(x)round(x[,j]*1000))
      as.vector(p%*%w/sum(w))})
    expected<-round((.56*means[[1]]+.6*means[[2]])/1.16)
    expect_equal(e$ESM.fit[[paste0("RUN",j,"_EF_ESM")]],expected)
  }
  expect_equal(e$pooled.evaluation$result,ecospat.ESM.EnsembleEvaluation(m,e))
  saved<-new.env();load(list.files(folder,full.names=TRUE),saved)
  expect_identical(saved$output,e)
})

auc_eligibility_probabilities <- 
list(structure(c(0.204, 0.209, 0.948, 0.258, 0.133, 0.64, 0.122, 
0.883, 0.675, 0.441, 0.89, 0.281, 0.752, 0.926, 0.864, 0.883, 
0.782, 0.724, 0.055, 0.798, 0.583, 0.11, 0.351, 0.766, 0.814, 
0.552, 0.118, 0.71, 0.78, 0.641, 0.441, 0.1, 0.468, 0.626, 0.832, 
0.087, 0.123, 0.158, 0.595, 0.446, 0.868, 0.415, 0.475, 0.134, 
0.366, 0.152, 0.512, 0.167), dim = c(16L, 3L), dimnames = list(
    c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", 
    "12", "13", "14", "15", "16"), c("fold_b", "fold_a", "Full"
    ))), structure(c(0.685, 0.653, 0.141, 0.208, 0.223, 0.566, 
0.177, 0.765, 0.645, 0.57, 0.656, 0.689, 0.774, 0.829, 0.343, 
0.867, 0.883, 0.864, 0.812, 0.774, 0.411, 0.578, 0.374, 0.108, 
0.836, 0.399, 0.492, 0.632, 0.941, 0.347, 0.516, 0.638, 0.26, 
0.424, 0.493, 0.339, 0.663, 0.069, 0.202, 0.778, 0.186, 0.117, 
0.141, 0.179, 0.922, 0.456, 0.533, 0.304), dim = c(16L, 3L), dimnames = list(
    c("1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", 
    "12", "13", "14", "15", "16"), c("fold_b", "fold_a", "Full"
    ))))

auc_eligibility_fixture <- function(folder) {
  m<-b1.fixture(folder,c("GLM","RF"),c("1","6"));n<-16L;y<-rep(0:1,8)
  m$data<-list(response=y,predictors=data.frame(a=1:n,b=n:1,c=sin(1:n),d=cos(1:n)),species="eligibility")
  m$calib.lines<-cbind(fold_b=1:n<=8,fold_a=1:n>8,Full=TRUE)
  for(k in 1:2)m$predictions[[paste0("GLM.",c("1","6")[k])]]<-auc_eligibility_probabilities[[k]]
  perfect<-matrix(rep(.1+.8*y,3),n,3,dimnames=dimnames(auc_eligibility_probabilities[[1]]))
  for(key in c("RF.1","RF.6"))m$predictions[[key]]<-perfect
  m
}

test_that("directional algorithm AUC excludes the P8.3 adverse GLM from EF", {
  withr::local_preserve_seed()
  folder<-tempfile("auc-eligibility-");dir.create(folder);on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  m<-auc_eligibility_fixture(folder);set.seed(8402);seed<-.Random.seed
  warnings<-capture_warnings(e<-ecospat.ESM.EnsembleModeling(m))
  expect_true(any(grepl("Algorithm weights excluded.*GLM",warnings)))
  expect_identical(.Random.seed,seed)
  expect_equal(unname(e$weights),c(.563,.594,1,1),tolerance=1e-12)
  # Independent pre-rounding algorithm AUCs .5 and .4375 average to .46875.
  # Historical folding instead gave .5 and .5625, mean .53125: eligible at .5.
  expect_equal(e$weights.EF[,2],c(0,1))
  expect_equal(subset(e$ESM.evaluations,technique=="GLM")$AUC,c(.5,.438))
  expect_equal(subset(e$ESM.evaluations,technique=="GLM")$SomersD,c(0,-.125))
  for(j in 1:2)expect_equal(e$ESM.fit[[paste0("RUN",j,"_EF_ESM")]],100+800*m$data$response)
  explicit.warnings<-capture_warnings(explicit<-ecospat.ESM.EnsembleEvaluation(m,e))
  expect_identical(e$pooled.evaluation$result,explicit)
  expect_true(all(explicit.warnings %in% warnings))
})

test_that("CCV ALL and hybrid ESM inherit oriented EF scores without routing or pooling changes", {
  withr::local_dir(withr::local_tempdir());withr::local_preserve_seed()
  m<-auc_control_fixture(getwd());calls<-character()
  local_mocked_bindings(ecospat.ESM.Modeling=function(data,...) {
    calls<<-c(calls,data$species);z<-m;z$data$species<-data$species;z
  },.ecospat.ccv.sdm=function(...)stop("unexpected SDM route"),
  .ecospat.ccv.sdm.ensemble=function(...)stop("unexpected SDM route"),
  ecospat.ESM.EnsembleEvaluation=function(...)stop("CCV must not pool"),.package="ecospat")
  set.seed(8404);seed<-.Random.seed
  for(route in c("ALL","YES")) {
    warnings<-capture_warnings(x<-ecospat.CCV.modeling(data.frame(species=m$data$response),
      m$data$predictors,data.frame(x=1:20,y=1:20),DataSplitTable=m$calib.lines[,1:2],
      minNbPredictors=2,ESM=route,models.sdm="GLM",models.esm=c("GLM","RF"),
      VarImport=0,modeling.id=paste0("oriented-",route)))
    expect_equal(unname(x$singleSpecies.ensembleEvaluationScore["AUC",1,]),c(.4,.76))
    expect_equal(unname(x$singleSpecies.ensembleEvaluationScore["TSS",1,]),c(0,.4))
    expect_identical(x$DataSplitTable,m$calib.lines[,1:2])
    expect_identical(dimnames(x$singleSpecies.ensembleEvaluationScore)[[2]],"species")
    expect_identical(.Random.seed,seed)
  }
  expect_identical(calls,c("species","species"))
})
