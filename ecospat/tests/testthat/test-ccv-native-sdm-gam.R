ccv.gam.fixture <- function() {
  i <- seq_len(160)
  x <- data.frame(a = sin(i * 1.7), b = cos(i * .37), c = (i %% 37) / 37)
  y <- withr::with_seed(735, data.frame(z = rbinom(160, 1, plogis(-.4 + 1.8 * x$a^2 - 2*x$b)),
    a = rbinom(160, 1, plogis(.1 - x$a + 2*sin(5*x$c))), excluded = 0))
  rownames(x) <- rownames(y) <- paste0('site', i)
  folds <- cbind(i %% 3 != 0, i %% 4 != 1)
  dimnames(folds) <- list(rownames(x), paste0('_allData_RUN', 1:2))
  list(x = x, y = y, folds = folds, xy = data.frame(x = i, y = i))
}

ccv.gam.oracle <- function(y, x, cal) {
  w <- rep(1, length(y))
  if(sum(y == 1) < sum(y == 0)) w[y == 1] <- round(sum(y == 0)/sum(y == 1)) else
    w[y == 0] <- round(sum(y == 1)/sum(y == 0))
  formula <- as.formula(if(is.factor(x$c)) 'response ~ s(a) + s(b) + c' else
    'response ~ s(a) + s(b) + s(c)', env = asNamespace('mgcv'))
  fit <- do.call(mgcv::gam, list(formula = formula, data = data.frame(response = y, x)[cal, ],
    family = binomial('logit'), weights = w[cal], method = 'GCV.Cp', optimizer = c('outer','newton'),
    control = mgcv::gam.control(epsilon = 1e-6, maxit = 100, trace = FALSE)))
  list(fit = fit, predictions = as.numeric(round(1000 * predict(fit, x, type = 'response'))))
}

ccv.gam.check <- function(f, mode, id) {
  engine <- ecospat:::.ecospat.ccv.sdm
  captured <- list()
  local_mocked_bindings(.ecospat.ccv.sdm = function(response, ...) {
    result <- engine(response, ...)
    captured[[paste(response, collapse = "")]] <<- result
    result
  }, .package = 'ecospat')
  set.seed(81); before <- .Random.seed
  r <- ecospat:::ecospat.CCV.modeling(f$y, f$x, f$xy, DataSplitTable = f$folds,
    minNbPredictors = 2, ESM = mode, models.sdm = 'GAM', models.esm = 'GLM', VarImport = 0, modeling.id = id)
  expect_identical(.Random.seed, before)
  expect_length(r, 12)
  expect_identical(r$output.files, character())
  expect_identical(r$DataSplitTable, f$folds)
  expect_identical(r$output.files, character())
  expect_false(any(grepl('gam|native', list.files(id, recursive = TRUE), ignore.case = TRUE)))
  for(s in setdiff(names(f$y), 'excluded')) for(j in seq_len(ncol(f$folds))) {
    cal <- f$folds[, j]; p <- ccv.gam.oracle(f$y[[s]], f$x, cal)$predictions
    expect_equal(r$singleSpecies.ensembleEvaluationScore[, s, j], captured[[paste(f$y[[s]], collapse = '')]]$validation[, j])
    expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions[s, seq_len(sum(cal)), j]), unname(p[cal]))
    expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[s, seq_len(sum(!cal)), j]), unname(p[!cal]))
  }
  expect_true(all(is.na(r$singleSpecies.ensembleVariableImportance)))
  expect_equal(ccv.test.roundtrip(r), r)
  r
}

for(mode in c('NO', 'YES')) local({
  selected <- mode
  test_that(paste('full native GAM preserves CCV partitions and outputs in', selected), {
    withr::local_dir(withr::local_tempdir())
    r <- ccv.gam.check(ccv.gam.fixture(), selected, 'numeric')
    expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]], if(selected == 'YES') c('a','z') else c('z','a'))
  })
})

test_that('full GAM numeric smooths and factor main effects match independent mgcv fits', {
  f <- ccv.gam.fixture()
  f$x$c <- factor(rep(c('dry', 'wet', 'middle', 'dry', 'wet'), length.out = 160))
  r <- ecospat:::.ecospat.ccv.sdm(f$y$z, f$x, f$folds, 'AUC', 0, algorithm = 'GAM')
  for(j in 1:2) {
    oracle <- ccv.gam.oracle(f$y$z, f$x, f$folds[, j])
    expect_equal(unname(r$predictions[, j]), unname(oracle$predictions))
    expect_equal(unname(coef(r$fits[[j]])), unname(coef(oracle$fit)))
    expect_equal(unname(r$fits[[j]]$sp), unname(oracle$fit$sp))
    expect_equal(r$fits[[j]]$prior.weights, oracle$fit$prior.weights)
    expect_length(r$fits[[j]]$smooth, 2)
    expect_true(all(vapply(r$fits[[j]]$smooth, function(s) s$bs.dim == 10, logical(1))))
    expect_identical(r$fits[[j]]$method, 'UBRE')
  }
  f$y <- f$y['z']; f$folds <- f$folds[, 2, drop = FALSE]
  withr::local_dir(withr::local_tempdir())
  one <- ccv.gam.check(f, 'NO', 'single')
  expect_identical(dim(one$singleSpecies.ensembleEvaluationScore), c(3L,1L,1L))
})

test_that('GAM scores, weight-one ensembles and importance use independent arithmetic', {
  f <- ccv.gam.fixture()
  set.seed(71)
  r <- ecospat:::.ecospat.ccv.sdm(f$y$z, f$x, f$folds, 'AUC', 2, algorithm = 'GAM')
  state <- .Random.seed
  set.seed(71)
  for(j in 1:2) {
    oracle <- ccv.gam.oracle(f$y$z, f$x, f$folds[, j])
    expect_equal(unname(r$weights[j]), 1)
    for(v in names(f$x)) {
      importance <- replicate(2, {
        shuffled <- f$x; shuffled[[v]] <- shuffled[[v]][sample.int(nrow(shuffled))]
        p <- round(1000 * predict(oracle$fit, shuffled, type = 'response'))
        1 - max(round(cor(oracle$predictions, p), 6), 0)
      })
      expect_equal(r$importance[v, j], round(mean(importance), 2))
    }
    for(calibration in c(TRUE, FALSE)) {
      idx <- if(calibration) f$folds[, j] else !f$folds[, j]
      yy <- f$y$z[idx]; pp <- oracle$predictions[idx]
      auc <- mean(outer(pp[yy == 1], pp[yy == 0], '>')) + .5*mean(outer(pp[yy == 1],pp[yy == 0],'=='))
      expected <- numeric(2)
      for(k in 1:2) {
        p <- pp > r$thresholds[k, j]
        tp <- sum(p & yy == 1); tn <- sum(!p & yy == 0); fp <- sum(p & yy == 0); fn <- sum(!p & yy == 1)
        n <- length(yy); chance <- ((tp+fp)*(tp+fn)+(tn+fn)*(tn+fp))/n^2
        expected[k] <- if(k == 1) ((tp+tn)/n-chance)/(1-chance) else tp/(tp+fn)+tn/(tn+fp)-1
      }
      # Validation must use calibration cutoffs. Calibration stores grid maxima;
      # a median cutoff can differ at ties, so check validation here.
      if(!calibration) expect_equal(unname(r$validation[, j]), round(c(expected,auc),3))
      if(calibration) expect_equal(r$calibration['AUC',j], round(auc,3))
    }
  }
  expect_identical(.Random.seed, state)
})

test_that('GAM failures stay missing without fallback or lost run identities', {
  f <- ccv.gam.fixture()
  good <- ecospat:::.ecospat.ccv.sdm(f$y$z, f$x, f$folds, 'AUC', 0, algorithm = 'GAM')
  calls <- 0L
  local_mocked_bindings(gam = function(...) {
    calls <<- calls + 1L
    if(calls == 1L) stop('deliberate GAM failure')
    good$fits[[2]]
  }, .package = 'mgcv')
  expect_warning(r <- ecospat:::.ecospat.ccv.sdm(f$y$z, f$x, f$folds, 'AUC', 0, algorithm = 'GAM'), 'deliberate GAM failure')
  expect_true(all(is.na(r$predictions[,1])))
  expect_equal(r$predictions[,2], good$predictions[,2])
  expect_true(all(is.na(r$validation[,1])))
})

test_that('small samples and explicit GAM nonconvergence are reported', {
  f <- ccv.gam.fixture()
  x <- f$x; x$a <- rep(0:1,80)
  expect_warning(r <- ecospat:::.ecospat.ccv.sdm(f$y$z, x, f$folds[,1,drop=FALSE], 'AUC',0,algorithm='GAM'), 'unavailable')
  expect_true(all(is.na(r$predictions)))
  good <- ecospat:::.ecospat.ccv.sdm(f$y$z, f$x, f$folds, 'AUC',0,algorithm='GAM')$fits[[1]]
  good$converged <- FALSE
  local_mocked_bindings(gam = function(...) good, .package='mgcv')
  expect_warning(r <- ecospat:::.ecospat.ccv.sdm(f$y$z, f$x, f$folds[,1,drop=FALSE], 'AUC',0,algorithm='GAM'), 'did not converge')
  expect_true(all(is.na(r$predictions)))
  good$converged <- TRUE; good$coefficients[] <- 0
  expect_warning(r <- ecospat:::.ecospat.ccv.sdm(f$y$z, f$x, f$folds[,1,drop=FALSE], 'AUC',0,algorithm='GAM'), 'constant predictions')
  expect_true(all(is.na(r$predictions)))
})

test_that('native GAM SDMs coexist with native ESM without altering ESM random state', {
  data('ecospat_test_niche_inv', package='ecospat', envir=environment())
  x <- ecospat_test_niche_inv
  a <- which(x$species_occ == 0); p <- which(x$species_occ == 1)
  x <- x[sort(c(a[round(seq(1,length(a),length.out=60))],p[round(seq(1,length(p),length.out=30))])),]
  f <- list(x=setNames(x[c('aetpet','gdd','p')],c('a','b','c')),
    y=data.frame(z=rep(0:1,45),a=rep(1:0,45),rare=x$species_occ,excluded=0,row.names=rownames(x)),
    xy=x[c('x','y')], folds=matrix(TRUE,90,2,dimnames=list(rownames(x),paste0('_allData_RUN',1:2))))
  for(v in 0:1){s<-which(x$species_occ==v);f$folds[s[seq(2,length(s),3)],1]<-FALSE;f$folds[s[seq(1,length(s),4)],2]<-FALSE}
  engine <- ecospat.ESM.Modeling
  start <- NULL; species <- character()
  local_mocked_bindings(ecospat.ESM.Modeling=function(data,...){
    start <<- .Random.seed; species <<- c(species,data$species); engine(data,...)
  },.package='ecospat')
  withr::local_dir(withr::local_tempdir())
  set.seed(124); initial <- .Random.seed
  r <- ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,minNbPredictors=7,
    ESM='YES',models.sdm='GAM',models.esm='GLM',VarImport=0,modeling.id='mixed')
  final <- .Random.seed
  expect_identical(start,initial)
  expect_identical(species,'rare')
  expect_identical(dimnames(r$singleSpecies.ensembleEvaluationScore)[[2]],c('a','rare','z'))
  assign('.Random.seed',start,envir=.GlobalEnv)
  direct <- engine(list(response=as.numeric(f$y$rare),predictors=f$x,species='rare'),
    DataSplitTable=f$folds,models='GLM',weighting.score='AUC',Prevalence=NULL,modeling.id='ccv',outdir='direct')
  ef <- ecospat.ESM.EnsembleModeling(direct,models='GLM',weighting.score='AUC', pooled.evaluation = FALSE)
  expect_identical(.Random.seed,final)
  for(j in 1:2){
    cal<-f$folds[,j]; p<-ef$ESM.fit[[paste0('RUN',j,'_GLM_ESM')]]
    expect_equal(unname(r$singleSpecies.calibrationSites.ensemblePredictions['rare',seq_len(sum(cal)),j]),unname(p[cal]))
    expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions['rare',seq_len(sum(!cal)),j]),unname(p[!cal]))
    score<-ef$ESM.evaluations[ef$ESM.evaluations$RUN==paste0('RUN',j),c('Kappa','TSS','AUC')]
    expect_equal(unname(r$singleSpecies.ensembleEvaluationScore[,'rare',j]),as.numeric(score[1,]))
    for(s in c('z','a')){
      oracle<-ccv.gam.oracle(f$y[[s]],f$x,cal)
      expect_equal(unname(r$singleSpecies.evaluationSites.ensemblePredictions[s,seq_len(sum(!cal)),j]),oracle$predictions[!cal])
    }
  }
  expect_false(dir.exists('mixed/z'))
  expect_false(dir.exists('mixed/excluded'))
})

test_that('small calibration samples and unsupported GAM options are explicit', {
  f <- ccv.gam.fixture()
  withr::local_dir(withr::local_tempdir())
  expect_error(ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    ESM='NO',models.sdm='GAM',modeling.options.sdm=list(),modeling.id='options'),'options')
  expect_error(ecospat:::ecospat.CCV.modeling(f$y,f$x,f$xy,DataSplitTable=f$folds,
    ESM='NO',models.sdm='GAM',parallel=TRUE,modeling.id='parallel'),'sequential')
  expect_warning(r <- ecospat:::.ecospat.ccv.sdm(f$y$z[1:12],f$x[1:12,],f$folds[1:12,1,drop=FALSE],
    'AUC',0,algorithm='GAM'),'unavailable')
  expect_true(all(is.na(r$predictions)))
})

# Historical biomod2 4.2-6-2 / mgcv 1.9-4 reference. Only numerical
# arrays are recorded; no fitted GAM objects are persisted.
test_that('historical GAM formula artifact is distinguished from genuine smooths', {
  data('ecospat_test_niche_inv', package='ecospat',envir=environment())
  x<-ecospat_test_niche_inv; a<-which(x$species_occ==0);p<-which(x$species_occ==1)
  x<-x[sort(c(a[round(seq(1,length(a),length.out=60))],p[round(seq(1,length(p),length.out=30))])),]
  folds<-matrix(TRUE,90,2)
  for(v in 0:1){s<-which(x$species_occ==v);folds[s[seq(2,length(s),3)],1]<-FALSE;folds[s[seq(1,length(s),4)],2]<-FALSE}
  raw.historical <- structure(c(361, 312, 263, 236, 504, 142, 85, 882, 63, 56, 49,
44, 36, 428, 52, 44, 677, 33, 472, 35, 35, 830, 35, 737, 35,
48, 54, 34, 33, 37, 438, 46, 39, 37, 833, 44, 187, 762, 50, 46,
39, 864, 806, 55, 822, 661, 85, 46, 934, 53, 78, 936, 888, 59,
77, 51, 68, 957, 948, 64, 82, 126, 81, 952, 174, 94, 887, 558,
842, 599, 517, 928, 921, 595, 410, 938, 901, 574, 922, 187, 590,
941, 655, 467, 879, 733, 927, 961, 946, 924, 539, 409, 295, 233,
452, 140, 69, 825, 63, 56, 46, 39, 34, 447, 55, 47, 779, 29,
394, 36, 30, 725, 36, 671, 29, 72, 68, 32, 34, 34, 392, 45, 38,
35, 829, 41, 216, 815, 49, 48, 39, 786, 849, 53, 794, 749, 97,
42, 901, 50, 91, 880, 918, 57, 84, 53, 68, 919, 963, 66, 86,
151, 87, 927, 171, 88, 820, 665, 768, 636, 479, 916, 922, 528,
392, 925, 916, 467, 919, 184, 476, 914, 664, 421, 799, 649, 897,
922, 921, 918), dim = c(90L, 2L))
  corrected.formula.reference <- structure(c(24, 12, 7, 6, 76, 4, 1, 946, 1, 1, 2, 1, 1, 206,
2, 3, 724, 1, 403, 4, 3, 916, 8, 793, 3, 14, 73, 5, 6, 12, 588,
40, 17, 11, 958, 33, 258, 943, 60, 39, 17, 967, 964, 89, 951,
876, 120, 41, 975, 78, 83, 974, 987, 116, 146, 66, 156, 957,
993, 136, 174, 217, 156, 984, 284, 212, 938, 601, 912, 748, 662,
863, 983, 782, 374, 529, 986, 785, 968, 238, 795, 945, 489, 430,
916, 598, 898, 957, 731, 175, 1000, 0, 0, 0, 775, 0, 0, 0, 0,
0, 0, 0, 0, 0, 0, 0, 1000, 0, 0, 0, 0, 0, 0, 1000, 0, 0, 0, 0,
0, 0, 0, 0, 0, 0, 1000, 0, 0, 1000, 0, 0, 0, 1000, 1000, 0, 1000,
1000, 0, 0, 1000, 0, 0, 1000, 1000, 0, 0, 0, 0, 1, 1000, 0, 0,
0, 0, 1000, 0, 1000, 1000, 1, 1000, 1000, 0, 1000, 1000, 1000,
0, 1, 1000, 1000, 1000, 0, 1000, 1000, 1000, 0, 1000, 0, 1000,
0, 999, 0), dim = c(90L, 2L))
  native<-ecospat:::.ecospat.ccv.sdm(x$species_occ,x[c('aetpet','gdd','p')],folds,'AUC',0,algorithm='GAM')
  expect_equal(unname(native$predictions),corrected.formula.reference)
  expect_equal(unname(native$calibration),matrix(c(.846,.825,.961,1,1,1),3))
  expect_equal(unname(native$validation),matrix(c(.791,.850,.910,.534,.550,.800),3))
  expect_equal(unname(native$thresholds),matrix(c(692,692,696.5,500,500,500),3))
  expect_gt(mean(abs(native$predictions-raw.historical)),100)
  for(j in 1:2){
    linear<-do.call(mgcv::gam,list(formula=species_occ~aetpet+gdd+p,data=x[folds[,j],],family=binomial(),weights=ifelse(x$species_occ[folds[,j]]==1,2,1),method='GCV.Cp',control=mgcv::gam.control(epsilon=1e-6,maxit=100)))
    expect_length(linear$smooth,0)
    expect_equal(as.numeric(round(1000*predict(linear,x,type='response'))),raw.historical[,j])
    expect_length(native$fits[[j]]$smooth,3)
    expect_length(native$fits[[j]]$sp,3)
  }
})
