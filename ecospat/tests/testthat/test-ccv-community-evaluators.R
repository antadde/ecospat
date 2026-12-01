# Compact arrays are species x subset position x run, not species x global site.
# All oracles below start with the original site observations/probabilities.
ccv.community.fixture <- function(id, species = 3L, runs = 2L, single.class = TRUE, reverse = FALSE) {
  sites <- paste0("site", c(8, 2, 7, 1, 6, 3))
  spp <- c("species.z", "species.a", "species.m")[seq_len(species)]
  y <- matrix(c(1,0,1,1,0,0, 0,1,1,0,1,0, 1,1,0,0,0,1), 6, 3)
  y <- y[, seq_len(species), drop = FALSE]
  if (species == 1L && single.class) y[,] <- 1 # Open empty-presence composition case avoided.
  dimnames(y) <- list(sites, spp)
  folds <- cbind(c(TRUE,FALSE,TRUE,FALSE,TRUE,FALSE),
                 c(FALSE,TRUE,TRUE,TRUE,TRUE,TRUE))[, seq_len(runs), drop = FALSE]
  if (reverse) folds <- !folds
  dimnames(folds) <- list(sites, paste0("fold", seq_len(runs)))
  p <- array(NA_real_, c(6, species, runs), list(sites, spp, as.character(seq_len(runs))))
  for (r in seq_len(runs)) for (s in seq_len(species)) for (i in 1:6)
    p[i,s,r] <- (1 + (i + 2*s + r) %% 7) / 8
  compact <- observed <- list()
  for (type in c("calibration", "evaluation")) {
    mask <- if (type == "calibration") folds else !folds
    z <- array(NA_real_, c(species, max(colSums(mask)), runs),
      list(spp, paste0(if (type == "calibration") "c_" else "e_",
                       seq_len(max(colSums(mask)))), as.character(seq_len(runs))))
    compact[[type]] <- observed[[type]] <- z
    for (r in seq_len(runs)) for (j in seq_len(sum(mask[,r]))) {
      i <- which(mask[,r])[j]
      observed[[type]][,j,r] <- y[i,]
      compact[[type]][,j,r] <- 1000 * p[i,,r]
    }
  }
  record <- list(modeling.id = id, output.files = character(),
    speciesData.calibration = observed$calibration,
    speciesData.evaluation = observed$evaluation, speciesData.full = as.data.frame(y),
    DataSplitTable = folds, singleSpecies.ensembleEvaluationScore = array(0, c(3,species,runs)),
    singleSpecies.ensembleVariableImportance = array(0, c(2,species,runs)),
    singleSpecies.calibrationSites.ensemblePredictions = compact$calibration,
    singleSpecies.evaluationSites.ensemblePredictions = compact$evaluation,
    allSites.averagePredictions.cali = y * NA_real_,
    allSites.averagePredictions.eval = y * NA_real_)
  list(record = record, y = y, p = p)
}

# Binary evaluation uses memory for threshold transfers without automatic archives.
ccv.community.binary <- function(record, thresholds = "FIXED", metrics, MEM = NULL) {
  ecospat:::ecospat.CCV.communityEvaluation.bin(record,
    thresholds = thresholds, community.metrics = metrics, MEM = MEM)
}

test_that("binary community evaluation preserves singleton axes and site/run identities", {
  folder <- tempfile("ccv community bin-"); dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE), add = TRUE)
  for (ns in c(1L,3L)) for (nr in 1:2) for (nm in c(1L,4L)) {
    f <- ccv.community.fixture(file.path(folder, paste(ns,nr,nm,sep="-")), ns, nr)
    metrics <- c("SR.deviation","community.accuracy","Sorensen","Jaccard")[seq_len(nm)]
    result <- ccv.community.binary(f$record, metrics = metrics)
    expect_named(result, c("DataSplitTable", "CommunityEvaluationMetrics.CalibrationSites",
                          "CommunityEvaluationMetrics.EvaluationSites", "PA.allSites"))
    expect_identical(result$DataSplitTable, f$record$DataSplitTable)
    expect_identical(dim(result$PA.allSites), c(ns,6L,1L,nr))
    expect_identical(dimnames(result$PA.allSites),
      list(colnames(f$y), rownames(f$y), "FIXED", as.character(seq_len(nr))))
    expect_equal(as.vector(result$PA.allSites), as.numeric(aperm(f$p >= .5, c(2,1,3))))
    for (type in c("Calibration", "Evaluation")) {
      value <- result[[paste0("CommunityEvaluationMetrics.",type,"Sites")]]
      expect_identical(dim(value), c(6L,1L,nm,nr))
      expect_identical(dimnames(value), list(rownames(f$y), "FIXED", metrics,
                                           as.character(seq_len(nr))))
      mask <- if (type == "Calibration") f$record$DataSplitTable else !f$record$DataSplitTable
      for (r in seq_len(nr)) {
        expect_true(all(is.na(value[!mask[,r],,,r,drop=FALSE])))
        expected <- matrix(NA_real_, 6, nm)
        for (i in which(mask[,r])) {
          obs <- f$y[i,]; pred <- f$p[i,,r] >= .5
          tp <- sum(pred & obs == 1); fp <- sum(pred & obs == 0)
          fn <- sum(!pred & obs == 1)
          oracle <- c(sum(pred) - sum(obs), mean(pred == obs),
            if (2*tp+fp+fn == 0) 1 else 2*tp/(2*tp+fp+fn),
            if (tp+fp+fn == 0) 1 else tp/(tp+fp+fn))
          expected[i,] <- round(oracle[seq_len(nm)], 3)
        }
        expect_equal(as.vector(value[,,,r]), as.vector(expected))
        expect_equal(as.vector(result$PA.allSites[,mask[,r],"FIXED",r]),
                     as.vector(t(matrix(as.numeric(f$p[mask[,r],,r] >= .5), ncol=ns))))
      }
    }
    expect_identical(ccv.test.roundtrip(result),result)
    expect_false(dir.exists(file.path(f$record$modeling.id, "Thresholding")))
  }
})

# Exact enumeration is independent of poibin and feasible for these tiny communities.
ccv.community.mass <- function(p) {
  states <- as.matrix(expand.grid(rep(list(0:1), length(p))))
  probability <- apply(states, 1, function(z) prod(ifelse(z == 1, p, 1-p)))
  vapply(0:length(p), function(k) sum(probability[rowSums(states) == k]), numeric(1))
}

ccv.community.prob.oracle <- function(obs, p, subset.obs) {
  richness <- sum(obs); mass <- ccv.community.mass(p)
  null <- list(rep(.5,length(p)), rep(mean(rowSums(subset.obs))/ncol(subset.obs),length(p)),
               colMeans(subset.obs))
  pmf <- mass[richness+1L]
  ratios <- vapply(null, function(q) pmf/ccv.community.mass(q)[richness+1L], numeric(1))
  composition <- prod(ifelse(obs == 1, p, 1-p))
  comp.ratios <- vapply(null, function(q) composition/prod(ifelse(obs == 1,q,1-q)), numeric(1))
  deviation <- sum(p)-richness
  tail <- if (deviation >= 0) sum(mass[seq_len(richness+1L)]) else sum(mass[(richness+1L):length(mass)])
  auc <- if (all(obs == 1) || all(obs == 0)) NA_real_ else
    mean(outer(p[obs == 1],p[obs == 0],">")) + .5*mean(outer(p[obs == 1],p[obs == 0],"=="))
  best <- vapply(seq(0,1,.01), function(th) {
    z <- p >= th; tp <- sum(z & obs == 1); errors <- sum(z != obs)
    c(if (2*tp+errors == 0) 1 else round(2*tp/(2*tp+errors),3),
      if (tp+errors == 0) 1 else round(tp/(tp+errors),3))
  }, numeric(2))
  # Jaccard retains its historical expression; Sorensen follows Equation 9.
  positive.mass <- sum(p[obs == 1]); selected.mass <- sum(p[p >= min(p[obs == 1])])
  signif(c(SR.obs=richness,SR.mean=sum(p),SR.dev=deviation,SR.sd=sqrt(sum(p*(1-p))),
    SR.prob=tail,SR.imp.05=ratios[1],SR.imp.average.SR=ratios[2],SR.imp.prevalence=ratios[3],
    Community.AUC=auc,Max.Jaccard=max(best[2,]),Max.Sorensen=max(best[1,]),
    probabilistic.Jaccard=positive.mass/selected.mass,
    probabilistic.Sorensen=2*positive.mass/(sum(p[obs == 0 & p >= min(p[obs == 1])])+2*positive.mass),
    composition.imp.05=comp.ratios[1],composition.imp.average.SR=comp.ratios[2],
    composition.imp.prevalence=comp.ratios[3]),3)
}

test_that("default probabilistic evaluation agrees with independent enumeration", {
  folder <- tempfile("ccv-community-prob-"); dir.create(folder)
  on.exit(unlink(folder, recursive=TRUE), add=TRUE)
  for (ns in c(1L,3L)) for (nr in 1:2) {
    f <- ccv.community.fixture(file.path(folder,paste(ns,nr,sep="-")),ns,nr)
    expect_no_warning(result <- ecospat:::ecospat.CCV.communityEvaluation.prob(f$record))
    expect_named(result,c("DataSplitTable","CommunityEvaluationMetrics.CalibrationSites",
                         "CommunityEvaluationMetrics.EvaluationSites"))
    expect_identical(result$DataSplitTable,f$record$DataSplitTable)
    for (type in c("Calibration","Evaluation")) {
      value <- result[[paste0("CommunityEvaluationMetrics.",type,"Sites")]]
      mask <- if (type == "Calibration") f$record$DataSplitTable else !f$record$DataSplitTable
      template <- ccv.community.prob.oracle(f$y[1,],f$p[1,,1],f$y)
      expect_identical(dim(value),c(6L,16L,nr))
      expect_identical(dimnames(value),list(rownames(f$y),names(template),as.character(seq_len(nr))))
      for (r in seq_len(nr)) {
        expect_true(all(is.na(value[!mask[,r],,r,drop=FALSE])))
        for (i in which(mask[,r]))
          expect_equal(value[i,,r],ccv.community.prob.oracle(f$y[i,],f$p[i,,r],f$y[mask[,r],,drop=FALSE]))
      }
    }
    expect_identical(ccv.test.roundtrip(result),result)
    expect_false(dir.exists(f$record$modeling.id))
  }
})

test_that("all binary threshold paths retain singleton dimensions without intermediate files", {
  folder <- tempfile("ccv-community-thresholds-"); dir.create(folder)
  on.exit(unlink(folder, recursive=TRUE), add=TRUE)
  thresholds <- c("FIXED","MAX.KAPPA","MAX.ACCURACY","MAX.TSS","SENS_SPEC",
                  "MAX.ROC","OBS.PREVALENCE","AVG.PROBABILITY","MCE","PS_SDM","MEM")
  for (ns in c(1L,3L)) {
    f <- ccv.community.fixture(file.path(folder,paste0("species",ns)),ns,2L,single.class=FALSE)
    # MEM uses actual known richness here; its historical threshold policy is unchanged.
    record <- f$record
    seen <- character()
    result <- withCallingHandlers(ecospat:::ecospat.CCV.communityEvaluation.bin(record,
      thresholds=thresholds,community.metrics="SR.deviation",MEM=rowSums(f$y)),
      warning=function(w) {
        if (grepl("already exists",conditionMessage(w),fixed=TRUE)) {
          seen <<- c(seen,conditionMessage(w)); invokeRestart("muffleWarning")
        }
      })
    expect_length(seen,0L)
    expect_identical(dim(result$PA.allSites),c(ns,6L,11L,2L))
    expect_identical(dimnames(result$PA.allSites)[[3]],thresholds)
    expect_identical(dim(result$CommunityEvaluationMetrics.CalibrationSites),c(6L,11L,1L,2L))
    expect_false(dir.exists(file.path(record$modeling.id, "Thresholding")))

  }
})

# Extract actual nested helpers without executing the file-writing main program.
ccv.community.helper <- function(name, evaluator = ecospat:::ecospat.CCV.communityEvaluation.prob) {
  expressions <- as.list(body(evaluator))[-1]
  assignment <- Filter(function(e) is.call(e) && identical(e[[1]],quote(`<-`)) &&
    identical(e[[2]],as.name(name)),expressions)
  env <- new.env(parent=environment(evaluator))
  eval(assignment[[1]],env)
  env[[name]]
}

test_that("approved evaluation corrections remain distinct from preserved conventions", {
  sorensen <- ccv.community.helper("probabilisticSorensen")
  auc <- ccv.community.helper("Community.AUC")
  expect_equal(sorensen(c(1,0,1,1,0,1)),1)
  expect_true(is.na(auc(c(1,1,.1,.1))))
  expect_true(is.na(auc(c(0,0,.9,.9))))
  expect_equal(unname(auc(c(1,0,.1,.9))),0)
  expect_no_warning(empty <- sorensen(c(0,0,0,0)))
  expect_true(is.na(empty))
  composition <- ccv.community.helper("composition.prob")
  expect_true(is.na(composition(c(NA,NA,NA,NA))))
  # Historical reference only: approved native arithmetic is tested separately.
  weighted <- function(p,w) round(rowSums(sweep(p,2,w,`*`),na.rm=TRUE))
  weights <- c(a=.334,b=.334,c=.333)
  expect_equal(unname(weighted(matrix(1000,1,3,dimnames=list(NULL,names(weights))),weights)),1001)
  expect_equal(unname(weighted(matrix(c(1000,NA,NA),1,3,dimnames=list(NULL,names(weights))),weights)),334)
  expect_equal(unname(weighted(matrix(NA_real_,1,3,dimnames=list(NULL,names(weights))),weights)),0)
  count <- ccv.community.helper("create.SpRunMatrix",ecospat:::ecospat.CCV.modeling)
  y <- data.frame(sp=c(1,0,NA,1))
  fold <- matrix(c(TRUE,TRUE,FALSE,FALSE),4,1,dimnames=list(NULL,"run"))
  expect_true(is.na(count(y,fold)[1,1]))
  expect_identical(sum(y$sp[fold[,1]] == 1),1L)
  expect_identical(sum(y$sp[fold[,1]] == 0),1L)
})

test_that("default probabilistic evaluation exposes out-of-range predictions", {
  folder <- tempfile("ccv-community-invalid-"); dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  f <- ccv.community.fixture(file.path(folder,"invalid"),3L,1L)
  f$record$singleSpecies.calibrationSites.ensemblePredictions[1,1,1] <- 1001
  expect_error(ecospat:::ecospat.CCV.communityEvaluation.prob(f$record),"[Pp]robabilit|pp|\\[0, *1\\]")
  expect_false(file.exists(paste0(f$record$modeling.id,".ccv.evaluationMetrics.prob.RData")))
})

test_that("perfect predictions have unit probabilistic Sorensen", {
  folder <- tempfile("ccv-community-perfect-"); dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  f <- ccv.community.fixture(file.path(folder,"perfect"),3L,1L)
  f$record$singleSpecies.calibrationSites.ensemblePredictions <- 1000*f$record$speciesData.calibration
  f$record$singleSpecies.evaluationSites.ensemblePredictions <- 1000*f$record$speciesData.evaluation
  expect_no_warning(result <- ecospat:::ecospat.CCV.communityEvaluation.prob(f$record))
  for (type in c("Calibration","Evaluation")) {
    mask <- if (type == "Calibration") f$record$DataSplitTable else !f$record$DataSplitTable
    value <- result[[paste0("CommunityEvaluationMetrics.",type,"Sites")]]
    expect_equal(unname(value[mask[,1],"probabilistic.Sorensen",1]),rep(1,sum(mask)))
  }
})

test_that("poibin is declared as an existing runtime dependency", {
  path <- system.file("DESCRIPTION",package="ecospat")
  description <- read.dcf(path)
  expect_match(description[1,"Imports"],"\\bpoibin\\b")
  expect_true(requireNamespace("poibin",quietly=TRUE))
})

test_that("single-site calibration and metric subsets retain matrix structure", {
  folder <- tempfile("ccv-community-subsets-"); dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  f <- ccv.community.fixture(file.path(folder,"subset"),1L,2L,single.class=FALSE,reverse=TRUE)
  binary <- ccv.community.binary(f$record,metrics="SR.deviation")
  for (metrics in c("SR.deviation","community.AUC")) {
    expect_no_warning(result <- ecospat:::ecospat.CCV.communityEvaluation.prob(f$record,
                                                                            community.metrics=metrics))
    for (type in c("Calibration","Evaluation")) {
      value <- result[[paste0("CommunityEvaluationMetrics.",type,"Sites")]]
      mask <- if (type == "Calibration") f$record$DataSplitTable else !f$record$DataSplitTable
      expect_identical(dim(value),c(6L,if (metrics == "SR.deviation") 8L else 4L,2L))
      for (r in 1:2) {
        expect_true(all(is.na(value[!mask[,r],,r,drop=FALSE])))
        for (i in which(mask[,r])) {
          if (metrics == "SR.deviation") {
            expect_equal(unname(value[i,"SR.mean",r]),f$p[i,1,r])
            expect_equal(unname(value[i,"SR.dev",r]),signif(f$p[i,1,r]-f$y[i,1],3))
            expect_equal(unname(value[i,"SR.sd",r]),signif(sqrt(f$p[i,1,r]*(1-f$p[i,1,r])),3))
          } else expect_true(is.na(value[i,"Community.AUC",r]))
        }
      }
    }
  }
  expect_identical(dim(binary$PA.allSites),c(1L,6L,1L,2L))
})

# With two predictors and minNbPredictors=2, modeled species have >=4
# presences AND absences in every calibration run; exclusions fail that rule.
ccv.community.excluded.fixture <- function(id, species=3L, runs=2L, layout="many") {
  sites <- paste0("site",c(16,2,13,5,12,6,9,1,15,4,11,8,14,3,10,7))
  modeled <- c("species.z","species.a","species.m")[seq_len(species)]
  y <- matrix(c(rep(c(1,0,0,1),4),rep(c(0,1,1,0),4),rep(c(1,1,0,0),4)),16,3)
  y <- y[,seq_len(species),drop=FALSE];dimnames(y)<-list(sites,modeled)
  full <- as.data.frame(y)
  full$excluded.zero <- 0
  full$excluded.one <- 1
  full$excluded.rare <- c(1,rep(0,15))
  order <- switch(layout, beginning=c("excluded.one",modeled),
    middle=c(modeled[1],"excluded.zero",modeled[-1]),
    end=c(modeled,"excluded.rare"),
    many=c("excluded.zero",rev(modeled)[1],"excluded.one",rev(modeled)[-1],"excluded.rare"))
  full <- full[,order,drop=FALSE]
  folds <- cbind(seq_len(16)<=8,seq_len(16)!=3)[,seq_len(runs),drop=FALSE]
  dimnames(folds)<-list(sites,paste0("shared",seq_len(runs)))
  p <- array(NA_real_,c(16,species,runs),list(sites,modeled,as.character(seq_len(runs))))
  for(r in seq_len(runs)) for(s in seq_len(species)) for(i in 1:16)
    p[i,s,r] <- (1+(i+2*s+3*r)%%7)/8
  compact <- observed <- list()
  # Deliberately differ from full-table species order; both compact tables
  # retain the same species identities as guaranteed by CCV modeling.
  compact.species <- rev(modeled)
  for(type in c("calibration","evaluation")) {
    mask<-if(type=="calibration") folds else !folds
    z<-array(NA_real_,c(species,max(colSums(mask)),runs),
      list(compact.species,paste0(if(type=="calibration")"c_" else "e_",
        seq_len(max(colSums(mask)))),as.character(seq_len(runs))))
    compact[[type]]<-observed[[type]]<-z
    for(r in seq_len(runs)) for(j in seq_len(sum(mask[,r]))) {
      i<-which(mask[,r])[j]
      observed[[type]][,j,r]<-y[i,compact.species]
      compact[[type]][,j,r]<-1000*p[i,compact.species,r]
    }
  }
  record<-list(modeling.id=id,output.files=character(),
    speciesData.calibration=observed$calibration,speciesData.evaluation=observed$evaluation,
    speciesData.full=full,DataSplitTable=folds,
    singleSpecies.ensembleEvaluationScore=array(0,c(3,species,runs)),
    singleSpecies.ensembleVariableImportance=array(0,c(2,species,runs)),
    singleSpecies.calibrationSites.ensemblePredictions=compact$calibration,
    singleSpecies.evaluationSites.ensemblePredictions=compact$evaluation,
    allSites.averagePredictions.cali=as.matrix(full)*NA_real_,
    allSites.averagePredictions.eval=as.matrix(full)*NA_real_)
  list(record=record,y=y,p=p,modeled=modeled)
}

test_that("binary assembly maps modeled species by identity and leaves exclusions unavailable", {
  folder<-tempfile("ccv excluded species-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  for(layout in c("beginning","middle","end","many")) for(ns in c(1L,3L)) for(nr in 1:2) {
    f<-ccv.community.excluded.fixture(file.path(folder,paste(layout,ns,nr,sep="-")),ns,nr,layout)
    record<-f$record;original<-record
    # Independent eligibility arithmetic, with no model fitting or production
    # routing helper, establishes that these are actual eligibility exclusions.
    eligible<-vapply(record$speciesData.full,function(y)
      all(vapply(seq_len(nr),function(r)
        sum(y[record$DataSplitTable[,r]]==1)>=4 &&
        sum(y[record$DataSplitTable[,r]]==0)>=4,logical(1))),logical(1))
    expect_setequal(names(eligible)[eligible],f$modeled)
    thresholds<-if(layout %in% c("middle","many")) c("FIXED","PS_SDM") else "FIXED"
    metrics<-if(layout %in% c("beginning","middle")) "SR.deviation" else
      c("SR.deviation","community.accuracy","Sorensen","Jaccard")
    result<-ccv.community.binary(record,thresholds,metrics)
    expect_identical(record,original)
    expect_named(result,c("DataSplitTable","CommunityEvaluationMetrics.CalibrationSites",
                         "CommunityEvaluationMetrics.EvaluationSites","PA.allSites"))
    expect_identical(result$DataSplitTable,record$DataSplitTable)
    expect_identical(dim(result$PA.allSites),as.integer(c(ncol(record$speciesData.full),16,length(thresholds),nr)))
    expect_identical(dimnames(result$PA.allSites),list(names(record$speciesData.full),
      rownames(record$speciesData.full),thresholds,as.character(seq_len(nr))))
    excluded<-setdiff(names(record$speciesData.full),f$modeled)
    expect_true(all(is.na(result$PA.allSites[excluded,,,,drop=FALSE])))
    expected<-result$PA.allSites;expected[]<-NA_real_
    for(th in thresholds) for(r in seq_len(nr)) for(i in 1:16) {
      p<-f$p[i,,r];names(p)<-f$modeled
      if(th=="FIXED") pred<-as.numeric(p>=.5) else {
        pred<-rep(0,ns)
        pred[order(p,decreasing=TRUE)[seq_len(round(sum(p)))]]<-1
      }
      expected[f$modeled,i,th,r]<-pred
    }
    expect_identical(result$PA.allSites,expected)
    for(type in c("Calibration","Evaluation")) {
      value<-result[[paste0("CommunityEvaluationMetrics.",type,"Sites")]]
      mask<-if(type=="Calibration") record$DataSplitTable else !record$DataSplitTable
      expect_identical(dim(value),as.integer(c(16,length(thresholds),length(metrics),nr)))
      expect_identical(dimnames(value),list(rownames(f$y),thresholds,metrics,as.character(seq_len(nr))))
      for(r in seq_len(nr)) for(th in thresholds) {
        expect_true(all(is.na(value[!mask[,r],th,,r,drop=FALSE])))
        oracle<-matrix(NA_real_,16,length(metrics))
        for(i in which(mask[,r])) {
          pred<-expected[f$modeled,i,th,r];obs<-f$y[i,]
          tp<-sum(pred==1 & obs==1);fp<-sum(pred==1 & obs==0);fn<-sum(pred==0 & obs==1)
          all.metrics<-c(sum(pred)-sum(obs),mean(pred==obs),
            if(2*tp+fp+fn==0)1 else 2*tp/(2*tp+fp+fn),
            if(tp+fp+fn==0)1 else tp/(tp+fp+fn))
          oracle[i,]<-round(all.metrics[seq_along(metrics)],3)
        }
        expect_equal(as.vector(value[,th,,r]),as.vector(oracle))
        modeled <- dimnames(record$singleSpecies.calibrationSites.ensemblePredictions)[[1]]
        expect_equal(as.vector(result$PA.allSites[modeled,mask[,r],th,r]),
                     as.vector(expected[modeled,mask[,r],th,r]))
      }
    }
    expect_identical(ccv.test.roundtrip(result),result)
    expect_false(dir.exists(file.path(record$modeling.id, "Thresholding")))
    # Identical compact data without exclusions give identical scientific
    # metrics. Excluded observed presences must not enter their denominators.
    reference<-record;reference$modeling.id<-paste0(record$modeling.id,"-reference")
    reference$speciesData.full<-reference$speciesData.full[,rev(f$modeled),drop=FALSE]
    baseline<-ccv.community.binary(reference,thresholds,metrics)
    expect_identical(result$CommunityEvaluationMetrics.CalibrationSites,
                     baseline$CommunityEvaluationMetrics.CalibrationSites)
    expect_identical(result$CommunityEvaluationMetrics.EvaluationSites,
                     baseline$CommunityEvaluationMetrics.EvaluationSites)
    expect_identical(result$PA.allSites[rev(f$modeled),,,,drop=FALSE],baseline$PA.allSites)
  }
})

test_that("excluded species, failed predictions, observed zeros and missing responses stay distinct", {
  folder<-tempfile("ccv-excluded-states-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  f<-ccv.community.excluded.fixture(file.path(folder,"states"))
  record<-f$record
  record$singleSpecies.calibrationSites.ensemblePredictions["species.z",1,1]<-NA_real_
  record$speciesData.calibration["species.a",2,1]<-NA_real_
  record$speciesData.full[2,"species.a"]<-NA_real_
  expect_error(ecospat::ecospat.CCV.communityEvaluation.bin(record,thresholds="FIXED"),
               "complete binary observations")
  expect_error(ecospat::ecospat.CCV.communityEvaluation.prob(record),"complete binary observations")
  # A separate valid-response fixture tests prediction availability; no imputation.
  record<-f$record
  record$singleSpecies.calibrationSites.ensemblePredictions["species.z",1,1]<-NA_real_
  original<-record
  metrics<-c("SR.deviation","community.accuracy","Sorensen","Jaccard")
  result<-ccv.community.binary(record,metrics=metrics)
  expect_identical(record,original)
  expect_true(all(is.na(result$PA.allSites[c("excluded.one","excluded.zero","excluded.rare"),,,,drop=FALSE])))
  expect_true(all(record$speciesData.full$excluded.one==1))
  expect_true(all(record$speciesData.full$excluded.zero==0))
  expect_true(is.na(result$PA.allSites["species.z",1,"FIXED",1]))
  expect_identical(record$speciesData.calibration["species.a",2,1],
                   f$record$speciesData.calibration["species.a",2,1])
  expect_equal(unname(result$PA.allSites["species.a",2,"FIXED",1]),
               as.numeric(f$p[2,"species.a",1]>=.5))
  # A genuine observed zero still contributes a false positive, not an exclusion.
  expect_equal(unname(record$speciesData.calibration["species.a",4,1]),0)
  expect_equal(unname(result$PA.allSites["species.a",4,"FIXED",1]),1)
  reference<-record;reference$modeling.id<-file.path(folder,"reference")
  reference$speciesData.full<-reference$speciesData.full[,rev(f$modeled),drop=FALSE]
  baseline<-ccv.community.binary(reference,metrics=metrics)
  expect_identical(result$CommunityEvaluationMetrics.CalibrationSites,
                   baseline$CommunityEvaluationMetrics.CalibrationSites)
  expect_identical(result$CommunityEvaluationMetrics.EvaluationSites,
                   baseline$CommunityEvaluationMetrics.EvaluationSites)
  expect_identical(ccv.test.roundtrip(result),result)
})

test_that("community AUC keeps ranking direction and requires both observed classes", {
  auc<-ccv.community.helper("Community.AUC")
  examples<-list(list(c(1,0),c(.9,.1)),list(c(1,0),c(.1,.9)),
    list(c(1,1,0,0),c(.1,.6,.4,.9)),list(c(1,0),c(.5,.5)),
    list(c(1,1,0,0),c(.5,.8,.5,.2)),list(c(1,1),c(.1,.8)),
    list(c(0,0),c(.2,.9)),list(1,.7),list(c(1,0),c(NA,.7)))
  for(example in examples) {
    y<-example[[1]];p<-example[[2]]
    expected<-if(any(!is.finite(p)) || length(unique(y))<2) NA_real_ else
      mean(outer(p[y==1],p[y==0],">"))+.5*mean(outer(p[y==1],p[y==0],"=="))
    expect_equal(unname(auc(c(y,p))),expected)
  }
})

test_that("missing community rows retain identity without changing null-model denominators", {
  folder<-tempfile("ccv-undefined-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  f<-ccv.community.fixture(file.path(folder,"complete"),3L,2L)
  baseline<-ecospat::ecospat.CCV.communityEvaluation.prob(f$record)
  record<-f$record;record$modeling.id<-file.path(folder,"missing")
  record$singleSpecies.calibrationSites.ensemblePredictions[1,2,1]<-NA_real_
  record$singleSpecies.calibrationSites.ensemblePredictions[,4,2]<-NA_real_
  record$singleSpecies.evaluationSites.ensemblePredictions[,1,1]<-NA_real_
  record$singleSpecies.evaluationSites.ensemblePredictions[1,1,2]<-Inf
  expect_no_warning(result<-ecospat::ecospat.CCV.communityEvaluation.prob(record))
  expect_identical(result$DataSplitTable,record$DataSplitTable)
  for(type in c("Calibration","Evaluation")) {
    field<-paste0("CommunityEvaluationMetrics.",type,"Sites")
    pfield<-paste0("singleSpecies.",tolower(type),"Sites.ensemblePredictions")
    value<-result[[field]];mask<-if(type=="Calibration")record$DataSplitTable else !record$DataSplitTable
    expect_identical(dimnames(value),dimnames(baseline[[field]]))
    for(r in 1:2) {
      for(j in seq_len(sum(mask[,r]))) {
        i<-which(mask[,r])[j]
        if(any(!is.finite(record[[pfield]][,j,r]))) {
          expect_true(all(is.na(value[i,setdiff(colnames(value),"SR.obs"),r])))
          expect_equal(unname(value[i,"SR.obs",r]),sum(f$y[i,]))
        } else expect_identical(value[i,,r],baseline[[field]][i,,r])
      }
    }
  }
  expect_identical(ccv.test.roundtrip(result),result)
  metrics<-c("SR.deviation","community.accuracy","Sorensen","Jaccard")
  bin<-ccv.community.binary(record,c("FIXED","PS_SDM","MEM"),metrics,MEM=rowSums(f$y))
  for(type in c("Calibration","Evaluation")) {
    mask<-if(type=="Calibration")record$DataSplitTable else !record$DataSplitTable
    p<-record[[paste0("singleSpecies.",tolower(type),"Sites.ensemblePredictions")]]
    value<-bin[[paste0("CommunityEvaluationMetrics.",type,"Sites")]]
    for(r in 1:2)for(j in seq_len(sum(mask[,r]))) {
      i<-which(mask[,r])[j]
      if(any(!is.finite(p[,j,r]))) {
        expect_true(all(is.na(value[i,,,r])))
        expect_true(all(is.na(bin$PA.allSites[,i,"PS_SDM",r])))
        expect_true(all(is.na(bin$PA.allSites[,i,"MEM",r])))
        expect_true(all(is.na(bin$PA.allSites[!is.finite(p[,j,r]),i,"FIXED",r])))
      }
    }
  }
})

test_that("undefined ordinary binary metrics are NA while ecological similarity conventions remain", {
  calc<-ccv.community.helper("community.metrics.calculation",ecospat::ecospat.CCV.communityEvaluation.bin)
  labels<-c("SR.deviation","over","under","accuracy","sensitivity","specificity","kappa","tss","Sorensen","Jaccard","Simpson")
  absent<-as.numeric(calc(c(0,0),labels))
  expect_equal(absent,c(0,0,NA,1,NA,1,NA,NA,1,1,1))
  present<-as.numeric(calc(c(3,3),labels))
  expect_equal(present,c(0,NA,0,1,1,NA,NA,NA,1,1,1))
  expect_true(all(is.na(calc(c(NA,NA),labels))))
  sorensen<-ccv.community.helper("probabilisticSorensen")
  expect_no_warning(empty<-sorensen(c(0,0,0,0)))
  expect_true(is.na(empty))
  expect_equal(sorensen(c(1,0,1,1,0,1)),1)
})

test_that("modeling rejects incomplete or non-binary responses before eligibility or files", {
  withr::local_dir(withr::local_tempdir())
  f<-ccv.community.fixture("unused",3L,1L)
  for(bad in c(NA_real_,NaN,Inf,-1,.5,2))for(route in c("NO","ALL","YES")) {
    y<-as.data.frame(f$y);y[1,1]<-bad
    expect_error(ecospat::ecospat.CCV.modeling(y,data.frame(a=1:6,b=sin(1:6)),
      data.frame(x=1:6,y=1:6),DataSplitTable=f$record$DataSplitTable,ESM=route,
      models.sdm="GLM",models.esm="GLM",minNbPredictors=2,VarImport=0,modeling.id="invalid"),
      "complete binary response")
    expect_false(dir.exists("invalid"))
  }
})

test_that("calibration-derived thresholds are unavailable rather than refitted on fewer sites", {
  folder<-tempfile("ccv-threshold-missing-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  f<-ccv.community.fixture(file.path(folder,"baseline"),3L,2L)
  thresholds<-c("MAX.KAPPA","MAX.ACCURACY","MAX.TSS","SENS_SPEC","MAX.ROC",
                "OBS.PREVALENCE","AVG.PROBABILITY","MCE")
  metrics<-c("SR.deviation","community.accuracy")
  baseline<-ccv.community.binary(f$record,thresholds,metrics)
  record<-f$record;record$modeling.id<-file.path(folder,"missing")
  record$singleSpecies.calibrationSites.ensemblePredictions[1,2,1]<-NA_real_
  result<-ccv.community.binary(record,thresholds,metrics)
  expect_true(all(is.na(result$PA.allSites[1,,,1])))
  expect_true(all(is.finite(result$PA.allSites[-1,,,1])))
  expect_true(all(is.na(result$CommunityEvaluationMetrics.CalibrationSites[,,,1])))
  expect_true(all(is.na(result$CommunityEvaluationMetrics.EvaluationSites[,,,1])))
  for(field in names(result)[-1])
    expect_identical(result[[field]][,,,2,drop=FALSE],baseline[[field]][,,,2,drop=FALSE])
})

test_that("empty and constant communities retain defined values and expose undefined metrics", {
  folder<-tempfile("ccv-degenerate-");dir.create(folder)
  on.exit(unlink(folder,recursive=TRUE),add=TRUE)
  f<-ccv.community.fixture(file.path(folder,"degenerate"),3L,1L)
  record<-f$record
  record$speciesData.full[1,]<-0;record$speciesData.calibration[,1,1]<-0
  record$speciesData.full[2,]<-1;record$speciesData.evaluation[,1,1]<-1
  record$singleSpecies.calibrationSites.ensemblePredictions[,1,1]<-0
  record$singleSpecies.evaluationSites.ensemblePredictions[,1,1]<-1000
  record$singleSpecies.calibrationSites.ensemblePredictions[,2,1]<-500
  expect_no_warning(result<-ecospat::ecospat.CCV.communityEvaluation.prob(record))
  cal<-result$CommunityEvaluationMetrics.CalibrationSites
  val<-result$CommunityEvaluationMetrics.EvaluationSites
  expect_true(is.na(cal[1,"Community.AUC",1]))
  expect_true(is.na(val[2,"Community.AUC",1]))
  expect_equal(unname(cal[3,"Community.AUC",1]),.5)
  expect_equal(unname(cal[1,c("SR.obs","SR.mean","SR.dev","SR.sd","SR.prob"),1]),c(0,0,0,0,1))
  expect_equal(unname(val[2,c("SR.obs","SR.mean","SR.dev","SR.sd","SR.prob"),1]),c(3,3,0,0,1))
  expect_true(is.na(cal[1,"probabilistic.Sorensen",1]))
  expect_true(is.na(cal[1,"probabilistic.Jaccard",1]))
  expect_equal(unname(val[2,"probabilistic.Sorensen",1]),1)
  expect_equal(unname(cal[1,"Max.Sorensen",1]),1)
  expect_equal(unname(cal[1,"Max.Jaccard",1]),1)
})

test_that("probabilistic exclusions preserve modeled denominators and null pools", {
  folder <- tempfile("ccv-prob-exclusions-"); dir.create(folder)
  on.exit(unlink(folder, recursive=TRUE), add=TRUE)
  for (ns in c(1L,3L)) {
    f <- ccv.community.excluded.fixture(file.path(folder,paste0("full",ns)),ns,2L)
    # Passes run 1 but fails run 2: membership cannot vary by run.
    extra <- c(1,1,0,0,1,1,0,0,rep(1,8))
    folds <- f$record$DataSplitTable
    counts <- vapply(1:2, function(r)
      c(sum(extra[folds[,r]] == 1),sum(extra[folds[,r]] == 0)), numeric(2))
    expect_equal(unname(counts),matrix(c(4,4,12,3),2))
    f$record$speciesData.full$excluded.one.run <- extra
    f$record$speciesData.full <- f$record$speciesData.full[,rev(names(f$record$speciesData.full)),drop=FALSE]
    compact <- f$record
    compact$modeling.id <- file.path(folder,paste0("compact",ns))
    compact$speciesData.full <- compact$speciesData.full[,f$modeled,drop=FALSE]
    metrics <- if(ns == 1L) c("SR.deviation","community.AUC") else
      c("SR.deviation","community.AUC","Max.Sorensen","Max.Jaccard",
        "probabilistic.Sorensen","probabilistic.Jaccard")
    expect_no_warning(full <- ecospat.CCV.communityEvaluation.prob(f$record,community.metrics=metrics))
    expect_no_warning(small <- ecospat.CCV.communityEvaluation.prob(compact,community.metrics=metrics))
    expect_identical(full,small)
    expect_length(full,3L)
    expect_identical(full$DataSplitTable,folds)
    for(type in c("Calibration","Evaluation")) {
      value <- full[[paste0("CommunityEvaluationMetrics.",type,"Sites")]]
      mask <- if(type == "Calibration") folds else !folds
      expect_identical(dim(value),c(16L,if(ns == 1L) 12L else 16L,2L))
      expect_identical(dimnames(value)[c(1,3)],list(rownames(f$y),c("1","2")))
      for(r in 1:2) {
        expect_true(all(is.na(value[!mask[,r],,r,drop=FALSE])))
        for(i in which(mask[,r])) {
          if(ns == 3L) {
            expect_equal(value[i,,r],ccv.community.prob.oracle(
              f$y[i,],f$p[i,,r],f$y[mask[,r],,drop=FALSE]))
          } else {
            # Independent Bernoulli richness mass and null probabilities.
            y <- f$y[i,1]; p <- f$p[i,1,r]; q <- mean(f$y[mask[,r],1])
            mass <- if(y == 1) p else 1-p
            null.mass <- if(y == 1) q else 1-q
            expected <- signif(c(y,p,p-y,sqrt(p*(1-p)),
              if(y == 0) 1-p else p,mass/.5,mass/null.mass,mass/null.mass),3)
            expect_equal(unname(value[i,seq_len(8),r]),expected)
            expect_true(is.na(value[i,"Community.AUC",r]))
          }
        }
      }
    }
    expect_identical(ccv.test.roundtrip(full),full)
  }
})

test_that("probabilistic Sorensen follows Equation 9 with inclusive false-positive ties", {
  sorensen <- ccv.community.helper("probabilisticSorensen")
  jaccard <- ccv.community.helper("probabilisticJaccard")
  cases <- list(
    list(obs=c(1,0,1),p=c(1,0,1),A=2,F=0),
    list(obs=c(1,0,1,0),p=c(.8,.7,.4,.2),A=1.2,F=.7),
    list(obs=c(1,0,1,0),p=c(.8,.4,.4,.3),A=1.2,F=.4),
    list(obs=c(1,0,1),p=c(.5,.5,.5),A=1,F=.5))
  for(z in cases) {
    # Independent explicit A and F; do not derive expected values from the helper.
    expect_equal(sorensen(c(z$obs,z$p)),2*z$A/(2*z$A+z$F))
    expect_equal(jaccard(c(z$obs,z$p)),z$A/(z$A+z$F))
    order <- rev(seq_along(z$obs))
    expect_equal(sorensen(c(z$obs[order],z$p[order])),2*z$A/(2*z$A+z$F))
  }
  for(z in list(c(0,0,.2,.8),c(1,0,0,0),c(1,0,NA,.5),c(1,0,Inf,.5))) {
    expect_no_warning(value <- sorensen(z))
    expect_true(is.na(value))
  }
})

test_that("CCV evaluation is memory-first and restores historical records in another directory", {
  withr::local_dir(withr::local_tempdir())
  start <- getwd()
  record <- ccv.community.fixture("identifier-not-a-directory", 3L, 2L, FALSE)$record
  # Old saved modeling objects may still advertise former automatic component files.
  record$output.files <- "historical-component.RData"
  binary <- ecospat.CCV.communityEvaluation.bin(record, thresholds = c("FIXED", "PS_SDM"))
  probability <- ecospat.CCV.communityEvaluation.prob(record,
    community.metrics = c("SR.deviation", "community.AUC", "probabilistic.Sorensen"))
  expect_identical(getwd(), start)
  expect_identical(list.files(all.files = TRUE, no.. = TRUE), character())
  saveRDS(record, "record.rds")
  dir.create("elsewhere")
  setwd("elsewhere")
  restored <- readRDS(file.path(start, "record.rds"))
  expect_identical(ecospat.CCV.communityEvaluation.bin(restored,
    thresholds = c("FIXED", "PS_SDM")), binary)
  expect_identical(ecospat.CCV.communityEvaluation.prob(restored,
    community.metrics = c("SR.deviation", "community.AUC", "probabilistic.Sorensen")), probability)
  expect_identical(ccv.test.roundtrip(binary), binary)
  expect_identical(ccv.test.roundtrip(probability), probability)
  expect_identical(getwd(), file.path(start, "elsewhere"))
  expect_identical(list.files(all.files = TRUE, no.. = TRUE), character())
  if (requireNamespace("snowfall", quietly = TRUE))
    expect_identical(ecospat.CCV.communityEvaluation.bin(restored,
      thresholds = c("FIXED", "PS_SDM"), parallel = TRUE, cpus = 2), binary)
})
