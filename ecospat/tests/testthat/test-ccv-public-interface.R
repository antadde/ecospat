ccv.public.topics <- c("ecospat.CCV.createDataSplitTable", "ecospat.CCV.modeling",
                       "ecospat.CCV.communityEvaluation.bin", "ecospat.CCV.communityEvaluation.prob")

test_that("CCV public signatures preserve defaults except the approved native ESM default", {
  expected <- list(
    alist(NbRunEval=, DataSplit=, validation.method=, NbSites=, sp.data=NULL,
          minNbPresences=NULL, minNbAbsences=NULL, maxNbTry=1000),
    alist(sp.data=, env.data=, xy=, DataSplitTable=NULL, DataSplit=70, NbRunEval=25,
          minNbPredictors=5, validation.method="cross-validation", models.sdm=c("GLM","RF"),
          models.esm="GLM", modeling.options.sdm=NULL, modeling.options.esm=NULL,
          ensemble.metric="AUC", ESM="YES", parallel=FALSE, cpus=4, VarImport=10,
          modeling.id=as.character(format(Sys.time(),"%s"))),
    alist(ccv.modeling.data=, thresholds=c("MAX.KAPPA","MAX.ROC","PS_SDM"),
          community.metrics=c("SR.deviation","Sorensen"), parallel=FALSE, cpus=4,
          fix.threshold=.5, MCE=5, MEM=NULL),
    alist(ccv.modeling.data=, community.metrics=c("SR.deviation","community.AUC",
          "Max.Sorensen","Max.Jaccard","probabilistic.Sorensen","probabilistic.Jaccard"),
          parallel=FALSE, cpus=4))
  for (i in seq_along(ccv.public.topics)) {
    topic <- ccv.public.topics[i]
    expect_true(topic %in% getNamespaceExports("ecospat"))
    fun <- getExportedValue("ecospat",topic)
    expect_true(is.function(fun))
    expect_identical(formals(fun),as.pairlist(expected[[i]]))
  }
})

test_that("CCV help pages parse and accurately document public arguments", {
  for (topic in ccv.public.topics) {
    rd <- ecospat.test.rd(topic)
    expect_s3_class(rd,"Rd")
    expect_length(tools::checkRd(rd),0L)
    tag <- function(name) Filter(function(x) identical(attr(x,"Rd_tag"),name),rd)
    expect_identical(trimws(paste(unlist(tag("\\alias")),collapse="")),topic)
    usage <- parse(text=paste(unlist(tag("\\usage")),collapse=""))
    expect_identical(as.character(usage[[1]][[1]]),topic)
    documented <- vapply(Filter(function(x) identical(attr(x,"Rd_tag"),"\\item"),
      tag("\\arguments")[[1]]),function(x) paste(unlist(x[[1]]),collapse=""),character(1))
    documented <- trimws(unlist(strsplit(documented,",",fixed=TRUE)))
    expect_setequal(documented,names(formals(getExportedValue("ecospat",topic))))
    signature <- trimws(paste(unlist(tag("\\usage")),collapse=""))
    documented.fun <- eval(parse(text=paste0("function",
      substring(signature,nchar(topic)+1L)," NULL")))
    expect_identical(formals(documented.fun),formals(getExportedValue("ecospat",topic)))
  }
})

test_that("published CCV examples run through public native functions and clean up", {
  withr::local_preserve_seed()
  # A hard failure at historical entry points detects accidental dispatch.
  if (requireNamespace("biomod2", quietly = TRUE)) local_mocked_bindings(BIOMOD_FormatingData=function(...) stop("unexpected biomod2 call"),
    BIOMOD_Modeling=function(...) stop("unexpected biomod2 call"),
    BIOMOD_EnsembleModeling=function(...) stop("unexpected biomod2 call"), .package="biomod2")
  model.fields <- c("modeling.id","output.files","speciesData.calibration",
    "speciesData.evaluation","speciesData.full","DataSplitTable",
    "singleSpecies.ensembleEvaluationScore","singleSpecies.ensembleVariableImportance",
    "singleSpecies.calibrationSites.ensemblePredictions","singleSpecies.evaluationSites.ensemblePredictions",
    "allSites.averagePredictions.cali","allSites.averagePredictions.eval")
  before <- getwd()
  for (topic in ccv.public.topics) {
    code.file <- tempfile(fileext=".R")
    tools::Rd2ex(ecospat.test.rd(topic),out=code.file)
    code <- readLines(code.file);unlink(code.file)
    expect_false(any(grepl("biomod2|donttest|dontrun",code)))
    seen <- new.env(parent=emptyenv());seen$paths<-character();seen$calls<-character()
    env <- new.env(parent=asNamespace("ecospat"))
    env$ecospat.CCV.createDataSplitTable <- function(...) {
      value<-ecospat::ecospat.CCV.createDataSplitTable(...)
      seen$calls<-c(seen$calls,"partition")
      expect_true(is.matrix(value));expect_type(value,"logical")
      value
    }
    env$ecospat.CCV.modeling <- function(...) {
      seen$paths<-c(seen$paths,getwd())
      contents <- list.files(all.files = TRUE, no.. = TRUE, recursive = TRUE)
      caller <- getwd()
      value<-ecospat::ecospat.CCV.modeling(...)
      expect_identical(getwd(), caller)
      expect_identical(list.files(all.files = TRUE, no.. = TRUE, recursive = TRUE), contents)
      seen$calls<-c(seen$calls,"model")
      expect_named(value,model.fields)
      expect_identical(value$output.files, character())
      expect_false(dir.exists(value$modeling.id))
      expect_identical(ccv.test.roundtrip(value), value)
      expect_identical(dim(value$singleSpecies.calibrationSites.ensemblePredictions),c(2L,72L,1L))
      expect_identical(dim(value$singleSpecies.evaluationSites.ensemblePredictions),c(2L,24L,1L))
      expect_true(all(is.finite(value$singleSpecies.calibrationSites.ensemblePredictions)))
      expect_true(all(is.finite(value$singleSpecies.evaluationSites.ensemblePredictions)))
      value
    }
    for (kind in c("bin","prob")) local({
      k<-kind
      env[[paste0("ecospat.CCV.communityEvaluation.",k)]]<-function(ccv.modeling.data,...) {
        fun<-getExportedValue("ecospat",paste0("ecospat.CCV.communityEvaluation.",k))
        value<-fun(ccv.modeling.data,...)
        seen$calls<-c(seen$calls,k)
        fields<-c("DataSplitTable","CommunityEvaluationMetrics.CalibrationSites",
                  "CommunityEvaluationMetrics.EvaluationSites",if(k=="bin")"PA.allSites")
        expect_named(value,fields)
        expect_identical(value$DataSplitTable,ccv.modeling.data$DataSplitTable)
        file<-paste0(ccv.modeling.data$modeling.id,".ccv.evaluationMetrics.",k,".RData")
        expect_false(file.exists(file))
        expect_identical(ccv.test.roundtrip(value),value)
        value
      }
    })
    expect_no_warning(invisible(capture.output(eval(parse(text=code),env))))
    expect_identical(getwd(),before)
    expect_true(all(seen$paths == before))
    expected<-switch(topic,
      ecospat.CCV.createDataSplitTable="partition",
      ecospat.CCV.modeling=c("partition","model","bin","prob"),
      ecospat.CCV.communityEvaluation.bin=c("partition","model","bin"),
      ecospat.CCV.communityEvaluation.prob=c("partition","model","prob"))
    expect_identical(seen$calls,expected)
  }
})

test_that("default native GLM ESM completes when species require ESM fitting", {
  withr::local_dir(withr::local_tempdir())
  withr::local_preserve_seed()
  i<-seq_len(48)
  y<-data.frame(a=rep(0:1,24),b=rep(1:0,24))
  x<-data.frame(a=y$a+1.5*sin(i),b=y$a+1.5*cos(i),c=y$a+1.5*sin(i/3))
  fold<-matrix(i<=12,48,1,dimnames=list(NULL,"_allData_RUN1"))
  # Six of each class: ESM threshold is 6, full-predictor SDM threshold is 9.
  if (requireNamespace("biomod2", quietly = TRUE)) local_mocked_bindings(BIOMOD_FormatingData=function(...) stop("unexpected biomod2 call"),
    .package="biomod2")
  results <- list()
  for(route in c("ALL","YES")) {
    args <- list(sp.data=y,env.data=x,xy=data.frame(x=i,y=i),DataSplitTable=fold,
      minNbPredictors=3,VarImport=0,modeling.id=paste0("default-",route))
    # YES and models.sdm retain their public defaults; models.esm is omitted.
    if(route == "ALL") args$ESM <- route
    expect_no_warning(results[[route]] <- do.call(ecospat::ecospat.CCV.modeling,args))
    expect_length(results[[route]],12L)
    expect_identical(results[[route]]$DataSplitTable,fold)
    for(field in c("singleSpecies.calibrationSites.ensemblePredictions",
                  "singleSpecies.evaluationSites.ensemblePredictions")) {
      expect_true(all(is.finite(results[[route]][[field]])))
      expect_identical(dimnames(results[[route]][[field]])[[1]],names(y))
    }
  }
  for(field in c("singleSpecies.calibrationSites.ensemblePredictions",
                "singleSpecies.evaluationSites.ensemblePredictions"))
    expect_identical(results$ALL[[field]],results$YES[[field]])
})
