ecospat.poolingEvaluation <- function(fit,calib,resp,AlgoName = NULL,metrics = c("SomersD","AUC","MaxTSS","MaxKappa","Boyce"),ensembleEvaluation=FALSE,w=NULL,metricToEnsemble = "MaxTSS"){
  
  
  #require(dismo) #evaluate function
  
  metrics<-tolower(metrics)
  metricToEnsemble <- tolower(metricToEnsemble)
  if(length(intersect(metrics, c("auc", "maxtss", "boyce", "maxkappa", "somersd")))==0){
    stop("The chosen metrics are not supported! Choose at least one of the following: AUC, MaxTSS, Boyce, MaxKappa or SomersD")
  }
  if(!is.numeric(resp)){
    stop("resp should be numerical vector with 1 for presences and 0 for absences (or background points, pseudo absences) ")
  }
  
  if(!is.logical(as.matrix(calib))){
    stop("calib should be a logical matrix")
  }
  
  if(length(resp)!=nrow(calib) | length(resp)!=nrow(fit[[1]])){
    stop("the length of resp does not match with the number of rows of calib and/or fit")
  }
  if(ncol(calib)!= ncol(fit[[1]])){
    stop("calib and the elements of fit should have the same number of column")
  }
  nAlgo = length(fit)
  if(ensembleEvaluation & !is.null(w) & length(w)!= nAlgo){
    stop("w should have a length corresponding to the value of nAlgo in order to test the ensemble models")
  }
  if(ensembleEvaluation & is.null(w)){
    if(length(metricToEnsemble)>1){stop("metricToEnsemble should have only one element")}
    if(!(metricToEnsemble %in% metrics)){stop("metricToEnsemble should also be in the metrics object")}
    
  }
  if(is.null(AlgoName)){
    AlgoName = 1:nAlgo 
  }
  
  ######################
  
  PredFin <- NULL 
  evalFin <- NULL
  
  for(d in 1:nAlgo){
    
    fitMod <- fit[[d]]
    fitMod <-cbind(resp=resp,fitMod)
    Pred <- .ecospat.pooling(calib=calib,models.prediction=fitMod) 
    
    
    if(d==1){
      PredFin <- cbind(PredFin,Pred)
    }else{
      PredFin <- cbind(PredFin,Pred[,-1])
    }
    
    colnames(PredFin)[ncol(PredFin)] = paste0("Fit_",AlgoName[d])
    
    evalInter <- .ecospat.evaluationScores(Pred = Pred,metrics = metrics)
    
    evalFin <- rbind(evalFin,evalInter)
    rownames(evalFin)[nrow(evalFin)] = AlgoName[d]
  }
  
  if(ensembleEvaluation){
    if(is.null(w)){
      if("auc" %in% metricToEnsemble){metricToEnsemble = "AUC"}
      if("somersd" %in% metricToEnsemble){metricToEnsemble="SomersD"}
      if("boyce" %in% metricToEnsemble){metricToEnsemble = "Boyce"}
      if("maxtss" %in% metricToEnsemble){metricToEnsemble = "MaxTSS"}
      if("maxkappa" %in% metricToEnsemble){metricToEnsemble = "MaxKappa"}
      w <-as.numeric(evalFin[,metricToEnsemble])
    }
    PredEns <- cbind.data.frame(resp = PredFin[,1],apply(PredFin[,-1], 1, weighted.mean,w=w))
    PredFin <- cbind(PredFin,PredEns[,-1])
    colnames(PredFin)[ncol(PredFin)] = "Fit_ensemble"
    
    
    ###Computation of the evaluation metrics based on this big data set 
    evalInter <- .ecospat.evaluationScores(Pred = PredEns,metrics = metrics)
    
    evalFin <- rbind(evalFin,evalInter)
    rownames(evalFin)[nrow(evalFin)] = "ensemble"
  }
  
  output <- list(evaluations = evalFin, fit = PredFin)
  
  return(output)
  
}

ecospat.ESM.EnsembleEvaluation <- function(ESM.modeling.output,ESM.EnsembleModeling.output,metrics = c("SomersD","AUC","MaxTSS","MaxKappa","Boyce"), EachSmallModels = FALSE){
  if (isS4(ESM.modeling.output) || !is.list(ESM.modeling.output) ||
      !identical(ESM.modeling.output$backend, "native") ||
      isS4(ESM.EnsembleModeling.output) || !is.list(ESM.EnsembleModeling.output)) {
    stop("ecospat.ESM.EnsembleEvaluation requires native modeling and ensemble output lists; legacy S4/biomod2 inputs are no longer supported")
  }
  metrics <- tolower(metrics)
  supported <- c("auc", "somersd", "boyce", "maxtss", "maxkappa")
  if (!length(metrics) || anyNA(metrics) || any(!metrics %in% supported)) {
    stop("Unsupported metrics: choose AUC, SomersD, Boyce, MaxTSS or MaxKappa")
  }
  if (!is.logical(EachSmallModels) || length(EachSmallModels) != 1L || is.na(EachSmallModels)) {
    stop("EachSmallModels should be a single logical value")
  }
  native <- identical(ESM.modeling.output$backend, "native")
  fit <- as.matrix(ESM.EnsembleModeling.output$ESM.fit)
  nReplicate <- ESM.modeling.output$NbRunEval
  calib <- as.matrix(ESM.modeling.output$calib.lines)
  if (!is.null(colnames(calib))) {
    full <- colnames(calib) == "Full"
    calib <- calib[, !full, drop = FALSE]
  } else calib <- calib[, seq_len(nReplicate), drop = FALSE]
  if (!is.logical(calib) || anyNA(calib) || nrow(calib) != nrow(fit) || ncol(calib) != nReplicate) {
    stop("Calibration membership must be logical, without missing values, with one row per observation")
  }
  # Ensemble run labels are sequential; native member predictions retain supplied run names.
  runs <- colnames(calib)
  if (native && !is.null(ESM.EnsembleModeling.output$bivariate.evaluations)) {
    runs <- setdiff(unique(ESM.EnsembleModeling.output$bivariate.evaluations$RUN), "Full")
  }
  if (is.null(runs)) runs <- paste0("RUN", seq_len(nReplicate))
  observations <- rownames(ESM.modeling.output$data$predictors)
  if (is.null(observations)) observations <- as.character(seq_len(nrow(fit)))

  align <- function(x, ids, margin, label) {
    current <- dimnames(x)[[margin]]
    if (!is.null(current)) {
      if (anyNA(current) || anyDuplicated(current) || !setequal(current, ids)) {
        stop("Invalid or missing ", label, " identities")
      }
      if (margin == 1L) x <- x[match(ids, current), , drop = FALSE]
      else x <- x[, match(ids, current), drop = FALSE]
    } else if (dim(x)[margin] != length(ids)) stop("Invalid ", label, " dimensions")
    x
  }
  calib <- align(calib, observations, 1L, "observation")
  calib <- align(calib, runs, 2L, "run")
  fit <- align(fit, observations, 1L, "observation")
  rownames(calib) <- rownames(fit) <- observations
  if (anyDuplicated(colnames(fit))) stop("Duplicate ensemble prediction identities")
  resp <- fit[, 1]
  if (!any(!calib)) stop("No usable held-out predictions: no observations were held out")
  retained <- rowSums(!calib) > 0
  algorithms <- ESM.modeling.output$models
  selected <- ESM.EnsembleModeling.output$weights.EF
  selected <- if (!is.null(selected)) selected[, 1] else ESM.EnsembleModeling.output$ESM.evaluations$technique
  algorithms <- algorithms[vapply(algorithms, function(a) {
    if (!is.null(selected)) a %in% selected
    else any(paste0("RUN", seq_len(nReplicate), "_", a, "_ESM") %in% colnames(fit))
  }, logical(1))]
  if (!length(algorithms)) stop("No selected ensemble algorithms found")

  pool <- function(predictions, label) {
    predictions[!is.finite(predictions)] <- NA_real_
    result <- .ecospat.pooling(calib, cbind(resp = resp, predictions))
    result[!is.finite(result[, 2]), 2] <- NA_real_
    rownames(result) <- observations[retained]
    missing <- sum(!is.finite(result[, 2]))
    if (missing) warning(label, ": missing held-out predictions reduce coverage by ", missing, " observations")
    result[, 2] <- result[, 2] / 1000
    result
  }
  score <- function(predictions, label) {
    valid <- is.finite(predictions[, 2]) & is.finite(predictions[, 1]) & predictions[, 1] %in% c(0, 1)
    predictions <- predictions[valid, , drop = FALSE]
    values <- lapply(supported[supported %in% metrics], function(metric) {
      value <- NA_real_
      if (nrow(predictions) && (metric == "boyce" || length(unique(predictions[, 1])) == 2L)) {
        value <- tryCatch(.ecospat.evaluationScores(predictions, metric)[1, 1],
                          error = function(e) NA_real_)
      }
      if (!is.finite(value)) {
        warning(label, ": undefined ", metric, " pooled evaluation")
        value <- NA_real_
      }
      value
    })
    names(values) <- c(auc = "AUC", somersd = "SomersD", boyce = "Boyce",
                      maxtss = "MaxTSS", maxkappa = "MaxKappa")[supported[supported %in% metrics]]
    matrix(unlist(values), nrow = 1L, dimnames = list(label, names(values)))
  }

  PredFin <- evalFin <- NULL
  for (algorithm in algorithms) {
    columns <- paste0("RUN", seq_len(nReplicate), "_", algorithm, "_ESM")
    predictions <- matrix(NA_real_, nrow(fit), nReplicate)
    available <- columns %in% colnames(fit)
    predictions[, available] <- fit[, columns[available], drop = FALSE]
    Pred <- pool(predictions, algorithm)
    PredFin <- cbind(PredFin, if (is.null(PredFin)) Pred else Pred[, 2, drop = FALSE])
    colnames(PredFin)[ncol(PredFin)] <- paste0("Fit_", algorithm)
    evalFin <- rbind(evalFin, score(Pred, algorithm))
  }
  if (!any(is.finite(PredFin[, -1, drop = FALSE]))) stop("No usable held-out predictions for the selected algorithms")
  if (length(algorithms) > 1L) {
    weights <- ESM.EnsembleModeling.output$weights.EF
    if (is.null(weights) || anyDuplicated(weights[, 1])) stop("Invalid algorithm weight identities")
    weights <- as.numeric(weights[match(algorithms, weights[, 1]), 2])
    combined <- apply(PredFin[, -1, drop = FALSE], 1, function(x) {
      available <- is.finite(x) & is.finite(weights) & weights > 0
      if (any(available)) weighted.mean(x[available], weights[available]) else NA_real_
    })
    Pred <- cbind(resp = PredFin[, 1], meanESM = combined)
    if (!any(is.finite(combined))) stop("No usable held-out predictions with positive finite ensemble weights")
    PredFin <- cbind(PredFin, Fit_ensemble = combined)
    evalFin <- rbind(evalFin, score(Pred, "ensemble"))
  }
  output <- list(ESM.evaluations = evalFin, ESM.fit = PredFin)
  if (EachSmallModels) {
    pair.ids <- colnames(ESM.modeling.output$pairs)
    if (!length(pair.ids) || anyDuplicated(pair.ids)) stop("Invalid predictor-pair identities")
    if (native && anyDuplicated(names(ESM.modeling.output$predictions))) stop("Duplicate individual model identities")
    evalBivaFin <- PredBivaFin <- setNames(vector("list", length(pair.ids)), pair.ids)
    usable <- FALSE
    for (i in seq_along(pair.ids)) {
      pair <- pair.ids[i]
      evalBiva <- PredBiva <- NULL
      for (algorithm in algorithms) {
        predictions <- matrix(NA_real_, nrow(calib), nReplicate)
        if (native) {
          key <- if (length(ESM.modeling.output$models) == 1L) pair else paste(algorithm, pair, sep = ".")
          member <- ESM.modeling.output$predictions[[key]]
          if (!is.null(member)) {
            member <- as.matrix(member)
            if (is.null(rownames(member)) || is.null(colnames(member))) stop("Missing individual prediction identities")
            member <- member[, colnames(member) != "Full", drop = FALSE]
            member <- align(member, observations, 1L, "observation")
            if (is.null(colnames(member)) || anyDuplicated(colnames(member)) || any(!colnames(member) %in% runs)) {
              stop("Invalid individual prediction run identities")
            }
            predictions[, match(colnames(member), runs)] <- round(member * 1000)
          }
        }
        Pred <- pool(predictions, paste(algorithm, "pair", pair))
        # Include a response column for each algorithm in the individual-model result.
        PredBiva <- cbind(PredBiva, Pred)
        colnames(PredBiva)[ncol(PredBiva)] <- paste0("Fit_", algorithm)
        evalBiva <- rbind(evalBiva, score(Pred, algorithm))
      }
      usable <- usable || any(is.finite(PredBiva[, seq(2, ncol(PredBiva), 2), drop = FALSE]))
      evalBivaFin[[i]] <- evalBiva
      PredBivaFin[[i]] <- PredBiva
    }
    if (!usable) stop("No usable held-out predictions for individual models")
    output$ESM.evaluations.bivariate.models <- evalBivaFin
    output$ESM.fit.bivariate.models <- PredBivaFin
  }
  output
}

.ecospat.pooling <- function(calib,models.prediction){
  Pred <- NULL
  for(k in 1:nrow(calib)){ 
    if(sum(!calib[k,])!=0){ #If the point is used to evaluate at the least one replicate
      valStock <- cbind(models.prediction[k,1],mean(as.numeric(models.prediction[k,(which(!calib[k,])+1)]),na.rm=T))#if a point is used twice for the evaluation, we take the mean of its fitted values trough the different runs
      colnames(valStock) = c("resp","meanESM")
      Pred <- rbind(Pred,valStock)
    }
  }
  
  return(Pred)
}

.ecospat.evaluationScores <- function(Pred,metrics){
  evalInter <- NULL
  pred.esmPres <-Pred[Pred[,"resp"]==1,2] 
  pred.esmAbs <-Pred[Pred[,"resp"]==0,2]
  
  if("auc" %in% metrics){
    auc.test <- dismo::evaluate(p=pred.esmPres, a=pred.esmAbs)@auc
    evalInter<- cbind(evalInter,AUC=auc.test)
  }
  if("somersd" %in% metrics){
    if("auc" %in% metrics){
      evalInter<- cbind(evalInter,SomersD=(2*auc.test-1))
    }
    else{
      auc.test <- dismo::evaluate(p=pred.esmPres, a=pred.esmAbs)@auc
      evalInter<- cbind(evalInter,SomersD=(2*auc.test-1))
    }
    
  }
  if("boyce" %in% metrics){
    boyce.test <- ecospat.boyce(c(pred.esmPres,pred.esmAbs),pred.esmPres, PEplot=F)$cor
    evalInter <- cbind(evalInter,Boyce=boyce.test)
  }
  if("maxtss" %in% metrics){
    tss.test <- ecospat.max.tss(Pred = (Pred[,2]),Sp.occ = Pred[,1])[[2]]
    evalInter <- cbind(evalInter,MaxTSS=tss.test)
  }
  if("maxkappa" %in% metrics){
    max.kappa.test <- ecospat.max.kappa(Pred = (Pred[,2]),Sp.occ = Pred[,1])[[2]]
    evalInter <- cbind(evalInter,MaxKappa=max.kappa.test)
  }
  return(evalInter)
}
