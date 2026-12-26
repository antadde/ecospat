#' @name pooling_evaluation
#' @usage pooling_evaluation(
#'   fit,
#'   calib,
#'   resp,
#'   AlgoName = NULL,
#'   metrics = c("SomersD", "AUC", "MaxTSS", "MaxKappa", "Boyce"),
#'   ensembleEvaluation = FALSE,
#'   w = NULL,
#'   metricToEnsemble = "MaxTSS"
#' )
#'
#' ecospat.poolingEvaluation(
#'   fit,
#'   calib,
#'   resp,
#'   AlgoName = NULL,
#'   metrics = c("SomersD", "AUC", "MaxTSS", "MaxKappa", "Boyce"),
#'   ensembleEvaluation = FALSE,
#'   w = NULL,
#'   metricToEnsemble = "MaxTSS"
#' )
#' @encoding UTF-8
#' @title Evaluation of species distribution models using the pooling procedure
#' @description Evaluates species distribution models by averaging each observation's held-out predictions across repetitions before calculating performance scores (Collart et al., 2021).
#' @param fit a list containing \emph{n} data.frame or matrix, where \emph{n} corresponds to the number of algorithm you want to evaluate. The data.frames (matrices) need to contain the model predictions (ranging between 0 and 1) resulting from the different runs of cross-validation. These data.frame need to have the same number of rows as in the full dataset (100\% of the occurrences and 100\% of the absences or background points) and a number of column equal to the number of cross-validation runs
#' @param calib a logical matrix with a number of rows equal to the full dataset and a number of column corresponding to the number of cross-validation runs. The value TRUE is to mention the elements that where used to calibrate the models whereas FALSE corresponds to the one that will be used for the evaluation (\emph{NB} the points used to calibrate the models during a cross-validation run should be the same across algoritms)
#' @param resp a numeric vector where 1 corresponds to a species response and 0 to an absence (or background point) with a length corresponding to number of rows in calib
#' @param AlgoName a character vector for giving a name to each elements of fit. If NULL, the position in the list will be used instead.
#' @param metrics a vector of evaluation metrics chosen among "SomersD", "AUC", "MaxTSS", "MaxKappa", "Boyce"
#' @param ensembleEvaluation logical. If TRUE, the ensemble model will be evaluated applying a weighted mean across algorithms.
#' @param w a numeric vector of the weights used to realize the ensemble model. The length should match the number of algorithms.
#' @param metricToEnsemble character. Metric to use to ensemble the models with a weighted mean when w is not given. The metric should be one in metrics
#' @details Following Collart et al. (2021), the procedure averages suitability predictions for each observation over the repetitions in which it was held out. For discussion of evaluation with small samples, see Collart & Guisan (2023) and Jiménez-Valverde (2020).
#'
#' Each observation held out at least once is represented by its mean held-out prediction. Observations never held out are omitted, so pooling does not guarantee coverage of the complete dataset. Averaging does not establish statistical independence or independent external validation. If ensemble weights are estimated from the pooled scores, the weighted ensemble is evaluated using the same pooled observations.
#' @returns A list containing:
#'   \item{evaluations}{A matrix of scores for each algorithm, with an additional \code{ensemble} row only when \code{ensembleEvaluation = TRUE}.}
#'   \item{fit}{A matrix containing the observed binary response in \code{resp} and the pooled predictions used for scoring. The \code{Fit_ensemble} column is included only when \code{ensembleEvaluation = TRUE}.}
#' @references Collart, F., & Guisan, A. (2023). Small to train, small to test: Dealing with low sample size in model evaluation. \emph{Ecological Informatics}. \bold{75}, 102106. \doi{10.1016/j.ecoinf.2023.102106}
#'
#' Collart, F., Hedenäs, L., Broennimann, O., Guisan, A. and Vanderpoorten, A. 2021. Intraspecific differentiation: Implications for niche and distribution modelling. \emph{Journal of Biogeography}. \bold{48}, 415-426. \doi{10.1111/jbi.14009}
#'
#' Jiménez-Valverde, A. 2020. Sample size for the evaluation of presence-absence models. \emph{Ecological Indicators}. \bold{114}, 106289. \doi{10.1016/j.ecolind.2020.106289}
#' @author Flavien Collart \email{flavien.collart@unil.ch},
#' with contributions from Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' and Antoine Adde \email{antoine.adde@unil.ch}.
#' @seealso \code{\link[ecospat]{esm_ensemble_evaluation}}
#' @examples set.seed(42)
#'   resp <- c(rep(1,15),rep(0,85)) #15 presences and 85 absences
#'   #Generating a fake fit object whith two algorithms and 3 cross-vaidation
#'   fit <- list(matrix(0,nc=3,nr=100),
#'               matrix(0,nc=3,nr=100))
#'   fit[[1]][1:15,] = sample(seq(0,1, by=0.01),15*3,prob=c(rep(1,51),rep(10,50)),replace=TRUE)
#'   fit[[2]][1:15,] = sample(seq(0,1, by=0.01),15*3,prob=c(rep(1,51),rep(10,50)),replace=TRUE)
#'   fit[[1]][16:100,] = sample(seq(0,1, by=0.01),85*3,prob=c(rep(10,51),rep(1,50)),replace=TRUE)
#'   fit[[2]][16:100,] = sample(seq(0,1, by=0.01),85*3,prob=c(rep(10,51),rep(1,50)),replace=TRUE)
#'
#'   # Generating a calib object where 80% of the dataset is used to calibrate the model
#'   # and 20% to evaluate it
#'   calib <- matrix(TRUE,nc=3,nr=100)
#'   calib[c(sample(1:15,3),sample(16:100,17)),1]=FALSE
#'   calib[c(sample(1:15,3),sample(16:100,17)),2]=FALSE
#'   calib[c(sample(1:15,3),sample(16:100,17)),3]=FALSE
#'
#'   # Evaluation via the pooling procedure
#'   eval <- pooling_evaluation(fit=fit,calib=calib,resp=resp,metrics=c("AUC","MaxTSS"))
#'   eval$evaluations
#'
#'   # Evaluation including the ensemble model based on a weighted mean using MaxTSS
#'   evalEns <- pooling_evaluation(fit=fit,calib=calib,resp=resp,ensembleEvaluation=TRUE,
#'                                        metrics=c("AUC","MaxTSS"))
#'   evalEns$evaluations
#'
#'   # Evaluation including the ensemble model based on a mean by giving the same weight for
#'   # each algorithm
#'   evalEns <- pooling_evaluation(fit=fit,calib=calib,resp=resp,ensembleEvaluation=TRUE,
#'                                        metrics=c("AUC","MaxTSS"),w=c(1,1))
#'   evalEns$evaluations
#' @export ecospat.poolingEvaluation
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

#' @name esm_ensemble_evaluation
#' @usage esm_ensemble_evaluation(
#'   ESM.modeling.output,
#'   ESM.EnsembleModeling.output,
#'   metrics = c("SomersD", "AUC", "MaxTSS", "MaxKappa", "Boyce"),
#'   EachSmallModels = FALSE
#' )
#'
#' ecospat.ESM.EnsembleEvaluation(
#'   ESM.modeling.output,
#'   ESM.EnsembleModeling.output,
#'   metrics = c("SomersD", "AUC", "MaxTSS", "MaxKappa", "Boyce"),
#'   EachSmallModels = FALSE
#' )
#' @title Evaluate Ensembles of Small Models by Pooling Held-Out Predictions
#' @description Evaluates ensembles of small models by averaging held-out predictions
#' across runs for each observation before calculating performance scores
#' (Collart et al., 2021; Collart and Guisan, 2023).
#' @param ESM.modeling.output A modeling result list returned by \code{\link[ecospat]{esm_modeling}}.
#' @param ESM.EnsembleModeling.output The corresponding ensemble result list returned by \code{\link[ecospat]{esm_ensemble_modeling}}.
#' @param metrics Character vector of evaluation metrics: \code{"SomersD"}, \code{"AUC"}, \code{"MaxTSS"}, \code{"MaxKappa"} or \code{"Boyce"}.
#' @param EachSmallModels Logical indicating whether to also pool and
#' evaluate each individual bivariate model, including fitted pairs not
#' retained in the ensemble.
#' @details \code{\link{esm_ensemble_modeling}} already returns pooled ensemble
#' evaluations by default in \code{pooled.evaluation$result}. Use this function
#' to select different metrics, evaluate individual bivariate models, or
#' evaluate a saved ensemble. Native GLM, GAM, RF and GBM result lists are
#' evaluated without refitting.
#'
#' \strong{Pooling:} for each observation, average its available predictions
#' from runs in which it was held out. Full-data and calibration predictions
#' are excluded. For example, an observation held out in three runs receives
#' one pooled prediction, the mean of its three held-out predictions if all
#' are available. An observation never held out is excluded entirely.
#' Thus each observation contributes at most once to each pooled evaluation,
#' rather than being counted again for each validation run.
#'
#' Member predictions are rounded to the 0--1000 scale before pooling;
#' the pooled predictions are expressed on the 0--1 scale. Ensemble predictions
#' are pooled from the stored rounded per-run predictions. With multiple
#' algorithms, each algorithm's predictions are pooled first; their weighted
#' mean is then calculated using the existing algorithm weights, renormalized
#' over available predictions with finite positive weights. This need not equal
#' pooling the per-run combined \code{EF} predictions.
#'
#' \strong{Evaluation metrics:} AUC and SomersD assess discrimination
#' (SomersD = 2 AUC minus 1); Boyce assesses suitability at observed presences
#' relative to the available predictions. \code{MaxTSS} and \code{MaxKappa}
#' separately optimize their thresholds from 0.01 to 1.00 on the pooled
#' evaluation observations. They are descriptive maxima, not scores based
#' on thresholds selected on independent calibration data. Pooled scores
#' do not determine ensemble weights.
#'
#' \strong{Evaluation coverage:} observations held out at least once
#' remain in the output even if their held-out predictions are unavailable.
#' Each metric is calculated using finite predictions and valid binary
#' responses; different models can therefore be evaluated on different
#' subsets. Reduced coverage and undefined metrics produce warnings, with
#' undefined scores returned as \code{NA}. Evaluation stops if no usable
#' held-out predictions are available.
#'
#' With \code{EachSmallModels = TRUE}, the individual-model lists are named
#' by the original predictor-pair IDs, in selection order, for all selected
#' algorithms. Member predictions come from the modeling result, without
#' loading linked files. Prediction matrices retain observation identities.
#' @returns A list containing:
#'   \item{ESM.evaluations}{Matrix with algorithms (and \code{ensemble} for
#' the mixed ensemble) in rows and requested metrics in columns.}
#'   \item{ESM.fit}{Matrix of pooled predictions on the 0--1 scale, with retained
#' observations in rows. The \code{resp} column contains the observed binary
#' response, \code{Fit_<algorithm>} columns contain algorithm predictions,
#' and \code{Fit_ensemble} contains the mixed prediction when applicable.}
#'   \item{ESM.evaluations.bivariate.models}{A list of score matrices, one per bivariate model, included only when \code{EachSmallModels = TRUE}.}
#'   \item{ESM.fit.bivariate.models}{List of pooled prediction matrices, one per
#' predictor pair, with a response column and prediction column for each
#' algorithm. Included only when \code{EachSmallModels = TRUE}.}
#' @references Collart, F., & Guisan, A. (2023). Small to train, small to test: Dealing with low sample size in model evaluation. \emph{Ecological Informatics}. \bold{75}, 102106. \doi{10.1016/j.ecoinf.2023.102106}
#'
#' Collart, F., Hedenas, L., Broennimann, O., Guisan, A. and Vanderpoorten, A. 2021. Intraspecific differentiation: Implications for niche and distribution modelling. \emph{Journal of Biogeography}. \bold{48}, 415-426. \doi{10.1111/jbi.14009}
#' @author Flavien Collart \email{flavien.collart@unil.ch},
#' with contributions from Olivier Broennimann \email{olivier.broennimann@unil.ch}
#' and Antoine Adde \email{antoine.adde@unil.ch}.
#' @seealso \code{\link{esm_modeling}} (including a complete modeling and
#' evaluation example), \code{\link{esm_ensemble_modeling}},
#' \code{\link{esm_threshold}}
#' @export ecospat.ESM.EnsembleEvaluation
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
