# case.weights is a model-frame column evaluated through GLM/GBM NSE.
utils::globalVariables("case.weights")

.ecospat.ccv.evaluate <- function(y, p, cutoff = NULL) {
  keep <- is.finite(y) & is.finite(p); y <- y[keep]; p <- p[keep]
  if(!length(y) || length(unique(y)) < 2L) return(list(score = rep(NA_real_, 3), cutoff = rep(NA_real_, 3)))
  statistic <- function(t) {
    b <- p > t; tp <- sum(b & y == 1); tn <- sum(!b & y == 0)
    fp <- sum(b & y == 0); fn <- sum(!b & y == 1); n <- length(y)
    expected <- ((tp + fp) * (tp + fn) + (tn + fn) * (tn + fp)) / n^2
    c(((tp + tn) / n - expected) / (1 - expected), tp / (tp + fn) + tn / (tn + fp) - 1)
  }
  if(is.null(cutoff)) {
    scale.max <- if(max(p) <= 1) 1 else 1000
    if(length(unique(p)) == 1L) candidates <- round(c(p[1] / 2, (scale.max + p[1]) / 2)) else {
      # Historical cutoff grids are bounded even when rounded ensemble
      # weights produce a prediction marginally outside the nominal scale.
      candidates <- unique(round(seq(max(0, min(p)), min(scale.max, max(p)), length.out = 100)))
      if(length(candidates) < 3L) candidates <- c(0, candidates, scale.max)
    }
    values <- vapply(candidates, statistic, numeric(2))
    cutoff <- vapply(1:2, function(k) stats::median(candidates[values[k, ] == max(values[k, ])]), numeric(1))
    best <- apply(values, 1, max)
  } else best <- c(statistic(cutoff[1])[1], statistic(cutoff[2])[2])
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  auc <- (sum(rank(p)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  values <- sort(unique(p))
  roc.cutoffs <- c(-Inf, (head(values, -1L) + tail(values, -1L)) / 2, Inf)
  youden <- vapply(roc.cutoffs, function(t) statistic(t)[2], numeric(1))
  roc.cutoff <- roc.cutoffs[which.max(youden)]
  list(score = c(best, auc), cutoff = c(cutoff[1:2], roc.cutoff))
}

# Native full-predictor CCV SDMs share weighting, evaluation and assembly.
# A single selected model is an EMwmean ensemble with weight one.
.ecospat.ccv.sdm <- function(response, predictors, partitions, metric, permutations,
                             algorithm = "GLM", members.only = FALSE) {
  stopifnot(algorithm %in% c("GLM", "GAM", "RF", "GBM"), length(algorithm) == 1L)
  if(algorithm == "GBM" && utils::packageVersion("gbm") < "2.3.0")
    stop("Native CCV GBM requires gbm >= 2.3.0 for corrected weighted cross-validation")
  predictors <- as.data.frame(predictors)
  if(algorithm == "GBM" && (length(response) != nrow(predictors) ||
     !is.matrix(partitions) || !is.logical(partitions) || anyNA(partitions) ||
     nrow(partitions) != nrow(predictors) || ncol(partitions) < 1L))
    stop("Native CCV GBM requires aligned responses, predictors and a logical calibration matrix")
  numeric.predictors <- vapply(predictors, is.numeric, logical(1))
  if(anyNA(response) || !all(response %in% 0:1) || anyNA(predictors) ||
     !all(numeric.predictors | vapply(predictors, is.factor, logical(1))) ||
     any(!is.finite(as.matrix(predictors[, numeric.predictors, drop = FALSE]))))
    stop("Native CCV ", algorithm, " currently requires complete binary responses and finite numeric or factor predictors")
  if(length(permutations) != 1L || !is.finite(permutations) ||
     permutations < 0 || permutations != as.integer(permutations))
    stop("Native CCV ", algorithm, " VarImport must be a nonnegative integer")
  # Internal names avoid collisions with the response and case-weight columns.
  original.names <- names(predictors)
  names(predictors) <- paste0("x", seq_along(predictors))
  terms <- unlist(lapply(seq_along(predictors), function(v) {
    x <- names(predictors)[v]
    if(!numeric.predictors[v] || algorithm %in% c("RF", "GBM")) x else if(algorithm == "GAM") paste0("s(", x, ")") else
      c(x, paste0("I(", x, "^2)"))
  }))
  formula <- stats::as.formula(paste("response ~ 1 +", paste(terms, collapse = " + ")))
  # Historical gam::s terms were parametric under mgcv (no smooths).
  # Use genuine mgcv thin-plate smooths, as in native ESM, with default k = 10.
  if(algorithm == "GAM") environment(formula) <- asNamespace("mgcv")
  w <- rep(1, length(response))
  presences <- sum(response == 1); absences <- sum(response == 0)
  if(presences > 0 && absences > 0) {
    if(absences > presences) w[response == 1] <- round(absences / presences) else
      w[response == 0] <- round(presences / absences)
  }
  data <- data.frame(response = response, predictors, case.weights = w)
  if(algorithm == "RF") data$response <- factor(response, levels = 0:1)
  runs <- colnames(partitions)
  if(is.null(runs)) runs <- paste0("RUN", seq_len(ncol(partitions)))
  prediction <- matrix(NA_real_, nrow(data), ncol(partitions), dimnames = list(rownames(predictors), runs))
  scores <- thresholds <- matrix(NA_real_, 3, ncol(partitions), dimnames = list(c("KAPPA", "TSS", "AUC"), runs))
  validation <- calibration <- scores
  importance <- matrix(NA_real_, ncol(predictors), ncol(partitions), dimnames = list(original.names, runs))
  fits <- setNames(vector("list", ncol(partitions)), runs)
  weights <- setNames(rep(NA_real_, ncol(partitions)), runs)
  # Historical Kappa/TSS optimize a 100-point grid using strict > cutoffs.
  evaluate <- .ecospat.ccv.evaluate
  for(j in seq_len(ncol(partitions))) {
    cal <- partitions[, j]
    # Keep failures local to this species/run and retain informative model warnings.
    fit <- tryCatch(if(algorithm == "GLM") stats::glm(formula, data = data[cal, , drop = FALSE],
      family = stats::binomial(link = "logit"), weights = case.weights,
      mustart = rep(.5, sum(cal)), control = stats::glm.control(epsilon = 1e-8, maxit = 50)) else if(algorithm == "GAM")
      do.call(mgcv::gam, list(formula = formula, data = data[cal, , drop = FALSE],
        family = stats::binomial("logit"), weights = w[cal], method = "GCV.Cp",
        optimizer = c("outer", "newton"),
        control = mgcv::gam.control(epsilon = 1e-6, maxit = 100, trace = FALSE))) else if(algorithm == "RF")
      # Historical bigboss RF is unweighted classification, with fixed mtry.
      # Scalar sampsize means ordinary bootstrap despite the strata argument.
      randomForest::randomForest(formula, data = data[cal, , drop = FALSE],
        ntree = 500, mtry = 2, nodesize = 5, replace = TRUE,
        sampsize = sum(cal), strata = data$response[cal]) else {
        if(length(unique(response[cal])) != 2L)
          stop("GBM calibration requires both response classes")
        # Largest held-out CV fold has ceiling(n/3) observations. Match gbm's
        # minimum bootstrap size instead of relaxing its CV or node settings.
        if((sum(cal) - ceiling(sum(cal)/3)) * .5 <= 2 * 5 + 1)
          stop("Insufficient calibration data for three-fold GBM CV and terminal-node minimum 5")
        # gbmDoFold prints CV progress even when verbose = FALSE. Preserve other
        # stdout and ordinary warnings, including diagnostics preceding errors.
        gbm.output <- capture.output(member <- tryCatch(gbm::gbm(formula,
          data = data[cal, , drop = FALSE], weights = case.weights,
          distribution = "bernoulli", n.trees = 2500, interaction.depth = 7,
          n.minobsinnode = 5, shrinkage = .001, bag.fraction = .5,
          train.fraction = 1, cv.folds = 3, class.stratify.cv = NULL,
          keep.data = FALSE, verbose = FALSE, n.cores = 1), error = function(e) e))
        gbm.output <- gbm.output[!grepl("^CV: [0-9]+[[:space:]]*$|^[[:space:]]*$", gbm.output)]
        if(length(gbm.output)) cat(gbm.output, sep = "\n")
        if(inherits(member, "error")) stop(member)
        if(!inherits(member, "gbm")) stop("GBM fitting did not return a fitted model")
        if(length(member$cv.error) != member$n.trees || any(!is.finite(member$cv.error)))
          stop("GBM has no complete finite CV loss curve")
        member$n.trees_optim <- gbm::gbm.perf(member, method = "cv", plot.it = FALSE)
        if(length(member$n.trees_optim) != 1L || !is.finite(member$n.trees_optim) ||
           member$n.trees_optim != floor(member$n.trees_optim) ||
           member$n.trees_optim < 1 || member$n.trees_optim > member$n.trees)
          stop("GBM CV did not select a valid optimal tree count")
        member
      },
      error = function(e) { warning("Native CCV ", algorithm, " unavailable in ", runs[j], ": ", conditionMessage(e)); NULL })
    if(is.null(fit)) next
    fits[[j]] <- fit
    if(algorithm == "GAM" && !isTRUE(fit$converged)) {
      warning("Native CCV GAM unavailable in ", runs[j], ": fit did not converge")
      next
    }
    p <- tryCatch(round(1000 * if(algorithm == "RF")
      stats::predict(fit, predictors, type = "prob")[,"1"] else if(algorithm == "GBM") {
        probability <- stats::predict(fit, predictors, n.trees = fit$n.trees_optim, type = "response")
        if(!is.numeric(probability) || length(probability) != nrow(predictors) ||
           (!members.only && any(!is.finite(probability))) ||
           any(is.finite(probability) & (probability < 0 | probability > 1)))
          stop("GBM predictions must be finite probabilities for every site")
        probability
      } else stats::predict(fit, predictors, type = "response")),
      error = function(e) {warning("Native CCV ", algorithm, " unavailable in ", runs[j], ": ", conditionMessage(e)); NULL})
    if(is.null(p)) next
    # Ensemble members may lack individual sites; standalone SDMs retain
    # their historical whole-vector availability requirement.
    if((!members.only && any(!is.finite(p))) || length(unique(p[is.finite(p)])) < 2L) {
      warning("Native CCV ", algorithm, " unavailable in ", runs[j], ": nonfinite or constant predictions")
      next
    }
    ca <- evaluate(response[cal], p[cal])
    va <- evaluate(response[!cal], p[!cal], ca$cutoff)
    calibration[, j] <- round(ca$score, 3); validation[, j] <- round(va$score, 3)
    thresholds[, j] <- ca$cutoff
    prediction[, j] <- p
  }
  if(members.only) return(list(fits = fits, predictions = prediction,
    calibration = calibration, validation = validation, thresholds = thresholds,
    predictor.names = setNames(original.names, names(predictors))))
  # biomod2 chooses the selection dataset for the whole species, not per run.
  has.validation <- any(is.finite(validation))
  for(j in seq_len(ncol(partitions))) {
    if(all(is.na(prediction[, j]))) next
    p <- prediction[, j]; fit <- fits[[j]]
    selection <- if(has.validation) validation[metric, j] else calibration[metric, j]
    # NULL metric.select.thresh historically becomes zero, with strict >.
    if(!is.finite(selection) || selection <= 0) {
      warning("Native CCV ", algorithm, " unavailable in ", runs[j], ": no model passes ensemble selection")
      prediction[, j] <- NA_real_
      next
    }
    weights[j] <- 1
    prediction[, j] <- p
    scores[, j] <- validation[, j]
    if(permutations > 0) for(v in seq_along(predictors)) {
      values <- replicate(permutations, {
        shuffled <- predictors
        shuffled[[v]] <- shuffled[[v]][sample.int(nrow(shuffled))]
        shuffled.prediction <- if(algorithm == "GBM") tryCatch({
          probability <- stats::predict(fit, shuffled, n.trees = fit$n.trees_optim, type = "response")
          if(!is.numeric(probability) || length(probability) != nrow(shuffled) ||
             any(!is.finite(probability)) || any(probability < 0 | probability > 1))
            stop("invalid GBM permutation probabilities")
          round(1000 * probability)
        }, error = function(e) {
          warning("Native CCV GBM permutation importance unavailable in ", runs[j], ": ", conditionMessage(e))
          NULL
        }) else round(1000 * if(algorithm == "RF")
          stats::predict(fit, shuffled, type = "prob")[,"1"] else
          stats::predict(fit, shuffled, type = "response"))
        if(is.null(shuffled.prediction)) NA_real_ else
          1 - max(round(stats::cor(p, shuffled.prediction, use = "pairwise.complete.obs"), 6), 0, na.rm = TRUE)
      })
      importance[v, j] <- round(mean(values), 2)
    }
  }
  list(fits = fits, predictions = prediction, validation = round(scores, 3),
       calibration = calibration, model.validation = validation, thresholds = thresholds,
       weights = weights, importance = importance, partitions = partitions,
       response = response, predictor.names = setNames(original.names, names(predictors)),
       predictors = setNames(predictors, original.names))
}

# Retain rounded member predictions, but normalize over available positive
# weights per observation; an unavailable ensemble prediction is not absence.
.ecospat.ccv.weighted <- function(predictions, weights, rounded = TRUE) {
  keys <- sort(names(weights))
  predictions <- as.matrix(predictions)[, keys, drop = FALSE]
  weights <- weights[keys]
  value <- apply(predictions, 1, function(p) {
    available <- is.finite(p) & weights > 0
    if(any(available)) stats::weighted.mean(p[available], weights[available]) else NA_real_
  })
  if(rounded) round(value) else value
}

.ecospat.ccv.sdm.probability <- function(member, run, predictors, algorithm) {
  names(predictors) <- names(member$predictor.names)
  fit <- member$fits[[run]]
  p <- if(algorithm == "RF") stats::predict(fit, predictors, type = "prob")[,"1"] else
    if(algorithm == "GBM") stats::predict(fit, predictors, type = "response", n.trees = fit$n.trees_optim) else
      stats::predict(fit, predictors, type = "response")
  if(!is.numeric(p) || length(p) != nrow(predictors) || any(is.finite(p) & (p < 0 | p > 1)))
    stop("invalid ", algorithm, " ensemble probabilities")
  as.numeric(p)
}

.ecospat.ccv.sdm.ensemble <- function(response, predictors, partitions, metric, permutations, algorithms) {
  stopifnot(length(algorithms) > 1L, !anyDuplicated(algorithms),
    all(algorithms %in% c("GLM", "GAM", "RF", "GBM")))
  if(length(permutations) != 1L || !is.finite(permutations) || permutations < 0 ||
     permutations != floor(permutations)) stop("Native CCV ensemble VarImport must be a nonnegative integer")
  predictors <- as.data.frame(predictors)
  # Requested algorithm order, each over its shared runs. No seed manipulation.
  members <- setNames(lapply(algorithms, function(a) tryCatch(
    .ecospat.ccv.sdm(response, predictors, partitions, metric, 0, algorithm = a, members.only = TRUE),
    error = function(e) {warning("Native CCV SDM member ", a, " failed: ", conditionMessage(e)); e})), algorithms)
  runs <- colnames(partitions)
  if(is.null(runs)) runs <- paste0("RUN", seq_len(ncol(partitions)))
  predictions <- matrix(NA_real_, nrow(predictors), ncol(partitions), dimnames = list(rownames(predictors), runs))
  calibration <- validation <- thresholds <- matrix(NA_real_, 3, ncol(partitions),
    dimnames = list(c("KAPPA", "TSS", "AUC"), runs))
  importance <- matrix(NA_real_, ncol(predictors), ncol(partitions), dimnames = list(names(predictors), runs))
  raw.weights <- weights <- matrix(NA_real_, length(algorithms), ncol(partitions), dimnames = list(algorithms, runs))
  status <- matrix("missing", length(algorithms), ncol(partitions), dimnames = list(algorithms, runs))
  usable <- function(m) !is.null(m) && !inherits(m, "error")
  # Historical selection dataset is chosen once for the species, across models/runs.
  dataset <- if(any(vapply(members, function(m) usable(m) && any(!is.na(m$validation)), logical(1))))
    "validation" else "calibration"
  for(j in seq_len(ncol(partitions))) {
    p <- matrix(NA_real_, nrow(predictors), length(algorithms), dimnames = list(rownames(predictors), algorithms))
    for(a in algorithms) {
      m <- members[[a]]
      if(inherits(m, "error")) {status[a,j] <- "failed"; next}
      if(is.null(m)) next
      raw.weights[a,j] <- m[[dataset]][metric,j]
      if(is.null(m$fits[[j]])) {status[a,j] <- "fit_failed"; next}
      q <- m$predictions[,j]
      if(length(q) != nrow(p) || !any(is.finite(q)) || any(is.finite(q) & (q < 0 | q > 1000))) {
        status[a,j] <- "prediction_failed"; next
      }
      score <- raw.weights[a,j]
      if(!is.finite(score)) {status[a,j] <- "invalid_score"; next}
      if(score <= 0) {status[a,j] <- "rejected"; next}
      status[a,j] <- "selected"
      p[,a] <- q
    }
    selected <- algorithms[status[,j] == "selected"]
    if(!length(selected)) {
      warning("Native CCV SDM ensemble unavailable in ", runs[j], ": no eligible members")
      next
    }
    scores <- round(raw.weights[selected,j], 3)
    if(!is.finite(sum(scores)) || sum(scores) <= 0) {
      status[selected,j] <- "invalid_score"
      warning("Native CCV SDM ensemble unavailable in ", runs[j], ": invalid weight sum")
      next
    }
    rounded.weights <- round(scores / sum(scores), 3)
    weights[selected,j] <- rounded.weights / sum(rounded.weights)
    w <- setNames(weights[selected,j], selected)
    predictions[,j] <- .ecospat.ccv.weighted(p[,selected,drop=FALSE], w)
    # Evaluate validation predictions using cutoffs selected on calibration data.
    cal <- .ecospat.ccv.evaluate(response[partitions[,j]], predictions[partitions[,j],j])
    val <- .ecospat.ccv.evaluate(response[!partitions[,j]], predictions[!partitions[,j],j], cal$cutoff)
    calibration[,j] <- round(cal$score, 3); validation[,j] <- round(val$score, 3)
    thresholds[,j] <- cal$cutoff
    if(permutations > 0) {
      # Historical importance recomputes the full fixed-weight ensemble using
      # raw probabilities, not stored rounded predictions or member importances.
      predict.ensemble <- function(data) {
        prob <- vapply(selected, function(a) .ecospat.ccv.sdm.probability(members[[a]], j, data, a),
          numeric(nrow(data)))
        prob <- matrix(prob, nrow(data), length(selected), dimnames = list(NULL, selected))
        .ecospat.ccv.weighted(prob, w, rounded = FALSE)
      }
      values <- matrix(NA_real_, permutations, ncol(predictors))
      tryCatch({
        reference <- predict.ensemble(predictors)
        # Legacy order is repetition first, then predictor.
        for(r in seq_len(permutations)) for(v in seq_along(predictors)) {
          data <- predictors; data[[v]] <- data[[v]][sample.int(nrow(data))]
          values[r,v] <- tryCatch({
            shuffled <- predict.ensemble(data)
            1 - max(round(stats::cor(reference, shuffled, use = "pairwise.complete.obs"), 6), 0, na.rm = TRUE)
          }, error = function(e) {
            warning("Native CCV ensemble importance unavailable in ", runs[j], ": ", conditionMessage(e)); NA_real_
          })
        }
        importance[,j] <- round(colMeans(values), 2)
      }, error = function(e) warning("Native CCV ensemble importance unavailable in ", runs[j], ": ", conditionMessage(e)))
    }
  }
  if(!any(is.finite(weights)))
    stop("Native CCV SDM ensemble failed: no eligible members in any calibration run")
  list(predictions = predictions, calibration = calibration, validation = validation,
    thresholds = thresholds, importance = importance, members = members,
    raw.weights = raw.weights, weights = weights, status = status,
    selection.dataset = dataset, partitions = partitions, response = response)
}

# GLM-specific entry point using the default SDM fitting settings.
.ecospat.ccv.glm <- function(response, predictors, partitions, metric, permutations) {
  .ecospat.ccv.sdm(response, predictors, partitions, metric, permutations, algorithm = "GLM")
}

#####################################################################
# Function for community cross-validation modelling and evaluation
#####################################################################
# Community cross-validation fits native species SDMs or bivariate ESMs
# and evaluates their assemblage predictions (Scherrer et al., 2018).

# The ecospat.CCV group contains four main function to

# a) create a cross-validation dataset to be used (ecospat.CCV.createDataSplitTable):
#    This function creates a DataSplitTable with calibration and evaluation data
#    either for cross-validation or repeated split sampling at the community level
#    (i.e., across all species)
#
# b) run the models for all individual species of the community (ecospat.CCV.modeling)
#    This function runs individual SDMs () and/or ESMs (Breiner et al. 2015) for all the species in a community
#    and returns their predictions (i.e., probabilities/habitat suitability) along with
#    a range of evaluation metrics for the models.
#
# c) evaluate the community predictions based on different thresholding techniques (ecospat.CCV.communityEvaluation.bin)
#    This function binarised the individual predictions and then stacks the binary maps. There are a range
#    of different binarisation methods available and the resulting species assemblages get evaluated 
#    by different community evaluation metrics
#
# d) evaluate the community predictions based directly on the probabilites (i.e., threshold indpendent) (ecospat.CCV.communityEvaluation.prob)
#    This function generates a number of community evaluation metrics directly based on the probability/habitat suitability
#    returned by the individual models.
#
#
#
# REFERENCES:
# Scherrer, D., D'Amen, M., Mateo, M.R.G., Fernandes, R.F. & Guisan , A. (2018) 
#   How to best threshold and validate stacked species assemblages? Community optimisation might hold the answer. 
#   Methods in Ecology and Evolution, 9(10): 2155-2166.
# Thuiller, W., Georges, D., Engler, R. & Breiner, F. (2016) 
#   biomod2: Ensemble Platform for Species Distribution Modeling.
# Breiner, F.T., Guisan, A., Bergamini, A. & Nobis, M.P. (2015) 
#   Overcoming limitations of modelling rare species by using ensembles of small models. 
#   Methods in Ecology and Evolution, 6, 1210-1218.
#
#
# Daniel Scherrer, University of Lausanne, daniel.j.a.scherrer@gmail.com, July 2018
##################################################################################################################




#####################################################
# a) ecospat.CCV.createDataSplitTable
#####################################################

#DESCRIPTION
# Creates a DataSplitTable with calibration and evaluation data
# either for cross-validation or repeated split sampling at the community level
# (i.e., across all species)


#FUNCTION'S ARGUMENTS
#NbSites              number of total sites available
#NbRunEval            number of cross-validation or split sample runs 
#DataSplit            proporation of sites used for model calibration 
#validation.method    the type of DataSplitTable that should be created. Must be either "cross-validation" or "split-sample".


#DETAILS


#VALUES
#DataSplitTable       a matrix with TRUE/FALSE for each model run (TRUE=Calibration point, FALSE=Evaluation point)


#AUTHORS
# Daniel Scherrer <daniel.j.a.scherrer@gmail.com>


#' @name ccv_create_data_split_table
#' @usage ccv_create_data_split_table(
#'   NbRunEval,
#'   DataSplit,
#'   validation.method,
#'   NbSites,
#'   sp.data = NULL,
#'   minNbPresences = NULL,
#'   minNbAbsences = NULL,
#'   maxNbTry = 1000
#' )
#'
#' ecospat.CCV.createDataSplitTable(
#'   NbRunEval,
#'   DataSplit,
#'   validation.method,
#'   NbSites,
#'   sp.data = NULL,
#'   minNbPresences = NULL,
#'   minNbAbsences = NULL,
#'   maxNbTry = 1000
#' )
#' @title Create Shared Community Cross-Validation Partitions
#' @description Creates shared calibration and evaluation site partitions for
#' community cross-validation (CCV), optionally accounting for species presence
#' and absence counts in the calibration subsets.
#' @param NbRunEval Positive integer number of calibration/evaluation runs.
#' @param DataSplit Target percentage of sites used for calibration, from
#'   50 to 100. Choose a percentage and number of runs that leave evaluation
#'   sites in each run (see Details).
#' @param validation.method Partition method: \code{"cross-validation"} or
#'   \code{"split-sample"}.
#' @param NbSites Number of sites; ignored when \code{sp.data} is supplied.
#' @param sp.data Optional data frame of complete numeric or logical 0/1
#'   responses, with sites in rows and distinctly named species in columns.
#' @param minNbPresences,minNbAbsences Minimum numbers of presences and
#'   absences, respectively, required for each species in every calibration
#'   subset. Both must be supplied and nonnegative when \code{sp.data} is supplied.
#' @param maxNbTry Maximum number of partition candidates considered when
#'   \code{sp.data} is supplied; must be positive and less than \eqn{10^9}.
#' @details The same site partition is used for all species in each run, so species
#' predictions can be evaluated together at the community level.
#'
#' \strong{Partition methods:}
#' \describe{
#'   \item{\code{"split-sample"}}{Independently samples
#'   \code{round(DataSplit * NbSites / 100)} calibration sites without
#'   replacement in each run; the remaining sites are used for evaluation.
#'   Evaluation subsets can overlap across runs. When \code{sp.data} is
#'   supplied, its number of rows replaces \code{NbSites}.}
#'   \item{\code{"cross-validation"}}{Randomly assigns sites to
#'   \code{NbRunEval} groups. Each run uses a rotating combination of
#'   \code{round(DataSplit * NbRunEval / 100)} groups for calibration and the
#'   remaining groups for evaluation. For example, five runs with
#'   \code{DataSplit = 80} use four groups for calibration and one for
#'   evaluation. Other settings may hold out more than one group per run.}
#' }
#' Rounding and group sizes can affect the realized calibration percentage.
#' In particular, even a percentage below 100 can result in no held-out
#' sites. Check that each run contains both calibration and evaluation
#' sites before passing the matrix to \code{\link{ccv_modeling}}.
#' The partitions are random rather than spatially defined. Use
#' \code{set.seed} before generating partitions for reproducibility.
#'
#' \strong{Optional species constraints:}
#' When \code{sp.data} is supplied, the function searches for a shared partition
#' that satisfies the minimum presence and absence counts for as many species
#' as possible in every calibration run. The first candidate with the highest
#' number of eligible species is retained. The search stops when all species
#' meet the constraints or \code{maxNbTry} is reached. Species not meeting
#' the constraints in the returned partition are reported.
#'
#' These constraints apply only to calibration data and do not guarantee
#' adequate presence or absence counts in the evaluation subsets. To align
#' them with the modeling requirements, use \code{minNbPredictors} times the
#' number of predictors for SDMs, or twice \code{minNbPredictors} for bivariate
#' ESMs. Final species eligibility is determined by
#' \code{\link{ccv_modeling}}.
#' @returns A logical matrix with sites in rows and runs in columns. \code{TRUE}
#' denotes calibration and \code{FALSE} evaluation. Rows follow input site
#' order. Without species constraints, columns are named \code{_allData_RUN1},
#' etc.; when \code{sp.data} is supplied, columns are unnamed and can be
#' named explicitly.
#'
#' The matrix can be supplied as \code{DataSplitTable} to
#' \code{\link{ccv_modeling}} to reuse the same partitions.
#' @seealso \code{\link{ccv_modeling}},
#' \code{\link{ccv_community_evaluation_bin}},
#' \code{\link{ccv_community_evaluation_prob}}
#' @author Daniel Scherrer, with contributions from Antoine Adde \email{antoine.adde@unil.ch}
#' and the ecospat contributors.
#' @examples set.seed(42)
#' folds <- ccv_create_data_split_table(
#'   NbRunEval = 2, DataSplit = 75, validation.method = "split-sample",
#'   NbSites = 40)
#'
#' # Calibration and evaluation site counts in each run.
#' colSums(folds)
#' colSums(!folds)
#' @export ecospat.CCV.createDataSplitTable
ecospat.CCV.createDataSplitTable <- function(NbRunEval, 
                                             DataSplit,
                                             validation.method,
                                             NbSites,
                                             sp.data=NULL,
                                             minNbPresences=NULL,
                                             minNbAbsences=NULL,
                                             maxNbTry=1000){
  
  #Check the input data
  stopifnot(DataSplit >= 50 & DataSplit <=100)
  stopifnot(NbRunEval>=0)
  stopifnot(validation.method %in% c("cross-validation", "split-sample"))
  if(is.null(sp.data)){
    stopifnot(NbSites>0)
  }else{
    stopifnot(!is.null(minNbPresences) & !is.null(minNbAbsences) & minNbPresences >= 0 & minNbAbsences >= 0 & maxNbTry>0 & maxNbTry < 1000000000)
    stopifnot(is.data.frame(sp.data))
  }
  
  
  
  #################################################
  ## Simple version without species data check ####
  #################################################
  
  if(is.null(sp.data)){
    #Create the empty table
    DataSplitTable <- matrix(data=FALSE, nrow=NbSites, ncol=NbRunEval)
    
    #Split-sample appraoch
    if(validation.method=="split-sample"){
      for(i in 1:NbRunEval){
        DataSplitTable[sample(1:NbSites,round(DataSplit/100*NbSites), replace=FALSE),i] <- TRUE
      }
    }
    #Cross-validation approach
    if(validation.method=="cross-validation"){
      grouper <- sample(rep(1:NbRunEval,each=ceiling(NbSites/NbRunEval)),NbSites, replace = FALSE)
      iner <- round(DataSplit*NbRunEval/100)
      for(i in 1:NbRunEval){
        DataSplitTable[which(grouper %in% ((i:(i+iner-1)%%NbRunEval)+1)),i] <- TRUE
      }
    }
    colnames(DataSplitTable) <- paste0("_allData_RUN",seq_len(ncol(DataSplitTable)))
    return(DataSplitTable)
  }
  
  #################################################
  ## Complex version with species data check     ##
  #################################################
  
  if(!is.null(sp.data)){
    
    #Create Species x Run matrix ################################################################################
    create.SpRunMatrix <- function(sp.data, 
                                   DataSplitTable){
      SpRunMatrix <- matrix(apply(DataSplitTable,2, function(x){colSums(x*sp.data)}),
                            nrow=ncol(sp.data), ncol=ncol(DataSplitTable),
                            dimnames=list(colnames(sp.data), colnames(DataSplitTable)))
    }
    
    Nb.sp.dropped <- dim(sp.data)[2]
    trys <- 1
    
    while(trys <= maxNbTry & Nb.sp.dropped > 0){
      #Create the empty table
      DataSplitTable <- matrix(data=FALSE, nrow=dim(sp.data)[1], ncol=NbRunEval)
      
      #Split-sample appraoch
      if(validation.method=="split-sample"){
        for(i in 1:NbRunEval){
          DataSplitTable[sample(1:dim(sp.data)[1],round(DataSplit/100*dim(sp.data)[1]), replace=FALSE),i] <- TRUE
        }
      }
      
      #Cross-validation approach
      if(validation.method=="cross-validation"){
        grouper <- sample(rep(1:NbRunEval,each=ceiling(dim(sp.data)[1]/NbRunEval)),dim(sp.data)[1], replace = FALSE)
        iner <- round(DataSplit*NbRunEval/100)
        for(i in 1:NbRunEval){
          DataSplitTable[which(grouper %in% ((i:(i+iner-1)%%NbRunEval)+1)),i] <- TRUE
        }
      }
      
      #SpRunMatrix
      SpRunMatrix <- create.SpRunMatrix(sp.data = sp.data, DataSplitTable = DataSplitTable)
      AbsRunMatrix <- create.SpRunMatrix(sp.data = 1-sp.data, DataSplitTable = DataSplitTable)
      
      #Check for the species
      sp.names.all <- rownames(SpRunMatrix)
      sp.names.ok <- intersect(names(which(apply(SpRunMatrix,1,min) >= minNbPresences)), names(which(apply(AbsRunMatrix,1,min) >= minNbAbsences)))
      sp.names.droped <- setdiff(sp.names.all, sp.names.ok)
      
      #Save the best DataSplitTable
      if(trys == 1 || length(sp.names.droped) < Nb.sp.dropped){
        DataSplitTable.final <- DataSplitTable
        Nb.sp.dropped <- length(sp.names.droped)
        sp.names.droped.best <- sp.names.droped
      }
      
      trys <- trys+1
    }
    if(length(sp.names.droped.best))
      message("The following species have insufficient calibration data in at least one run: ",
        paste(sp.names.droped.best, collapse=", "))
    return(DataSplitTable.final)
  }
}

#####################################################
# b) ecospat.CCV.modeling
#####################################################

#DESCRIPTION
# Creates probabilistic prediction for all species based on SDMs or ESMs 
# and returns their evaluation metrics and variable importances.


#FUNCTION'S ARGUMENTS
#sp.data              a binary matrix where the rows are sites and the columns are species (values 1,0)
# env.data Site-aligned predictor data frame; see ?ecospat.CCV.modeling for SDM/ESM requirements.
#xy                   2 comumn data.frame with X and Y coordinates of the sites (most be same coordinate system as env.data)
#DataSplitTable       a table providing TRUE/FALSE to indicate what points are used for calibration and evaluation. As returned by ecospat.CCV.createDataSplitTable().
#DataSplit            proporation of the data used for model calibration (only needed if no DataSplitTable provided)
#NbRunEval            number of cross-validatio/split sample runs (only needed if no DataSplitTable provided)
#minNbPredictors      minimum number of occurences [min(presences/Absences] per predicotors needed to calibrate the models
#validation.method    either "cross-validation" or "split-sample" used to validate the communtiy predictions (only needed if no DataSplitTable provided)
#models.sdm           native full-predictor SDM algorithms: 'GLM', 'GAM', 'RF' and 'GBM'
#models.esm           modeling techniques used for the ESMs
#modeling.options.sdm compatibility argument; native SDMs require NULL
# modeling.options.esm Compatibility argument; ESM fitting requires NULL.
#ensemble.metric      metrics used to create the ensemble models
#ESM                  either YES (ESMs allowed), NO (ESMs not allowed) or "ALL" (ESMs used in any case)
# parallel Native modeling requires FALSE; cpus is retained for compatibility.
#VarImport            number of permutation runs to evaluate variable importance
#modeling.id          name of the model


#DETAILS


#VALUES
#modelling.id                                             "character string" of the model name
#output.files                                             empty character vector (structural compatibility)
#speciesData.calibration                                  a 3-dimensional array of presence/absence data of all species for the calibration plots used for each run
#speciesData.evaluation                                   a 3-dimensional array of presence/absence data of all species for the evaluation plots used for each run
#speciesData.full                                         a matrix of presence/absence data of all species
#DataSplitTable                                           a matrix with TRUE/FALSE for each model run (TRUE=Calibration point, FALSE=Evaluation point)
# singleSpecies.ensembleEvaluationScore: KAPPA, TSS and AUC by modeled species and run.
#singleSpecies.ensembleVariableImportance                 a 3-dimensional array of single species variable importance for all predictors
#singleSpecies.calibrationSites.ensemblePredictions       a 3-dimensional array of the predictions for each species and run at the calibration sites
#singleSpecies.evaluationSites.ensemblePredictions        a 3-dimensional array of the predictions for each species and run at the evaluation sites


#AUTHORS
# Daniel Scherrer <daniel.j.a.scherrer@gmail.com> with the updates from Flavien Collart and Olivier Broennimann


#REFERENCES
# Scherrer, D., D'Amen, M., Mateo, M.R.G., Fernandes, R.F. & Guisan , A. (2018) 
#   How to best threshold and validate stacked species assemblages? Community optimisation might hold the answer. 
#   Methods in Ecology and Evolution, 9(10): 2155-2166.
# Thuiller, W., Georges, D., Engler, R. & Breiner, F. (2016) 
#   biomod2: Ensemble Platform for Species Distribution Modeling.
# Breiner, F.T., Guisan, A., Bergamini, A. & Nobis, M.P. (2015) 
#   Overcoming limitations of modelling rare species by using ensembles of small models. 
#   Methods in Ecology and Evolution, 6, 1210-1218.


#SEE ALSO
# ecospat.CCV.createDataSplitTable, ecospat.CCV.communityEvaluation.bin, ecospat.CCV.communityEvaluation.prob


# Complete binary observations are required; no response imputation is defined.
.ecospat.ccv.complete.binary <- function(x) {
  x <- as.matrix(x)
  (is.numeric(x) || is.logical(x)) && !anyNA(x) && all(x %in% 0:1)
}

#' @name ccv_modeling
#' @usage ccv_modeling(
#'   sp.data,
#'   env.data,
#'   xy,
#'   DataSplitTable = NULL,
#'   DataSplit = 70,
#'   NbRunEval = 25,
#'   minNbPredictors = 5,
#'   validation.method = "cross-validation",
#'   models.sdm = c("GLM", "RF"),
#'   models.esm = "GLM",
#'   modeling.options.sdm = NULL,
#'   modeling.options.esm = NULL,
#'   ensemble.metric = "AUC",
#'   ESM = "YES",
#'   parallel = FALSE,
#'   cpus = 4,
#'   VarImport = 10,
#'   modeling.id = as.character(format(Sys.time(), "\%s"))
#' )
#'
#' ecospat.CCV.modeling(
#'   sp.data,
#'   env.data,
#'   xy,
#'   DataSplitTable = NULL,
#'   DataSplit = 70,
#'   NbRunEval = 25,
#'   minNbPredictors = 5,
#'   validation.method = "cross-validation",
#'   models.sdm = c("GLM", "RF"),
#'   models.esm = "GLM",
#'   modeling.options.sdm = NULL,
#'   modeling.options.esm = NULL,
#'   ensemble.metric = "AUC",
#'   ESM = "YES",
#'   parallel = FALSE,
#'   cpus = 4,
#'   VarImport = 10,
#'   modeling.id = as.character(format(Sys.time(), "\%s"))
#' )
#' @title Species Modeling for Community Cross-Validation
#' @description Fits species distribution models (SDMs) or ensembles of bivariate
#' small models (ESMs) for community cross-validation (CCV), using shared
#' calibration and evaluation sites for all species. In hybrid mode, the modeling
#' approach is selected separately for each species according to data availability.
#' @param sp.data Data frame of complete numeric or logical 0/1 responses, with sites in rows and distinctly named species in columns. Species names must remain unique after underscores are replaced by dots.
#' @param env.data Data frame of complete predictors with rows in the same site order as \code{sp.data}. SDMs accept finite numeric and factor predictors; ESMs require at least two finite numeric predictors.
#' @param xy Two-column coordinate data frame, with rows in the same site order as \code{sp.data}.
#' @param DataSplitTable Logical matrix with sites in rows and runs in columns, shared by all species. Rows must follow the order of the responses and predictors. \code{TRUE} denotes calibration and \code{FALSE} evaluation; both subsets must be nonempty in each run. When supplied, its columns determine the number of runs.
#' @param DataSplit,NbRunEval,validation.method Calibration percentage, number of runs and partition method used when \code{DataSplitTable} is \code{NULL}; see \code{\link{ccv_create_data_split_table}}.
#' @param minNbPredictors Minimum number of presences and minimum number of absences per predictor in each calibration subset; must exceed one. Multiply this count by the total number of predictors for SDMs and by two for ESMs. For example, with five predictors and \code{minNbPredictors = 5}, an SDM requires at least 25 presences and 25 absences in each calibration run, whereas a bivariate ESM requires at least 10 of each.
#' @param models.sdm One or more distinct full-predictor algorithms: \code{"GLM"}, \code{"GAM"}, \code{"RF"} or \code{"GBM"}. Multiple algorithms form a weighted SDM ensemble.
#' @param models.esm One or more bivariate ESM algorithms chosen from \code{"GLM"}, \code{"GAM"}, \code{"RF"} and \code{"GBM"}.
#' @param modeling.options.sdm,modeling.options.esm Must be \code{NULL}; fitting settings are specified in Details.
#' @param ensemble.metric Ensemble weighting metric: \code{"AUC"}, \code{"KAPPA"} or \code{"TSS"}. Values are case-sensitive.
#' @param ESM \code{"NO"}: SDMs only. \code{"ALL"}: ESMs only. \code{"YES"}: SDMs for eligible species and ESMs for species meeting only the ESM requirements. Each species uses the same model type across runs; species ineligible for the selected mode are excluded.
#' @param parallel,cpus \code{parallel} must be \code{FALSE}. \code{cpus} must be at least one and does not control sequential fitting.
#' @param VarImport Nonnegative integer number of permutations for SDM variable importance; \code{0} disables this calculation. ESM contributions are weight-based and do not depend on this argument.
#' @param modeling.id Result identifier; defaults to a timestamp. It does not select an output directory.
#' @details All species use the same site partitions. Species must satisfy both presence
#' and absence requirements in every calibration run. Excluded species remain
#' in \code{speciesData.full}, but not in the modeled-species arrays. Supply at
#' least one SDM algorithm for \code{ESM = "NO"} or \code{"YES"}.
#'
#' Both SDMs and ESMs use the fixed fitting settings described below or in
#' \code{\link{esm_modeling}}. RF requires \pkg{randomForest}; GBM
#' requires \pkg{gbm} version 2.3.0 or later. Use \code{set.seed} before
#' partition generation and modeling for reproducibility.
#'
#' For multialgorithm SDMs, scores and weights are rounded before normalization.
#' At each site, the ensemble averages finite predictions from selected
#' positive-weight members, renormalizing their weights to sum to one.
#' If no member is available, the prediction is \code{NA}. Standalone SDMs
#' require complete prediction vectors; multialgorithm SDMs can use partially
#' available member predictions. Finite predictions outside the valid probability range
#' are rejected rather than clipped. Ensemble construction fails if no models
#' are eligible. ESMs use their own selection, weighting and availability rules;
#' see \code{\link{esm_ensemble_modeling}}.
#'
#' Complete binary observations are required before partition generation and
#' eligibility checks. Community evaluations retain unavailable prediction sites
#' and mark undefined prediction-dependent measurements as \code{NA}.
#'
#' \strong{Evaluation and thresholds:} SDMs and ESMs use different procedures.
#' For SDMs, Kappa and TSS cutoffs are optimized separately on calibration
#' predictions using rounded prediction-range candidates and the median of tied
#' optimal cutoffs. The cutoffs are applied to held-out predictions, with values
#' strictly above the cutoff classified as present.
#'
#' Bivariate ESM members use their own metric-specific calibration cutoffs before
#' validation scoring. For algorithm-level and mixed ESM ensembles, per-run
#' validation uses the cutoff maximizing sensitivity plus specificity
#' (\code{MaxSens+Spec}); Kappa is calculated at this same cutoff, not at its
#' own optimum. ESM selection and weighting use validation scores; see
#' \code{\link{esm_ensemble_modeling}}.
#'
#' CCV returns per-run scores and disables automatic pooled ESM evaluation.
#' For the separate standalone ESM evaluation and training threshold procedures,
#' see \code{\link{esm_ensemble_evaluation}} and
#' \code{\link{esm_threshold}}.
#' @section Native full-predictor SDMs:
#'
#' SDMs use all supplied predictors. Numeric and factor predictors are supported;
#' bivariate ESMs require numeric predictors and use the fitting specifications in
#' \code{\link{esm_modeling}}.
#' \describe{
#' \item{GLM}{Binomial logit with an intercept, linear and squared terms for each
#' numeric predictor, and parametric factor terms. There are no interactions or
#' automatic model selection. Fits use \code{mustart = 0.5},
#' \code{epsilon = 1e-8} and at most 50 iterations.}
#' \item{GAM}{Binomial logit with additive thin-plate smooths for numeric predictors
#' (default \code{k = 10}) and parametric factor terms. Fits use
#' \code{mgcv::gam}, \code{method = "GCV.Cp"} (UBRE for binomial responses),
#' \code{optimizer = c("outer", "newton")}, \code{epsilon = 1e-6},
#' \code{maxit = 100} and \code{trace = FALSE}.}
#' \item{RF}{Two-class \pkg{randomForest} classification with 500 trees,
#' \code{mtry = 2} and \code{nodesize = 5}. Each tree draws a calibration-size
#' bootstrap sample with replacement, without class-specific sampling quotas.
#' SDM RF receives no prevalence or case weights, unlike ESM RF. Predictions are class-1 vote proportions.}
#' \item{GBM}{Bernoulli models with 2,500 trees, interaction depth 7,
#' shrinkage 0.001, minimum node size 5, bag fraction 0.5 and train fraction 1.
#' Three unstratified internal cross-validation folds select the minimum-deviance
#' tree count via \code{gbm.perf(method = "cv")}. Fitting uses one core and
#' \code{keep.data = FALSE}; prediction uses the selected tree count and
#' \code{type = "response"}.}
#' }
#' For GLM, GAM and GBM, weights are computed from the complete species response
#' before partitioning. Majority-class observations have weight 1; minority-class
#' observations have weight \code{round(n_majority / n_minority)}. Balanced classes
#' have weight 1. This differs from ESM target-prevalence weighting. SDM prediction
#' probabilities are multiplied by 1,000 and rounded before evaluation and assembly.
#' @section Variable contributions:
#'
#' For SDMs, permutation importance is calculated separately for each predictor
#' and run. It measures the change in predictions after permuting the predictor,
#' using one minus the Pearson correlation between the original and permuted
#' predictions (negative correlations are set to zero), averaged over \code{VarImport} permutations. Values
#' are unavailable when \code{VarImport = 0}.
#'
#' For ESMs, contribution is calculated from the difference between the mean
#' weight of bivariate members containing a predictor and the mean weight of all
#' members. Contributions are then rescaled between 0 and 1 across predictors.
#' Weights represent performance across runs, so the same contributions are
#' returned for each run. Genuinely threshold-excluded members contribute zero
#' weight, whereas unavailable weights or undefined normalization (e.g., all
#' contributions are equal) yield \code{NA} contributions.
#'
#' SDM permutation importance and ESM weight-based contributions measure
#' different quantities and should not be interpreted as directly comparable.
#' @returns A list with twelve fields, containing predictions, observations and evaluations
#' for community analyses rather than fitted model objects for spatial projection.
#' The fields are returned in the following order:
#' \item{modeling.id}{The modeling identifier.}
#' \item{output.files}{Empty character vector retained for structural compatibility.}
#' \item{speciesData.calibration, speciesData.evaluation}{Compact response arrays:
#' modeled species by subset position by run.}
#' \item{speciesData.full}{Site-by-species responses after name normalization,
#' including excluded species.}
#' \item{DataSplitTable}{The shared logical calibration matrix.}
#' \item{singleSpecies.ensembleEvaluationScore}{Array of held-out scores:
#' metric (KAPPA, TSS, AUC) by modeled species by run.}
#' \item{singleSpecies.ensembleVariableImportance}{Array of variable
#' contributions: predictor by modeled species by run. See Variable contributions
#' for the distinction between SDM and ESM measures.}
#' \item{singleSpecies.calibrationSites.ensemblePredictions,
#' singleSpecies.evaluationSites.ensemblePredictions}{Compact prediction arrays
#' on the rounded 0--1000 scale, with the same axes as the compact response arrays.}
#' \item{allSites.averagePredictions.cali, allSites.averagePredictions.eval}{Site-by-full-species
#' matrices averaging available run predictions for each subset. Unavailable
#' averages can be \code{NaN}.}
#' Subset positions in the compact arrays correspond to \code{which(DataSplitTable[, run])} for
#' calibration and its complement for evaluation, with trailing \code{NA} padding
#' when run sizes differ. Run labels are \code{1}, \code{2}, etc. The result is used
#' by \code{\link{ccv_community_evaluation_bin}} and
#' \code{\link{ccv_community_evaluation_prob}}.
#' @section Files and side effects:
#'
#' Returns results in memory without creating files or directories or changing
#' the working directory. Use \code{saveRDS} and \code{readRDS} to save and restore
#' the result for subsequent community evaluation.
#' @references Scherrer, D. et al. (2018). How to best threshold and validate stacked
#' species assemblages? Community optimisation might hold the answer.
#' \emph{Methods in Ecology and Evolution}, 9, 2155--2166.
#' @seealso \code{\link{ccv_create_data_split_table}},
#' \code{\link{ccv_community_evaluation_bin}},
#' \code{\link{ccv_community_evaluation_prob}}
#' @author Daniel Scherrer, with contributions from Flavien Collart, Olivier Broennimann, Antoine Adde \email{antoine.adde@unil.ch}
#' and the ecospat contributors.
#' @examples data("ecospat_test_data", package = "ecospat")
#' set.seed(42)
#' sites <- sample(seq_len(nrow(ecospat_test_data)), size = 96)
#' species <- ecospat_test_data[sites,
#'   c("Agrostis_capillaris", "Leontodon_hispidus_sl")]
#' predictors <- ecospat_test_data[sites, c("ddeg", "mind")]
#' coordinates <- ecospat_test_data[sites, c("long", "lat")]
#' print(table(rowSums(species)))
#'
#' # Use the same calibration sites for both species.
#' folds <- ccv_create_data_split_table(NbRunEval = 1, DataSplit = 75,
#'   validation.method = "split-sample", NbSites = nrow(species),
#'   sp.data = species, minNbPresences = 8, minNbAbsences = 8)
#' colnames(folds) <- "_allData_RUN1"
#' fit <- ccv_modeling(sp.data = species, env.data = predictors,
#'   xy = coordinates, DataSplitTable = folds, minNbPredictors = 2,
#'   ESM = "NO", models.sdm = "GLM", VarImport = 0, modeling.id = "native-glm")
#' binary <- ccv_community_evaluation_bin(fit, thresholds = "FIXED")
#' probabilistic <- ccv_community_evaluation_prob(fit,
#'   community.metrics = "SR.deviation")
#' # Species-level evaluation and community-level results at held-out sites.
#' print(fit$singleSpecies.ensembleEvaluationScore[, , 1])
#' head(binary$CommunityEvaluationMetrics.EvaluationSites[!folds[, 1], "FIXED", , 1])
#' head(probabilistic$CommunityEvaluationMetrics.EvaluationSites[!folds[, 1], , 1])
#' @export ecospat.CCV.modeling
ecospat.CCV.modeling <- function(sp.data, 
                                 env.data, 
                                 xy,
                                 DataSplitTable=NULL,
                                 DataSplit = 70, 
                                 NbRunEval = 25,
                                 minNbPredictors =5,
                                 validation.method = "cross-validation",
                                 models.sdm = c("GLM","RF"), 
                                 models.esm = "GLM", 
                                 modeling.options.sdm = NULL, 
                                 modeling.options.esm = NULL, 
                                 ensemble.metric = "AUC", 
                                 ESM = "YES",
                                 parallel = FALSE, 
                                 cpus = 4,
                                 VarImport = 10,
                                 modeling.id = as.character(format(Sys.time(), '%s'))){
  if(!.ecospat.ccv.complete.binary(sp.data))
    stop("CCV modeling requires complete binary response data (0/1; no missing responses)")
  
  #Checking all the input data
  stopifnot(dim(sp.data)[1]==dim(xy)[1])
  stopifnot(dim(env.data)[1]==dim(xy)[1] | 
            inherits(env.data,"SpatRaster"))
  stopifnot(dim(DataSplitTable)[1]==dim(xy)[1] | is.null(DataSplitTable))
  stopifnot(DataSplit >= 50 & DataSplit <=100)
  stopifnot(NbRunEval>=0)
  stopifnot(minNbPredictors>1)
  stopifnot(validation.method %in% c("cross-validation", "split-sample"))
  if(any(!models.sdm %in% c("GLM", "GAM", "RF", "GBM")))
    stop("Unsupported CCV SDM algorithm(s): ", paste(models.sdm[!models.sdm %in% c("GLM", "GAM", "RF", "GBM")], collapse = ", "),
         "; supported native SDM algorithms are GLM, GAM, RF and GBM")
  stopifnot(models.esm %in% c('GLM','GBM','GAM','CTA','ANN','SRE','FDA','MARS','RF','MAXENT','MAXNET'))
  stopifnot(ensemble.metric %in% c("AUC","TSS","KAPPA") & length(ensemble.metric)==1)
  stopifnot(ESM %in% c("YES","NO","ALL"))
  stopifnot(is.logical(parallel))
  stopifnot(cpus>=1)
  stopifnot(is.numeric(VarImport))
  
  if(ESM != "ALL" && !length(models.sdm))
    stop("Native CCV SDM requires at least one algorithm: GLM, GAM, RF or GBM")
  if(ESM != "ALL" && anyDuplicated(models.sdm))
    stop("Native CCV SDM algorithms must be unique")
  if(ESM != "ALL" &&
     (parallel || !is.null(modeling.options.sdm)))
    stop("Native CCV SDM ", models.sdm, " supports sequential default options only")

  #Create the variables for individual model evaluation and assembly
  eval.metrics.esm=c('KAPPA', 'TSS', 'AUC')
  eval.metrics.names= c('KAPPA', 'TSS', 'AUC')
  ensemble.metric.esm <- ensemble.metric
  if(inherits(env.data,"SpatRaster")){
    NbPredictors <- dim(env.data)[3]
    NamesPredictors <- names(env.data)
  }else{
    NbPredictors <- dim(env.data)[2]
    NamesPredictors <- colnames(env.data)
  }
  #Adjust species names to have dots
  colnames(sp.data) <- gsub("_",".", colnames(sp.data))
  
  #############################################################################################################
  #SUBFUNCTIONS################################################################################################
  #############################################################################################################
  
  #Create Species x Run matrix ################################################################################
  create.SpRunMatrix <- function(sp.data, 
                                 DataSplitTable){
    SpRunMatrix <- matrix(apply(DataSplitTable,2, function(x){colSums(x*sp.data)}),
                          nrow=ncol(sp.data), ncol=ncol(DataSplitTable),
                          dimnames=list(colnames(sp.data), colnames(DataSplitTable)))
  }
  
  #Get the variable contribution form the ESM models
  get.ESMvariableContribution <- function(output_EF, output, NamesPredictors){
    
    #Dataframe to save the variable contribution
    Variable.Contribution <- rep(NA_real_, times=length(NamesPredictors))
    names(Variable.Contribution)<- NamesPredictors
    
    if(any(!is.finite(output_EF$weights))) return(Variable.Contribution)

    #Calculating the contribution for each predictor
    for(v in NamesPredictors){
      cb1<-rep(output$pairs[1,],each=length(output$models))
      cb2<-rep(output$pairs[2,],each=length(output$models))
      pos<-c(which(cb1==v),which(cb2==v))
      Variable.Contribution[which(NamesPredictors==v)]<-mean(output_EF$weights[pos])-mean(output_EF$weights)
    }
    
    #Returning the output
    span <- max(Variable.Contribution) - min(Variable.Contribution)
    if(any(!is.finite(Variable.Contribution)) || !is.finite(span) || span == 0){
      Variable.Contribution[] <- NA_real_
      return(Variable.Contribution)
    }
    return((Variable.Contribution-min(Variable.Contribution))/span)
  }
  
  ##############################################################################################################
  ##############################################################################################################
  ##############################################################################################################
  
  #Creating the calibration and evaluation data (if not provided)
  if(is.null(DataSplitTable)){
    DataSplitTable <- ecospat.CCV.createDataSplitTable(NbSites = dim(xy)[1], NbRunEval = NbRunEval, DataSplit = DataSplit, validation.method = validation.method)
  }else{
    NbRunEval <- dim(DataSplitTable)[2]
  }
  
  #Creating a speciesxrun matrix
  SpRunMatrix <- create.SpRunMatrix(sp.data = sp.data, DataSplitTable = DataSplitTable)
  AbsRunMatrix <- create.SpRunMatrix(sp.data = 1-sp.data, DataSplitTable = DataSplitTable)
  
  #Running the SDMs for the species
  
  #Running the stuff with NO ESMs###############################################################################
  if(ESM=="NO"){
    
    #Selecting the species than can be run (enough data)
    sp.names.all <- rownames(SpRunMatrix)
    sp.names.ok <- intersect(names(which(apply(SpRunMatrix,1,min) >= minNbPredictors*NbPredictors)), names(which(apply(AbsRunMatrix,1,min) >= minNbPredictors*NbPredictors)))
    sp.names.droped <- setdiff(sp.names.all, sp.names.ok) 
    if(length(sp.names.droped))
      message("The following species will not be modelled due to insufficient calibration data: ",
        paste(sp.names.droped, collapse=", "))
    
    #Creating the speciesData.calibration and speciesData.evaluation
    speciesData.calibration <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(DataSplitTable)),  NbRunEval), dimnames=list(sp.names.ok, paste("c",1:max(colSums(DataSplitTable)),sep="_"), 1:NbRunEval))
    speciesData.evaluation <- singleSpecies.evaluationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(!DataSplitTable)), NbRunEval), dimnames=list(sp.names.ok, paste("e",1:max(colSums(!DataSplitTable)),sep="_"), 1:NbRunEval))
    for(i in 1:NbRunEval){
      speciesData.calibration[,1:sum(DataSplitTable[,i]),i] <- t(sp.data[which(DataSplitTable[,i]), sp.names.ok])
      speciesData.evaluation[,1:sum(!DataSplitTable[,i]),i] <- t(sp.data[which(!DataSplitTable[,i]), sp.names.ok])
    }
    
    #Creating the arrays to save the results
    singleSpecies.ensembleEvaluationScore <- array(data=NA, dim=c(length(eval.metrics.names), length(sp.names.ok), NbRunEval), dimnames = list(eval.metrics.names,sp.names.ok,1:NbRunEval))
    singleSpecies.ensembleVariableImportance <- array(data=NA, dim=c(NbPredictors, length(sp.names.ok), NbRunEval), dimnames = list(NamesPredictors,sp.names.ok,1:NbRunEval))
    singleSpecies.calibrationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(DataSplitTable)),  NbRunEval), dimnames=list(sp.names.ok, paste("c",1:max(colSums(DataSplitTable)),sep="_"), 1:NbRunEval))
    singleSpecies.evaluationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(!DataSplitTable)), NbRunEval), dimnames=list(sp.names.ok, paste("e",1:max(colSums(!DataSplitTable)),sep="_"), 1:NbRunEval))
    
}
  
  #Running the stuff with ONLY ESMs #################################################################################################
  if(ESM=="ALL"){
    
    #Selecting the species than can be run (enough data)
    sp.names.all <- rownames(SpRunMatrix)
    sp.names.ok <- intersect(names(which(apply(SpRunMatrix,1,min) >= minNbPredictors*2)), names(which(apply(AbsRunMatrix,1,min) >= minNbPredictors*2)))
    sp.names.droped <- setdiff(sp.names.all, sp.names.ok) 
    if(length(sp.names.droped))
      message("The following species will not be modelled due to insufficient calibration data: ",
        paste(sp.names.droped, collapse=", "))
    
    #Creating the speciesData.calibration and speciesData.evaluation
    speciesData.calibration <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(DataSplitTable)),  NbRunEval), dimnames=list(sp.names.ok, paste("c",1:max(colSums(DataSplitTable)),sep="_"), 1:NbRunEval))
    speciesData.evaluation <- singleSpecies.evaluationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(!DataSplitTable)), NbRunEval), dimnames=list(sp.names.ok, paste("e",1:max(colSums(!DataSplitTable)),sep="_"), 1:NbRunEval))
    for(i in 1:NbRunEval){
      speciesData.calibration[,1:sum(DataSplitTable[,i]),i] <- t(sp.data[which(DataSplitTable[,i]), sp.names.ok])
      speciesData.evaluation[,1:sum(!DataSplitTable[,i]),i] <- t(sp.data[which(!DataSplitTable[,i]), sp.names.ok])
    }
    
    #Creating the arrays to save the results
    singleSpecies.ensembleEvaluationScore <- array(data=NA, dim=c(length(eval.metrics.names), length(sp.names.ok), NbRunEval), dimnames = list(eval.metrics.names,sp.names.ok,1:NbRunEval))
    singleSpecies.ensembleVariableImportance <- array(data=NA, dim=c(NbPredictors, length(sp.names.ok), NbRunEval), dimnames = list(NamesPredictors,sp.names.ok,1:NbRunEval))
    singleSpecies.calibrationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(DataSplitTable)),  NbRunEval), dimnames=list(sp.names.ok, paste("c",1:max(colSums(DataSplitTable)),sep="_"), 1:NbRunEval))
    singleSpecies.evaluationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(!DataSplitTable)), NbRunEval), dimnames=list(sp.names.ok, paste("e",1:max(colSums(!DataSplitTable)),sep="_"), 1:NbRunEval))
    
  }
  #Running the native SDMs and ESMs #################################################################################################
  if(ESM=="YES"){
    sp.names.esm.ok <- NULL
    
    #Selecting the species than can be run (enough data)
    sp.names.all <- rownames(SpRunMatrix)
    sp.names.bm.ok <- intersect(names(which(apply(SpRunMatrix,1, min) >= minNbPredictors*NbPredictors)), names(which(apply(AbsRunMatrix,1,min) >= minNbPredictors*NbPredictors)))
    sp.names.bm.droped <- setdiff(sp.names.all, sp.names.bm.ok)
    if(length(sp.names.bm.droped)>1){
      sp.names.esm.ok <- intersect(names(which(apply(SpRunMatrix[sp.names.bm.droped,,drop=FALSE],1,min) >= minNbPredictors*2)), names(which(apply(AbsRunMatrix[sp.names.bm.droped,,drop=FALSE],1,min) >= minNbPredictors*2)))
      sp.names.droped <- setdiff(sp.names.all, c(sp.names.bm.ok, sp.names.esm.ok))
      sp.names.ok <- sort(c(sp.names.bm.ok, sp.names.esm.ok))
    }else{
      if(length(sp.names.bm.droped==1)){
        if(min(SpRunMatrix[sp.names.bm.droped,]) >= minNbPredictors*2 & min(AbsRunMatrix[sp.names.bm.droped,,drop=FALSE])>= minNbPredictors*2)
          sp.names.esm.ok <- sp.names.bm.droped
        sp.names.ok <- sort(c(sp.names.bm.ok, sp.names.esm.ok))
      }else{
        sp.names.esm.ok <- NULL
        sp.names.ok <- sort(sp.names.bm.ok)
      }
    }
    
    
    if(length(sp.names.bm.ok))
      message("The following species will be run with native SDM models: ",
        paste(sp.names.bm.ok, collapse=", "))
    if(length(sp.names.esm.ok))
      message("The following species will be run with ESM models: ",
        paste(sp.names.esm.ok, collapse=", "))
    if(length(setdiff(sp.names.all, sp.names.ok)))
      message("The following species will not be modelled due to insufficient calibration data: ",
        paste(setdiff(sp.names.all, sp.names.ok), collapse=", "))

    #Creating the speciesData.calibration and speciesData.evaluation
    speciesData.calibration <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(DataSplitTable)),  NbRunEval), dimnames=list(sp.names.ok, paste("c",1:max(colSums(DataSplitTable)),sep="_"), 1:NbRunEval))
    speciesData.evaluation <- singleSpecies.evaluationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(!DataSplitTable)), NbRunEval), dimnames=list(sp.names.ok, paste("e",1:max(colSums(!DataSplitTable)),sep="_"), 1:NbRunEval))
    for(i in 1:NbRunEval){
      speciesData.calibration[,1:sum(DataSplitTable[,i]),i] <- t(sp.data[which(DataSplitTable[,i]), sp.names.ok])
      speciesData.evaluation[,1:sum(!DataSplitTable[,i]),i] <- t(sp.data[which(!DataSplitTable[,i]), sp.names.ok])
    }
    
    #Creating the arrays to save the results
    singleSpecies.ensembleEvaluationScore <- array(data=NA, dim=c(length(eval.metrics.names), length(sp.names.ok), NbRunEval), dimnames = list(eval.metrics.names,sp.names.ok,1:NbRunEval))
    singleSpecies.ensembleVariableImportance <- array(data=NA, dim=c(NbPredictors, length(sp.names.ok), NbRunEval), dimnames = list(NamesPredictors,sp.names.ok,1:NbRunEval))
    singleSpecies.calibrationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(DataSplitTable)),  NbRunEval), dimnames=list(sp.names.ok, paste("c",1:max(colSums(DataSplitTable)),sep="_"), 1:NbRunEval))
    singleSpecies.evaluationSites.ensemblePredictions <- array(data=NA, dim=c(length(sp.names.ok), max(colSums(!DataSplitTable)), NbRunEval), dimnames=list(sp.names.ok, paste("e",1:max(colSums(!DataSplitTable)),sep="_"), 1:NbRunEval))
    
  }
  # Validate native ESM choices before fitting any SDM in a hybrid community.
  if(ESM %in% c("ALL", "YES")){
    native.species <- if(ESM == "ALL") sp.names.ok else sp.names.esm.ok
    if(parallel || ((ESM == "ALL" || length(native.species) > 0L) &&
       (!length(models.esm) || anyNA(models.esm) || anyDuplicated(models.esm) ||
        !all(models.esm %in% c("GLM", "GAM", "RF", "GBM"))))){
      stop("CCV native ESM supports sequential native GLM, GAM, RF and GBM only")
    }
  }
  # Both SDM-only and hybrid SDM species share the same full-predictor SDM adapter.
  if(ESM %in% c("NO", "YES")){
    sdm.species <- if(ESM == "NO") sp.names.ok else sp.names.bm.ok
    for(i in sdm.species){
      output <- if(length(models.sdm) == 1L)
        .ecospat.ccv.sdm(as.numeric(sp.data[,i]), env.data,
          DataSplitTable, ensemble.metric, VarImport, algorithm = models.sdm) else
        .ecospat.ccv.sdm.ensemble(as.numeric(sp.data[,i]), env.data,
          DataSplitTable, ensemble.metric, VarImport, algorithms = models.sdm)
      singleSpecies.ensembleEvaluationScore[,i,] <- output$validation
      singleSpecies.ensembleVariableImportance[,i,] <- output$importance
      for(l in seq_len(NbRunEval)){
        singleSpecies.calibrationSites.ensemblePredictions[i,seq_len(sum(DataSplitTable[,l])),l] <- output$predictions[DataSplitTable[,l],l]
        singleSpecies.evaluationSites.ensemblePredictions[i,seq_len(sum(!DataSplitTable[,l])),l] <- output$predictions[!DataSplitTable[,l],l]
      }
    }
  }

  # Shared native ESM adapter for ALL and hybrid ESM species.
  if(ESM %in% c("ALL", "YES")){
    native.metric <- if(ensemble.metric.esm == "KAPPA") "Kappa" else ensemble.metric.esm
    for(i in native.species){
      output <- ecospat.ESM.Modeling(
        data = list(response = as.numeric(sp.data[,i]), predictors = env.data, species = i),
        DataSplitTable = DataSplitTable, weighting.score = native.metric,
        models = models.esm, Prevalence = NULL, modeling.id = "ccv",
        models.options = modeling.options.esm, parallel = FALSE)
      output_EF <- ecospat.ESM.EnsembleModeling(output,
        weighting.score = native.metric, models = models.esm, pooled.evaluation = FALSE)
      # Historical contributions pool bivariate weights, in pair-major order.
      contribution.output <- output_EF
      contribution.keys <- as.vector(outer(models.esm, colnames(output$pairs),
        function(algorithm, pair) paste0(algorithm, ".ESM.BIOMOD.", pair)))
      contribution.output$weights <- output_EF$weights[contribution.keys]
      # Only evaluated threshold exclusions with a usable Full diagnostic are zeros.
      evaluations <- output_EF$bivariate.evaluations
      for(k in which(!contribution.keys %in% names(output_EF$weights))){
        pair <- rep(colnames(output$pairs), each=length(models.esm))[k]
        algorithm <- rep(models.esm, times=ncol(output$pairs))[k]
        if(is.null(evaluations)) next
        scores <- evaluations[evaluations$pair.id == pair, , drop=FALSE]
        if("algorithm" %in% names(scores))
          scores <- scores[scores$algorithm == algorithm, , drop=FALSE]
        full <- scores$calibration[scores$RUN == "Full"]
        validation <- scores$validation[scores$RUN != "Full"]
        if(length(full) == 1L && is.finite(full) && any(is.finite(validation))){
          weight <- round(mean(validation[is.finite(validation)]), 4)
          cutoff <- if(native.metric == "AUC") 0.5 else 0
          if(weight <= cutoff || weight <= 0) contribution.output$weights[k] <- 0
        }
      }
      singleSpecies.ensembleVariableImportance[,i,] <- round(
        get.ESMvariableContribution(contribution.output, output, NamesPredictors), 2)
      technique <- if(length(models.esm) > 1L) "EF" else models.esm
      for(l in seq_len(NbRunEval)){
        run <- paste0("RUN", l)
        score <- output_EF$ESM.evaluations[output_EF$ESM.evaluations$RUN == run &
                                         output_EF$ESM.evaluations$technique == technique,
                                         c("Kappa", "TSS", "AUC"), drop = FALSE]
        singleSpecies.ensembleEvaluationScore[,i,l] <- as.numeric(score[1,])
        prediction <- output_EF$ESM.fit[[paste0(run, "_", technique, "_ESM")]]
        singleSpecies.calibrationSites.ensemblePredictions[i,seq_len(sum(DataSplitTable[,l])),l] <- prediction[DataSplitTable[,l]]
        singleSpecies.evaluationSites.ensemblePredictions[i,seq_len(sum(!DataSplitTable[,l])),l] <- prediction[!DataSplitTable[,l]]
      }
    }
  }
  
  #Creating the average probability predictions for each site  ############################################################################
  all.predictions.caliSites <- array(data=NA, 
                                     dim=c(dim(sp.data),dim(DataSplitTable)[2]),
                                     dimnames=list(unlist(dimnames(sp.data)[1]),
                                                   unlist(dimnames(sp.data)[2]),
                                                   1:dim(DataSplitTable)[2]))
  all.predictions.evalSites <- array(data=NA, 
                                     dim=c(dim(sp.data),dim(DataSplitTable)[2]),
                                     dimnames=list(unlist(dimnames(sp.data)[1]),
                                                   unlist(dimnames(sp.data)[2]),
                                                   1:dim(DataSplitTable)[2]))
  
  #Extracting the data from the CCV.Modelling output
  for(i in 1:dim(DataSplitTable)[2]){
    all.predictions.caliSites[DataSplitTable[,i],dimnames(singleSpecies.calibrationSites.ensemblePredictions)[[1]],i] <- aperm(singleSpecies.calibrationSites.ensemblePredictions[,seq_len(sum(DataSplitTable[,i])),i,drop=FALSE], c(2,1,3))
    all.predictions.evalSites[!DataSplitTable[,i],dimnames(singleSpecies.evaluationSites.ensemblePredictions)[[1]],i] <- aperm(singleSpecies.evaluationSites.ensemblePredictions[,seq_len(sum(!DataSplitTable[,i])),i,drop=FALSE], c(2,1,3))
  }
  
  #Making the average prediction per site
  allSites.averagePredictions.cali <- apply(all.predictions.caliSites, 1:2, mean, na.rm = TRUE)
  allSites.averagePredictions.eval <- apply(all.predictions.evalSites, 1:2, mean, na.rm = TRUE)
  
  ccv.modeling.data <- list(modeling.id = modeling.id,
                            output.files = character(),
                            speciesData.calibration = speciesData.calibration,
                            speciesData.evaluation = speciesData.evaluation,
                            speciesData.full = sp.data,
                            DataSplitTable = DataSplitTable,
                            singleSpecies.ensembleEvaluationScore = singleSpecies.ensembleEvaluationScore,
                            singleSpecies.ensembleVariableImportance = singleSpecies.ensembleVariableImportance,
                            singleSpecies.calibrationSites.ensemblePredictions=singleSpecies.calibrationSites.ensemblePredictions,
                            singleSpecies.evaluationSites.ensemblePredictions=singleSpecies.evaluationSites.ensemblePredictions,
                            allSites.averagePredictions.cali=allSites.averagePredictions.cali,
                            allSites.averagePredictions.eval=allSites.averagePredictions.eval)
  return(ccv.modeling.data)
}


#####################################################
# c) ecospat.CCV.communityEvaluation.bin
#####################################################

#DESCRIPTION
# Evaluates the community predictions based on different thresholding techniques. 
# This function binarised the individual predictions and then stacks the binary maps. There are a range
# of different binarisation methods available and the resulting species assemblages get evaluated 
# by different community evaluation metrics


#FUNCTION'S ARGUMENTS
#ccv.modeling.data     an output from ecospat.CCV.modeling function
#thresholds            a selection of thresholding methods used for the community building (FIXED, MAX.KAPPA, MAX.ACCURACY, MAX.TSS, SENS_SPEC, MAX.ROC, OBS.PREVALENCE, AVG.PROBABILITY, MCE, PS_SDM, MEM)
# community.metrics: SR.deviation, community.overprediction, community.underprediction,
# community.accuracy, community.sensitivity, community.specificity, community.kappa,
# community.tss, Sorensen, Jaccard and Simpson.
#parallel              binary variable if parallel computing is allowed
#cpus                  if parallel true the number of cpus to use
#fix.threshold         if FIXED selected as threshold this is the value used
#MCE                   if MCE is selected as threshold this is the maximal commison error
#MEM                   if MEM is selected as threshold these are the SR predictions used


#DETAILS


#VALUES
#DataSplitTable                                           a matrix with TRUE/FALSE for each model run (TRUE=Calibration point, FALSE=Evaluation point)
#CommunityEvaluationMetrics.CalibrationSites              a 4-dimensional array containing the community evaluation metrics for the calibartion sites of each run (NA means that the site was used for evaluation)
#CommunityEvaluationMetrics.EvaluationSites               a 4-dimensional array containing the community evaluation metrics for the evaluation sites of each run (NA means that the site was used for calibaration)
#PA.allSites                                              a 4-dimensional array of the binary prediction for all sites and runs under the different thresholding appraoches.



#AUTHORS
# Daniel Scherrer <daniel.j.a.scherrer@gmail.com>


#REFERENCES
# Scherrer, D., D'Amen, M., Mateo, M.R.G., Fernandes, R.F. & Guisan , A. (2018) 
#   How to best threshold and validate stacked species assemblages? Community optimisation might hold the answer. 
#   Methods in Ecology and Evolution, 9(10): 2155-2166.


#SEE ALSO
# ecospat.CCV.modelling


# Validate actual subset observations, excluding only structural padding.
.ecospat.ccv.check.observations <- function(data) {
  for(type in c("calibration", "evaluation")) {
    mask <- if(type == "calibration") data$DataSplitTable else !data$DataSplitTable
    x <- data[[paste0("speciesData.", type)]]
    for(run in seq_len(ncol(mask)))
      if(!.ecospat.ccv.complete.binary(x[,seq_len(sum(mask[,run])),run,drop=FALSE]))
        stop("Community evaluation requires complete binary observations in actual subset rows; missing responses have no defined policy")
  }
}

# Preserve species and site axes when extracting a compact CCV run.
.ecospat.ccv.site.species <- function(x, run) {
  t(matrix(x[,,run,drop=FALSE], nrow=dim(x)[1], ncol=dim(x)[2],
           dimnames=dimnames(x)[1:2]))
}

#' @name ccv_community_evaluation_bin
#' @usage ccv_community_evaluation_bin(
#'   ccv.modeling.data,
#'   thresholds = c("MAX.KAPPA", "MAX.ROC", "PS_SDM"),
#'   community.metrics = c("SR.deviation", "Sorensen"),
#'   parallel = FALSE,
#'   cpus = 4,
#'   fix.threshold = 0.5,
#'   MCE = 5,
#'   MEM = NULL
#' )
#'
#' ecospat.CCV.communityEvaluation.bin(
#'   ccv.modeling.data,
#'   thresholds = c("MAX.KAPPA", "MAX.ROC", "PS_SDM"),
#'   community.metrics = c("SR.deviation", "Sorensen"),
#'   parallel = FALSE,
#'   cpus = 4,
#'   fix.threshold = 0.5,
#'   MCE = 5,
#'   MEM = NULL
#' )
#' @title Evaluate Binary Community Predictions
#' @description Converts species-level probabilities from community
#' cross-validation (CCV) into presence--absence predictions and evaluates
#' species richness and composition at calibration and held-out sites.
#' @param ccv.modeling.data The result returned by \code{\link{ccv_modeling}()}.
#' @param thresholds One or more thresholding methods: a fixed cutoff
#' (\code{FIXED}); species-specific cutoffs (\code{MAX.KAPPA},
#' \code{MAX.ACCURACY}, \code{MAX.TSS}, \code{SENS_SPEC}, \code{MAX.ROC},
#' \code{OBS.PREVALENCE}, \code{AVG.PROBABILITY}, \code{MCE}); or site-specific
#' richness-based thresholds (\code{PS_SDM}, \code{MEM}). See Details.
#' @param community.metrics One or more of \code{SR.deviation}, \code{community.overprediction}, \code{community.underprediction}, \code{community.accuracy}, \code{community.sensitivity}, \code{community.specificity}, \code{community.kappa}, \code{community.tss}, \code{Sorensen}, \code{Jaccard}, \code{Simpson}.
#' @param parallel,cpus Whether to evaluate in parallel using the optional \pkg{snowfall} package, and the number of workers. Evaluation is sequential when \pkg{snowfall} is unavailable.
#' @param fix.threshold Probability cutoff strictly between 0 and 1 for \code{FIXED}; predictions equal to the cutoff are classified as present.
#' @param MCE Percentage strictly between 0 and 100 for the \code{MCE}
#' threshold. Sets the calibration sensitivity target to
#' \code{(100-MCE)/100}; for example, \code{MCE = 5} targets a sensitivity
#' of 0.95 (5\% omission).
#' @param MEM One predicted richness value per original site, in the same site
#' order as the modeling data; required for the \code{MEM} method. Richness
#' predictions should refer to the modeled species pool.
#' @details Probabilities stored on the 0--1000 scale by
#' \code{\link{ccv_modeling}} are divided by 1000 before thresholding.
#' Computations use the modeled species only, and the original site order is
#' reconstructed using \code{DataSplitTable}.
#'
#' \strong{Thresholding methods:}
#' \describe{
#'   \item{Fixed cutoff}{\code{FIXED} applies the same probability cutoff to all
#'   species, sites and runs.}
#'   \item{Species-specific cutoffs}{A cutoff is determined independently for each
#'   species and run using calibration data (via
#'   \code{PresenceAbsence::optimal.thresholds}). The same cutoff is applied to
#'   the corresponding evaluation predictions.}
#'   \item{Richness-based thresholds}{Species are ranked by their predicted
#'   probability at each site. \code{PS_SDM} uses the rounded sum of species
#'   probabilities as target richness, while \code{MEM} uses rounded supplied
#'   richness predictions. For \code{PS_SDM}, ties at the cutoff can result in
#'   more predicted presences than the target richness.}
#' }
#'
#' \strong{Unavailable data:} community metrics require a complete prediction
#' for the modeled species at a site. Missing or nonfinite predictions are not
#' treated as absences. \code{FIXED} retains the available species' binary
#' predictions; richness-based thresholds require complete rankings (and finite
#' supplied richness for \code{MEM}). Species-specific thresholds require
#' complete predictions for that species at its calibration sites; otherwise
#' its cutoff and binary predictions are unavailable for the run.
#'
#' Excluded species are not included in metric denominators and remain
#' \code{NA} in the full-species prediction array. Observed responses must
#' be complete numeric or logical 0/1 values; structural padding is ignored.
#' @section Community metrics:
#'
#' All metrics compare the observed and predicted communities of modeled species
#' at each site.
#' \describe{
#'   \item{\code{SR.deviation}}{Predicted minus observed species richness.
#'   Positive values indicate overprediction of richness.}
#'   \item{\code{community.overprediction}, \code{community.underprediction}}{
#'   False-positive rate among observed absences and false-negative rate among
#'   observed presences, respectively.}
#'   \item{\code{community.accuracy}, \code{community.sensitivity},
#'   \code{community.specificity}}{Proportion of correct classifications,
#'   correctly predicted presences and correctly predicted absences,
#'   respectively (each relative to the relevant set of species).}
#'   \item{\code{community.kappa}, \code{community.tss}}{Cohen's Kappa and the
#'   true skill statistic (sensitivity plus specificity minus one).}
#'   \item{\code{Sorensen}, \code{Jaccard}, \code{Simpson}}{Similarity of observed
#'   and predicted species assemblages. Simpson similarity is the number of
#'   shared species divided by the richness of the smaller assemblage.}
#' }
#' Rates with zero denominators and undefined Kappa or TSS return \code{NA}.
#' By convention, Sorensen and Jaccard equal one when both communities are empty;
#' Simpson equals one when either community is empty. Known empty communities are
#' distinct from sites with unavailable predictions.
#' @returns A list with four fields:
#' \item{DataSplitTable}{The shared calibration matrix.}
#' \item{CommunityEvaluationMetrics.CalibrationSites,
#' CommunityEvaluationMetrics.EvaluationSites}{Community scores by site, threshold,
#' requested metric and run. Values outside the corresponding subset are \code{NA}.}
#' \item{PA.allSites}{Binary predictions by full species, original site, threshold
#' and run. Species follow \code{speciesData.full}; run labels follow the compact
#' arrays. Unavailable predictions are \code{NA}.}
#' @section Files and side effects:
#' Returns results without creating files or
#' directories. Use \code{saveRDS} and \code{readRDS} for user-controlled saving.
#' @references Scherrer, D. et al. (2018). How to best threshold and validate stacked
#' species assemblages? Community optimisation might hold the answer.
#' \emph{Methods in Ecology and Evolution}, 9, 2155--2166.
#' @seealso \code{\link{ccv_modeling}},
#' \code{\link{ccv_community_evaluation_prob}}
#' @author Daniel Scherrer, with contributions from Antoine Adde \email{antoine.adde@unil.ch}
#' and the ecospat contributors.
#' @examples data("ecospat_test_data", package = "ecospat")
#' set.seed(42)
#' sites <- sample(seq_len(nrow(ecospat_test_data)), size = 96)
#' species <- ecospat_test_data[sites,
#'   c("Agrostis_capillaris", "Leontodon_hispidus_sl")]
#' predictors <- ecospat_test_data[sites, c("ddeg", "mind")]
#' coordinates <- ecospat_test_data[sites, c("long", "lat")]
#' print(table(rowSums(species)))
#'
#' # Use the same calibration sites for both species.
#' folds <- ccv_create_data_split_table(NbRunEval = 1, DataSplit = 75,
#'   validation.method = "split-sample", NbSites = nrow(species),
#'   sp.data = species, minNbPresences = 8, minNbAbsences = 8)
#' colnames(folds) <- "_allData_RUN1"
#' fit <- ccv_modeling(sp.data = species, env.data = predictors,
#'   xy = coordinates, DataSplitTable = folds, minNbPredictors = 2,
#'   ESM = "NO", models.sdm = "GLM", VarImport = 0, modeling.id = "native-glm")
#' evaluation <- ccv_community_evaluation_bin(fit,
#'   thresholds = "FIXED", community.metrics = c("SR.deviation", "Sorensen"))
#' # Richness deviation and Sorensen similarity at held-out sites.
#' head(evaluation$CommunityEvaluationMetrics.EvaluationSites[!folds[, 1],
#'   "FIXED", , 1])
#' @export ecospat.CCV.communityEvaluation.bin
ecospat.CCV.communityEvaluation.bin <- function(ccv.modeling.data,
                                                thresholds= c("MAX.KAPPA", "MAX.ROC","PS_SDM"),
                                                community.metrics=c("SR.deviation","Sorensen"),
                                                parallel=FALSE,
                                                cpus=4,
                                                fix.threshold=0.5,
                                                MCE=5,
                                                MEM=NULL){
  
  # Parallel community evaluation uses the optional snowfall package.
  
  #Checking all the input data
  stopifnot(names(ccv.modeling.data)==c("modeling.id",
                                        "output.files",
                                        "speciesData.calibration",
                                        "speciesData.evaluation",
                                        "speciesData.full",
                                        "DataSplitTable",
                                        "singleSpecies.ensembleEvaluationScore",
                                        "singleSpecies.ensembleVariableImportance",
                                        "singleSpecies.calibrationSites.ensemblePredictions",
                                        "singleSpecies.evaluationSites.ensemblePredictions",
                                        "allSites.averagePredictions.cali",
                                        "allSites.averagePredictions.eval"))
  .ecospat.ccv.check.observations(ccv.modeling.data)
  # Nonfinite predictions are unavailable, never presences or absences.
  for(field in c("singleSpecies.calibrationSites.ensemblePredictions",
                 "singleSpecies.evaluationSites.ensemblePredictions")) {
    p <- ccv.modeling.data[[field]]
    p[!is.finite(p)] <- NA_real_
    ccv.modeling.data[[field]] <- p
  }
  possible.thresholds <- c("FIXED", 
                           "MAX.KAPPA",
                           "MAX.ACCURACY",
                           "MAX.TSS",
                           "SENS_SPEC",
                           "MAX.ROC",
                           "OBS.PREVALENCE",
                           "AVG.PROBABILITY",
                           "MCE",
                           "PS_SDM",
                           "MEM")
  stopifnot(thresholds %in% possible.thresholds)
  stopifnot(community.metrics %in% c("SR.deviation",
                                     "community.overprediction",
                                     "community.underprediction",
                                     "community.accuracy",
                                     "community.sensitivity",
                                     "community.specificity",
                                     "community.kappa",
                                     "community.tss",
                                     "Sorensen",
                                     "Jaccard",
                                     "Simpson"))
  stopifnot(is.logical(parallel))
  stopifnot(cpus>=1)
  stopifnot(!("FIXED" %in% thresholds & (fix.threshold<=0 | fix.threshold>=1)))
  stopifnot(!("MCE" %in% thresholds & (MCE<=0 | MCE>=100)))
  stopifnot(!("MEM" %in% thresholds & length(MEM)!=dim(ccv.modeling.data$speciesData.full)[1])) 
  
  
  #############################################################################################################
  #SUBFUNCTIONS################################################################################################
  #############################################################################################################
  
  #Calculating the community evaluation metrics
  community.metrics.calculation <- function(errors, potential.community.metrics){
    temp.matrix <- matrix(data=NA_real_, nrow=1, ncol=length(potential.community.metrics))
    if(any(!is.finite(errors))) return(temp.matrix)
    a <- length(which(errors == 3)) #True Positives
    b <- length(which(errors == 2)) #False Positives
    c <- length(which(errors == 1)) #False Negatives
    d <- length(which(errors == 0)) #True Negatives
    n <- a+b+c+d
    
    #SR.deviance
    temp.matrix[1] <- b-c
    
    #Community.overprediction
    if(b==0 & d==0){
      temp.matrix[2] <- NA_real_
    }else{
      temp.matrix[2] <-  round(b/(b + d), digits=3)
    }
    
    #Community.underprediction
    if(a==0 & c==0){
      temp.matrix[3] <- NA_real_
    }else{
      temp.matrix[3] <- round(c/(a + c), digits=3)
    }
    
    #Community.accuracy
    if(n==0){
      temp.matrix[4] <- NA_real_
    }else{
      temp.matrix[4] <- round((a + d)/n, digits=3)
    }
    
    #Community.sensitivity
    if(a==0 & c==0){
      temp.matrix[5] <- NA_real_
    }else{
      temp.matrix[5] <- round(a/(a + c), digits=3)
    }
    
    #Community.specificity
    if(b==0 & d==0){
      temp.matrix[6] <- NA_real_
    }else{
      temp.matrix[6] <- round(d/(b + d), digits=3)
    }
    
    #community.kappa
    if(n==0){
      temp.matrix[7] <- NA_real_
    }else{
      temp.matrix[7] <- round((((a + d)/n) - (((a + c) * (a + b) + (b + d) * (d + c))/(n^2)))/(1 - (((a + c) * (a + b) + (b + d) * (d + c))/(n^2))), digits=3)
    }
    
    #community.tss
    temp.matrix[8] <- round(temp.matrix[5] + temp.matrix[6] - 1, digits=3)
    
    #Sorensen
    if(a==0 & b==0 & c==0){
      temp.matrix[9] <- 1
    }else{
      temp.matrix[9] <- round((2 * a)/(2 * a + b + c), digits=3)
    }
    
    #Jaccard
    if(a==0 & b==0 & c==0){
      temp.matrix[10] <- 1
    }else{
      temp.matrix[10] <- round(a/(a+b+c), digits=3)
    }
    
    #Simpson
    if((a==0 & b==0) | (a==0 & c==0)){
      temp.matrix[11] <- 1
    }else{
      temp.matrix[11] <- round(a/min(c(a+b,a+c)), digits=3)
    }
    
    temp.matrix[!is.finite(temp.matrix)] <- NA_real_
    return(temp.matrix)
  }
  
  #Community evaluation metrics calculation
  community.compairison <- function(sp.data.cali, sp.data.eval, PA.cali, PA.eval, community.metrics){
    
    #Naming the potential community evalutaion metrics
    potential.community.metrics <- c("SR.deviation",
                                     "community.overprediction",
                                     "community.underprediction",
                                     "community.accuracy",
                                     "community.sensitivity",
                                     "community.specificity",
                                     "community.kappa",
                                     "community.tss",
                                     "Sorensen",
                                     "Jaccard",
                                     "Simpson")
    #Arrays to save the metrics
    community.metrics.cali <- array(data=NA, 
                                    dim=c(dim(sp.data.cali)[1],length(potential.community.metrics)), 
                                    dimnames=list(unlist(dimnames(sp.data.cali)[1]),potential.community.metrics))
    community.metrics.eval <- array(data=NA, 
                                    dim=c(dim(sp.data.eval)[1],length(potential.community.metrics)), 
                                    dimnames=list(unlist(dimnames(sp.data.eval)[1]),potential.community.metrics))
    
    #Calculation of the error matrix [Congencenty table]
    error.matrix.cali <- 2 * PA.cali + sp.data.cali
    error.matrix.eval <- 2 * PA.eval + sp.data.eval
    
    #Calculating all the metrics and then selection of the ones desired for the output
    community.metrics.cali[,] <- t(apply(error.matrix.cali, 1, community.metrics.calculation, potential.community.metrics=potential.community.metrics))
    community.metrics.cali.selected <- community.metrics.cali[,community.metrics,drop=FALSE]
    community.metrics.eval[,] <- t(apply(error.matrix.eval, 1, community.metrics.calculation, potential.community.metrics=potential.community.metrics))
    community.metrics.eval.selected <- community.metrics.eval[,community.metrics,drop=FALSE]
    
    list(PA.cali = PA.cali, PA.eval = PA.eval,
         metrics.cali = community.metrics.cali.selected,
         metrics.eval = community.metrics.eval.selected)
  }
  
  
  #Calculating the community evaluations ######################################################################
  community.thresholding <- function(run, ccv.modeling.data, thresholds, community.metrics, fix.threshold, MCE, MEM){
    results <- list()
    
    #-------------------------------------------------
    #Thresholding by fixed threshold
    #-------------------------------------------------
    if("FIXED" %in% thresholds){
      #Converting probabilities to binary
      #Calibration data
      PA.FIXED.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.FIXED.cali[PA.FIXED.cali >= fix.threshold] <- 1
      PA.FIXED.cali[PA.FIXED.cali < fix.threshold] <- 0
      #Evaluation data
      PA.FIXED.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      PA.FIXED.eval[PA.FIXED.eval >= fix.threshold] <- 1
      PA.FIXED.eval[PA.FIXED.eval < fix.threshold] <- 0
      
      results[["FIXED"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.FIXED.cali,
                            PA.eval = PA.FIXED.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by Max Kappa
    #-------------------------------------------------
    if("MAX.KAPPA" %in% thresholds){
      PA.MAX.KAPPA.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.MAX.KAPPA.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      for(s in 1:dim(PA.MAX.KAPPA.cali)[2]){
        if(any(!is.finite(PA.MAX.KAPPA.cali[seq_len(sum(ccv.modeling.data$DataSplitTable[,run])),s]))){
          PA.MAX.KAPPA.cali[,s] <- NA
          PA.MAX.KAPPA.eval[,s] <- NA
        }else{
          MAX.KAPPA.threshold <- PresenceAbsence::optimal.thresholds(DATA=na.omit(data.frame(unlist(dimnames(PA.MAX.KAPPA.cali)[1]),
                                                                            .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run)[,s],
                                                                            .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)[,s]/1000)), 
                                                    threshold=101, opt.methods=4)[,2]
          PA.MAX.KAPPA.cali[PA.MAX.KAPPA.cali[,s] >= MAX.KAPPA.threshold,s] <- 1
          PA.MAX.KAPPA.cali[PA.MAX.KAPPA.cali[,s] <= MAX.KAPPA.threshold,s] <- 0
          PA.MAX.KAPPA.eval[PA.MAX.KAPPA.eval[,s] >= MAX.KAPPA.threshold,s] <- 1
          PA.MAX.KAPPA.eval[PA.MAX.KAPPA.eval[,s] <= MAX.KAPPA.threshold,s] <- 0
        }
      }
      results[["MAX.KAPPA"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.MAX.KAPPA.cali,
                            PA.eval = PA.MAX.KAPPA.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by Max Accuracy
    #-------------------------------------------------
    if("MAX.ACCURACY" %in% thresholds){
      PA.MAX.ACCURACY.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.MAX.ACCURACY.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      for(s in 1:dim(PA.MAX.ACCURACY.cali)[2]){
        if(any(!is.finite(PA.MAX.ACCURACY.cali[seq_len(sum(ccv.modeling.data$DataSplitTable[,run])),s]))){
          PA.MAX.ACCURACY.cali[,s] <- NA
          PA.MAX.ACCURACY.eval[,s] <- NA
        }else{
          MAX.ACCURACY.threshold <- PresenceAbsence::optimal.thresholds(DATA=na.omit(data.frame(unlist(dimnames(PA.MAX.ACCURACY.cali)[1]),
                                                                               .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run)[,s],
                                                                               .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)[,s]/1000)), 
                                                       threshold=101, opt.methods=5)[,2]
          PA.MAX.ACCURACY.cali[PA.MAX.ACCURACY.cali[,s] >= MAX.ACCURACY.threshold,s] <- 1
          PA.MAX.ACCURACY.cali[PA.MAX.ACCURACY.cali[,s] <= MAX.ACCURACY.threshold,s] <- 0
          PA.MAX.ACCURACY.eval[PA.MAX.ACCURACY.eval[,s] >= MAX.ACCURACY.threshold,s] <- 1
          PA.MAX.ACCURACY.eval[PA.MAX.ACCURACY.eval[,s] <= MAX.ACCURACY.threshold,s] <- 0
        }
      }
      results[["MAX.ACCURACY"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.MAX.ACCURACY.cali,
                            PA.eval = PA.MAX.ACCURACY.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by Max TSS
    #-------------------------------------------------
    if("MAX.TSS" %in% thresholds){
      PA.MAX.TSS.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.MAX.TSS.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      for(s in 1:dim(PA.MAX.TSS.cali)[2]){
        if(any(!is.finite(PA.MAX.TSS.cali[seq_len(sum(ccv.modeling.data$DataSplitTable[,run])),s]))){
          PA.MAX.TSS.cali[,s] <- NA
          PA.MAX.TSS.eval[,s] <- NA
        }else{
          MAX.TSS.threshold <- PresenceAbsence::optimal.thresholds(DATA=na.omit(data.frame(unlist(dimnames(PA.MAX.TSS.cali)[1]),
                                                                          .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run)[,s],
                                                                          .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)[,s]/1000)), 
                                                  threshold=101, opt.methods=3)[,2]
          PA.MAX.TSS.cali[PA.MAX.TSS.cali[,s] >= MAX.TSS.threshold,s] <- 1
          PA.MAX.TSS.cali[PA.MAX.TSS.cali[,s] <= MAX.TSS.threshold,s] <- 0
          PA.MAX.TSS.eval[PA.MAX.TSS.eval[,s] >= MAX.TSS.threshold,s] <- 1
          PA.MAX.TSS.eval[PA.MAX.TSS.eval[,s] <= MAX.TSS.threshold,s] <- 0
        }
      }
      results[["MAX.TSS"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.MAX.TSS.cali,
                            PA.eval = PA.MAX.TSS.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by SENS_SPEC
    #-------------------------------------------------
    if("SENS_SPEC" %in% thresholds){
      PA.SENS_SPEC.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.SENS_SPEC.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      for(s in 1:dim(PA.SENS_SPEC.cali)[2]){
        if(any(!is.finite(PA.SENS_SPEC.cali[seq_len(sum(ccv.modeling.data$DataSplitTable[,run])),s]))){
          PA.SENS_SPEC.cali[,s] <- NA
          PA.SENS_SPEC.eval[,s] <- NA
        }else{
          SENS_SPEC.threshold <- PresenceAbsence::optimal.thresholds(DATA=na.omit(data.frame(unlist(dimnames(PA.SENS_SPEC.cali)[1]),
                                                                            .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run)[,s],
                                                                            .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)[,s]/1000)), 
                                                    threshold=101, opt.methods=2)[,2]
          PA.SENS_SPEC.cali[PA.SENS_SPEC.cali[,s] >= SENS_SPEC.threshold,s] <- 1
          PA.SENS_SPEC.cali[PA.SENS_SPEC.cali[,s] <= SENS_SPEC.threshold,s] <- 0
          PA.SENS_SPEC.eval[PA.SENS_SPEC.eval[,s] >= SENS_SPEC.threshold,s] <- 1
          PA.SENS_SPEC.eval[PA.SENS_SPEC.eval[,s] <= SENS_SPEC.threshold,s] <- 0
        }
      }
      results[["SENS_SPEC"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.SENS_SPEC.cali,
                            PA.eval = PA.SENS_SPEC.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by Max ROC
    #-------------------------------------------------
    if("MAX.ROC" %in% thresholds){
      PA.MAX.ROC.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.MAX.ROC.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      for(s in 1:dim(PA.MAX.ROC.cali)[2]){
        if(any(!is.finite(PA.MAX.ROC.cali[seq_len(sum(ccv.modeling.data$DataSplitTable[,run])),s]))){
          PA.MAX.ROC.cali[,s] <- NA
          PA.MAX.ROC.eval[,s] <- NA
        }else{
          MAX.ROC.threshold <- PresenceAbsence::optimal.thresholds(DATA=na.omit(data.frame(unlist(dimnames(PA.MAX.ROC.cali)[1]),
                                                                          .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run)[,s],
                                                                          .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)[,s]/1000)), 
                                                  threshold=101, opt.methods=9)[,2]
          PA.MAX.ROC.cali[PA.MAX.ROC.cali[,s] >= MAX.ROC.threshold,s] <- 1
          PA.MAX.ROC.cali[PA.MAX.ROC.cali[,s] <= MAX.ROC.threshold,s] <- 0
          PA.MAX.ROC.eval[PA.MAX.ROC.eval[,s] >= MAX.ROC.threshold,s] <- 1
          PA.MAX.ROC.eval[PA.MAX.ROC.eval[,s] <= MAX.ROC.threshold,s] <- 0
        }
      }
      results[["MAX.ROC"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.MAX.ROC.cali,
                            PA.eval = PA.MAX.ROC.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by Observed Prevalence
    #-------------------------------------------------
    if("OBS.PREVALENCE" %in% thresholds){
      PA.OBS.PREVALENCE.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.OBS.PREVALENCE.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      for(s in 1:dim(PA.OBS.PREVALENCE.cali)[2]){
        if(any(!is.finite(PA.OBS.PREVALENCE.cali[seq_len(sum(ccv.modeling.data$DataSplitTable[,run])),s]))){
          PA.OBS.PREVALENCE.cali[,s] <- NA
          PA.OBS.PREVALENCE.eval[,s] <- NA
        }else{
          OBS.PREVALENCE.threshold <- PresenceAbsence::optimal.thresholds(DATA=na.omit(data.frame(unlist(dimnames(PA.OBS.PREVALENCE.cali)[1]),
                                                                                 .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run)[,s],
                                                                                 .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)[,s]/1000)), 
                                                         threshold=101, opt.methods=6)[,2]
          PA.OBS.PREVALENCE.cali[PA.OBS.PREVALENCE.cali[,s] >= OBS.PREVALENCE.threshold,s] <- 1
          PA.OBS.PREVALENCE.cali[PA.OBS.PREVALENCE.cali[,s] <= OBS.PREVALENCE.threshold,s] <- 0
          PA.OBS.PREVALENCE.eval[PA.OBS.PREVALENCE.eval[,s] >= OBS.PREVALENCE.threshold,s] <- 1
          PA.OBS.PREVALENCE.eval[PA.OBS.PREVALENCE.eval[,s] <= OBS.PREVALENCE.threshold,s] <- 0
        }
      }
      results[["OBS.PREVALENCE"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.OBS.PREVALENCE.cali,
                            PA.eval = PA.OBS.PREVALENCE.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by Avg Probability
    #-------------------------------------------------
    if("AVG.PROBABILITY" %in% thresholds){
      PA.AVG.PROBABILITY.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.AVG.PROBABILITY.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      for(s in 1:dim(PA.AVG.PROBABILITY.cali)[2]){
        if(any(!is.finite(PA.AVG.PROBABILITY.cali[seq_len(sum(ccv.modeling.data$DataSplitTable[,run])),s]))){
          PA.AVG.PROBABILITY.cali[,s] <- NA
          PA.AVG.PROBABILITY.eval[,s] <- NA
        }else{
          AVG.PROBABILITY.threshold <- PresenceAbsence::optimal.thresholds(DATA=na.omit(data.frame(unlist(dimnames(PA.AVG.PROBABILITY.cali)[1]),
                                                                                  .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run)[,s],
                                                                                  .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)[,s]/1000)), 
                                                          threshold=101, opt.methods=8)[,2]
          PA.AVG.PROBABILITY.cali[PA.AVG.PROBABILITY.cali[,s] >= AVG.PROBABILITY.threshold,s] <- 1
          PA.AVG.PROBABILITY.cali[PA.AVG.PROBABILITY.cali[,s] <= AVG.PROBABILITY.threshold,s] <- 0
          PA.AVG.PROBABILITY.eval[PA.AVG.PROBABILITY.eval[,s] >= AVG.PROBABILITY.threshold,s] <- 1
          PA.AVG.PROBABILITY.eval[PA.AVG.PROBABILITY.eval[,s] <= AVG.PROBABILITY.threshold,s] <- 0
        }
      }
      results[["AVG.PROBABILITY"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.AVG.PROBABILITY.cali,
                            PA.eval = PA.AVG.PROBABILITY.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by MCE
    #-------------------------------------------------
    if("MCE" %in% thresholds){
      PA.MCE.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.MCE.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      for(s in 1:dim(PA.MCE.cali)[2]){
        if(any(!is.finite(PA.MCE.cali[seq_len(sum(ccv.modeling.data$DataSplitTable[,run])),s]))){
          PA.MCE.cali[,s] <- NA
          PA.MCE.eval[,s] <- NA
        }else{
          MCE.threshold <- PresenceAbsence::optimal.thresholds(DATA=na.omit(data.frame(unlist(dimnames(PA.MCE.cali)[1]),
                                                                      .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run)[,s],
                                                                      .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)[,s]/1000)), 
                                              threshold=101, opt.methods=10, req.sens=(100-MCE)/100)[,2]
          PA.MCE.cali[PA.MCE.cali[,s] >= MCE.threshold,s] <- 1
          PA.MCE.cali[PA.MCE.cali[,s] <= MCE.threshold,s] <- 0
          PA.MCE.eval[PA.MCE.eval[,s] >= MCE.threshold,s] <- 1
          PA.MCE.eval[PA.MCE.eval[,s] <= MCE.threshold,s] <- 0
        }
      }
      results[["MCE"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.MCE.cali,
                            PA.eval = PA.MCE.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by PS_SDM
    #-------------------------------------------------
    if("PS_SDM" %in% thresholds){
      PA.PS_SDM.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.PS_SDM.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      #SR calculation
      SR.cali <- rowSums(PA.PS_SDM.cali, na.rm = TRUE)
      SR.eval <- rowSums(PA.PS_SDM.eval, na.rm = TRUE)
      for(p in 1:dim(PA.PS_SDM.cali)[1]){
        if(any(!is.finite(PA.PS_SDM.cali[p,]))) {
          PA.PS_SDM.cali[p,] <- NA_real_
          next
        }
        if(round(SR.cali[p])==0){
          PA.PS_SDM.cali[p,] <- 0
        }else{
          pS_SDM.threshold <- sort(PA.PS_SDM.cali[p,], decreasing = TRUE)[round(SR.cali[p])]
          PA.PS_SDM.cali[p,PA.PS_SDM.cali[p,]>=as.numeric(pS_SDM.threshold)] <- 1
          PA.PS_SDM.cali[p,PA.PS_SDM.cali[p,]<as.numeric(pS_SDM.threshold)] <- 0    
        }
      }
      for(p in 1:dim(PA.PS_SDM.eval)[1]){
        if(any(!is.finite(PA.PS_SDM.eval[p,]))) {
          PA.PS_SDM.eval[p,] <- NA_real_
          next
        }
        if(round(SR.eval[p])==0){
          PA.PS_SDM.eval[p,] <- 0
        }else{
          pS_SDM.threshold <- sort(PA.PS_SDM.eval[p,], decreasing = TRUE)[round(SR.eval[p])]
          PA.PS_SDM.eval[p,PA.PS_SDM.eval[p,]>=as.numeric(pS_SDM.threshold)] <- 1
          PA.PS_SDM.eval[p,PA.PS_SDM.eval[p,]<as.numeric(pS_SDM.threshold)] <- 0    
        }
      }
      results[["PS_SDM"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.PS_SDM.cali,
                            PA.eval = PA.PS_SDM.eval,
                            community.metrics = community.metrics)
    }
    
    #-------------------------------------------------
    #Thresholding by MEM
    #-------------------------------------------------
    if("MEM" %in% thresholds){
      PA.MEM.cali <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, run)/1000
      PA.MEM.eval <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, run)/1000
      #SR calculation
      SR.cali <- MEM[which(ccv.modeling.data$DataSplitTable[,run])]
      SR.eval <- MEM[which(!ccv.modeling.data$DataSplitTable[,run])]
      for(p in 1:length(SR.cali)){
        if(any(!is.finite(PA.MEM.cali[p,])) || !is.finite(SR.cali[p])) {
          PA.MEM.cali[p,] <- NA_real_
          next
        }
        if(round(SR.cali[p])==0){
          PA.MEM.cali[p,] <- 0
        }else{
          MEM.threshold <- sort(PA.MEM.cali[p,], decreasing = TRUE)[round(SR.cali[p])]
          PA.MEM.cali[p,PA.MEM.cali[p,]>=as.numeric(MEM.threshold)] <- 1
          PA.MEM.cali[p,PA.MEM.cali[p,]<=as.numeric(MEM.threshold)] <- 0    
        }
      }
      for(p in 1:length(SR.eval)){
        if(any(!is.finite(PA.MEM.eval[p,])) || !is.finite(SR.eval[p])) {
          PA.MEM.eval[p,] <- NA_real_
          next
        }
        if(round(SR.eval[p])==0){
          PA.MEM.eval[p,] <- 0
        }else{
          MEM.threshold <- sort(PA.MEM.eval[p,], decreasing = TRUE)[round(SR.eval[p])]
          PA.MEM.eval[p,PA.MEM.eval[p,]>=as.numeric(MEM.threshold)] <- 1
          PA.MEM.eval[p,PA.MEM.eval[p,]<=as.numeric(MEM.threshold)] <- 0    
        }
      }
      results[["MEM"]] <- community.compairison(sp.data.cali=.ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, run),
                            sp.data.eval= .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, run),
                            PA.cali= PA.MEM.cali,
                            PA.eval = PA.MEM.eval,
                            community.metrics = community.metrics)
    }
    results
  }
  
  ##############################################################################################################
  ##############################################################################################################
  ##############################################################################################################
  
  #THE MAIN PROGRAMM
  if(parallel& requireNamespace("snowfall",quietly = TRUE)){
    #Run the stuff
    snowfall::sfInit(parallel=TRUE, cpus=cpus)
    snowfall::sfLibrary('PresenceAbsence', character.only=TRUE)
    snowfall::sfExport('.ecospat.ccv.site.species', 'community.metrics.calculation')
    snowfall::sfExport('community.compairison')
    run.results <- snowfall::sfLapply(1:dim(ccv.modeling.data$DataSplitTable)[2],
                       community.thresholding,
                       ccv.modeling.data=ccv.modeling.data, 
                       thresholds=thresholds, 
                       community.metrics=community.metrics, 
                       fix.threshold=fix.threshold, 
                       MCE=MCE, 
                       MEM=MEM)
    snowfall::sfStop( nostop=FALSE )
  }else{
    run.results <- NULL
  }
  
  #Gathering all the results
  ccv.metrics.allsites.cali <- array(data=NA,
                                     dim=c(dim(ccv.modeling.data$speciesData.full)[1],
                                           length(thresholds),
                                           length(community.metrics),
                                           dim(ccv.modeling.data$speciesData.calibration)[3]),
                                     dimnames=list(unlist(dimnames(ccv.modeling.data$speciesData.full)[1]),
                                                   thresholds,
                                                   community.metrics,
                                                   unlist(dimnames(ccv.modeling.data$speciesData.calibration)[3])))
  
  ccv.metrics.allsites.eval <- array(data=NA,
                                     dim=c(dim(ccv.modeling.data$speciesData.full)[1],
                                           length(thresholds),
                                           length(community.metrics),
                                           dim(ccv.modeling.data$speciesData.evaluation)[3]),
                                     dimnames=list(unlist(dimnames(ccv.modeling.data$speciesData.full)[1]),
                                                   thresholds,
                                                   community.metrics,
                                                   unlist(dimnames(ccv.modeling.data$speciesData.evaluation)[3])))
  
  ccv.PA.allSites <- array(data=NA,
                           dim=c(dim(ccv.modeling.data$speciesData.full)[2],
                                 dim(ccv.modeling.data$speciesData.full)[1],
                                 length(thresholds),
                                 dim(ccv.modeling.data$speciesData.evaluation)[3]),
                           dimnames=list(unlist(dimnames(ccv.modeling.data$speciesData.full)[2]),
                                         unlist(dimnames(ccv.modeling.data$speciesData.full)[1]),
                                         thresholds,
                                         unlist(dimnames(ccv.modeling.data$speciesData.evaluation)[3])))
  
  
  # Assemble one run at a time; parallel workers return the same local results.
  for(r in seq_len(ncol(ccv.modeling.data$DataSplitTable))){
    result <- if(is.null(run.results)) community.thresholding(r, ccv.modeling.data,
      thresholds, community.metrics, fix.threshold, MCE, MEM) else run.results[[r]]
    for(th in thresholds){
      value <- result[[th]]
      calibration <- which(ccv.modeling.data$DataSplitTable[,r])
      evaluation <- which(!ccv.modeling.data$DataSplitTable[,r])
      ccv.metrics.allsites.cali[calibration,th,,r] <- value$metrics.cali[seq_along(calibration),]
      ccv.metrics.allsites.eval[evaluation,th,,r] <- value$metrics.eval[seq_along(evaluation),]
      # Excluded species retain their NA rows; compact predictions retain their order.
      ccv.PA.allSites[colnames(value$PA.cali),calibration,th,r] <- t(value$PA.cali[seq_along(calibration),,drop=FALSE])
      ccv.PA.allSites[colnames(value$PA.eval),evaluation,th,r] <- t(value$PA.eval[seq_along(evaluation),,drop=FALSE])
    }
    if(!is.null(run.results)) run.results[r] <- list(NULL)
  }
  #Save and return
  ccv.evaluationMetrics.bin <- list(DataSplitTable = ccv.modeling.data$DataSplitTable,
                                    CommunityEvaluationMetrics.CalibrationSites = ccv.metrics.allsites.cali,
                                    CommunityEvaluationMetrics.EvaluationSites = ccv.metrics.allsites.eval,
                                    PA.allSites = ccv.PA.allSites)
  
  return(ccv.evaluationMetrics.bin)
}




#####################################################
# d) ecospat.CCV.communityEvaluation.prob
#####################################################

#DESCRIPTION
# evaluate the community predictions based directly on the probabilites (i.e., threshold indpendent) (ecospat.CCV.communityEvaluation.prob)
# This function generates a number of community evaluation metrics directly based on the probability/habitat suitability
# returned by the individual models.


#FUNCTION'S ARGUMENTS
#ccv.modeling.data     an output from ecospat.CCV.modeling function
#community.metric      probabilistic community metrics to calculate ("SR.deviation","community.AUC","Max.Sorensen","Max.Jaccard","probabilistic.Sorensen","probabilistic.Jaccard")
#parallel              binary variable if parallel computing is allowed
#cpus                  if parallel true the number of cpus to use


#DETAILS


#VALUES
#DataSplitTable                                           a matrix with TRUE/FALSE for each model run (TRUE=Calibration point, FALSE=Evaluation point)
#CommunityEvaluationMetrics.CalibrationSites              a 3-dimensional array containing the community evaluation metrics for the calibartion sites of each run (NA means that the site was used for evaluation)
#CommunityEvaluationMetrics.EvaluationSites               a 3-dimensional array containing the community evaluation metrics for the evaluation sites of each run (NA means that the site was used for calibaration)



#AUTHORS
# Daniel Scherrer <daniel.j.a.scherrer@gmail.com>


#REFERENCES
# Scherrer, D., D'Amen, M., Mateo, M.R.G., Fernandes, R.F. & Guisan , A. (2018) 
#   How to best threshold and validate stacked species assemblages? Community optimisation might hold the answer. 
#   Methods in Ecology and Evolution, 9(10): 2155-2166.
# Scherrer, D., Mod, H. K. & Guisan, A. (2020)
#   How to evaluate community predictions without thresholding?
#   Methods in Ecology and Evolution, 11(1), 51-63. DOI: 10.1111/2041-210X.13312.


#SEE ALSO
# ecospat.CCV.modelling

#' @name ccv_community_evaluation_prob
#' @usage ccv_community_evaluation_prob(
#'   ccv.modeling.data,
#'   community.metrics = c("SR.deviation", "community.AUC", "Max.Sorensen", "Max.Jaccard",
#'     "probabilistic.Sorensen", "probabilistic.Jaccard"),
#'   parallel = FALSE,
#'   cpus = 4
#' )
#'
#' ecospat.CCV.communityEvaluation.prob(
#'   ccv.modeling.data,
#'   community.metrics = c("SR.deviation", "community.AUC", "Max.Sorensen", "Max.Jaccard",
#'     "probabilistic.Sorensen", "probabilistic.Jaccard"),
#'   parallel = FALSE,
#'   cpus = 4
#' )
#' @title Evaluate Probabilistic Community Predictions
#' @description Evaluates species richness and community composition from
#' community cross-validation (CCV) probability predictions, without requiring a
#' predefined binary threshold. Calibration and held-out sites are evaluated
#' separately.
#' @param ccv.modeling.data The result returned by \code{\link{ccv_modeling}()}.
#' @param community.metrics Character vector selecting from \code{"SR.deviation"}, \code{"community.AUC"}, \code{"Max.Sorensen"}, \code{"Max.Jaccard"}, \code{"probabilistic.Sorensen"} and \code{"probabilistic.Jaccard"}. See the sections below for the interpretation of the measurements and null-model comparisons.
#' @param parallel,cpus Whether to evaluate in parallel using the optional \pkg{snowfall} package, and the number of workers. Evaluation is sequential when \pkg{snowfall} is unavailable.
#' @details Probabilities stored on the 0--1000 scale by
#' \code{\link{ccv_modeling}} are divided by 1000. Computations use the
#' modeled species only, and the original site order is reconstructed using
#' \code{DataSplitTable}. Excluded species contribute neither to metric
#' denominators nor to null-model species pools. The modeled species pool is
#' the same across runs.
#'
#' Missing or nonfinite predictions are unavailable. Prediction-dependent
#' measurements are \code{NA} for an incomplete community prediction, but
#' observed richness (\code{SR.obs}) remains known when requested. Observed
#' responses must be complete numeric or logical 0/1 values; structural padding
#' is ignored.
#' @section Species richness:
#'
#' Selecting \code{"SR.deviation"} returns observed richness and predictions
#' based on the Poisson-binomial distribution (\pkg{poibin}), which assumes
#' independent Bernoulli species occurrences given their predicted probabilities.
#' \describe{
#'   \item{\code{SR.obs}}{Observed number of species.}
#'   \item{\code{SR.mean}}{Expected richness, equal to the sum of species
#'   presence probabilities.}
#'   \item{\code{SR.dev}}{Expected minus observed richness (positive values
#'   indicate overprediction).}
#'   \item{\code{SR.sd}}{Standard deviation of predicted richness.}
#'   \item{\code{SR.prob}}{One-sided cumulative probability: the probability of
#'   predicted richness at or below the observed value when expected richness
#'   is at least as large as observed, and at or above the observed value
#'   otherwise. This differs from the probability of exactly the observed
#'   richness.}
#'   \item{\code{SR.imp.*}}{Ratio of the probability of exactly the observed
#'   richness under the predictions to that under a null model.}
#' }
#' @section Community composition:
#'
#' \describe{
#'   \item{\code{community.AUC}}{Directed rank AUC across species at a site:
#'   the probability that a randomly selected observed-present species receives
#'   a higher prediction than a randomly selected observed-absent species,
#'   counting ties as half credit. Both observed classes are required and
#'   scores below 0.5 are retained. The returned column is \code{Community.AUC}.
#'   This differs from the species-level AUC across sites.}
#'   \item{\code{Max.Sorensen}, \code{Max.Jaccard}}{Maximum binary similarity
#'   at each site across 101 common probability cutoffs from 0 to 1 in steps of
#'   0.01. The observed community at the site is used to identify the maximum.
#'   These are descriptive best-agreement scores, not evaluations of a threshold
#'   selected independently of the observations at that site. Both similarities
#'   equal one when the observed and thresholded communities are empty.}
#'   \item{\code{probabilistic.Sorensen}, \code{probabilistic.Jaccard}}{
#'   Probabilistic similarity measures based on predicted probabilities.
#'   Let A be the sum of probabilities of observed-present species, and F the
#'   sum of probabilities of observed-absent species at or above the minimum
#'   probability of an observed-present species. Sorensen follows Scherrer
#'   et al. (2020), Equation 9, \eqn{2A/(2A+F)}; Jaccard is \eqn{A/(A+F)}.
#'   Ties are included. A perfect binary match with at least one observed
#'   presence returns one. No observed presences or a zero denominator gives
#'   \code{NA}.}
#'   \item{\code{composition.imp.*}}{Ratio of the probability of the exact
#'   observed presence--absence assemblage under the predictions to that under
#'   a null model. This probability is the product of the presence probabilities
#'   for observed-present species and the absence probabilities for
#'   observed-absent species, under the same independence assumption.}
#' }
#' @section Null-model comparisons:
#'
#' Richness and composition improvement ratios compare the predictions with
#' three null models:
#' \describe{
#'   \item{\code{.05}}{Presence probability 0.5 for every species and site.}
#'   \item{\code{.average.SR}}{A common presence probability equal to mean
#'   observed richness divided by the number of modeled species.}
#'   \item{\code{.prevalence}}{Presence probability for each species equal to
#'   its observed prevalence.}
#' }
#' Mean richness and species prevalences are calculated separately for each
#' calibration or evaluation subset in each run, using all observations in
#' that subset, including sites lacking predictions. These are descriptive
#' reference models, not independently fitted predictions.
#'
#' A ratio greater than one means that the predicted probabilities assign a
#' higher probability to the observed richness or assemblage than the null
#' model; a ratio of one indicates equal probabilities, and a ratio below one
#' favors the null model. Zero-denominator comparisons return \code{NA}.
#' @returns A list with three fields:
#' \item{DataSplitTable}{The shared calibration matrix.}
#' \item{CommunityEvaluationMetrics.CalibrationSites,
#' CommunityEvaluationMetrics.EvaluationSites}{Scores by site, measurement and run,
#' rounded to three significant digits. Original site order is preserved; values
#' outside the corresponding subset are \code{NA}. Run labels follow the compact arrays.}
#' With all metrics selected, there are 16 measurement columns. Selecting
#' \code{"SR.deviation"} returns the eight richness columns
#' \code{SR.obs}, \code{SR.mean}, \code{SR.dev}, \code{SR.sd}, \code{SR.prob},
#' \code{SR.imp.05}, \code{SR.imp.average.SR} and \code{SR.imp.prevalence}.
#' Selecting any composition metric returns the requested composition columns
#' (including \code{Community.AUC} when requested) and the three null-model
#' comparisons \code{composition.imp.05}, \code{composition.imp.average.SR}
#' and \code{composition.imp.prevalence}.
#' For binary predictions by species, see
#' \code{\link{ccv_community_evaluation_bin}}.
#' @section Files and side effects:
#' Returns results without creating files or
#' directories. Use \code{saveRDS} and \code{readRDS} for user-controlled saving.
#' @references Scherrer, D., Mod, H. K. & Guisan, A. (2020). How to evaluate community predictions without thresholding? \emph{Methods in Ecology and Evolution}, \bold{11}(1), 51--63. \doi{10.1111/2041-210X.13312}
#' @seealso \code{\link{ccv_modeling}}, \code{\link{ccv_community_evaluation_bin}}
#' @author Daniel Scherrer, with contributions from Antoine Adde \email{antoine.adde@unil.ch}
#' and the ecospat contributors.
#' @examples data("ecospat_test_data", package = "ecospat")
#' set.seed(42)
#' sites <- sample(seq_len(nrow(ecospat_test_data)), size = 96)
#' species <- ecospat_test_data[sites,
#'   c("Agrostis_capillaris", "Leontodon_hispidus_sl")]
#' predictors <- ecospat_test_data[sites, c("ddeg", "mind")]
#' coordinates <- ecospat_test_data[sites, c("long", "lat")]
#' print(table(rowSums(species)))
#'
#' # Use the same calibration sites for both species.
#' folds <- ccv_create_data_split_table(NbRunEval = 1, DataSplit = 75,
#'   validation.method = "split-sample", NbSites = nrow(species),
#'   sp.data = species, minNbPresences = 8, minNbAbsences = 8)
#' colnames(folds) <- "_allData_RUN1"
#' fit <- ccv_modeling(sp.data = species, env.data = predictors,
#'   xy = coordinates, DataSplitTable = folds, minNbPredictors = 2,
#'   ESM = "NO", models.sdm = "GLM", VarImport = 0, modeling.id = "native-glm")
#' evaluation <- ccv_community_evaluation_prob(fit,
#'   community.metrics = "SR.deviation")
#' # Observed and expected richness at held-out sites.
#' head(evaluation$CommunityEvaluationMetrics.EvaluationSites[!folds[, 1],
#'   c("SR.obs", "SR.mean", "SR.dev", "SR.prob"), 1])
#' @export ecospat.CCV.communityEvaluation.prob
ecospat.CCV.communityEvaluation.prob <- function(ccv.modeling.data, 
                                                 community.metrics=c('SR.deviation','community.AUC','Max.Sorensen','Max.Jaccard','probabilistic.Sorensen','probabilistic.Jaccard'), 
                                                 parallel = FALSE, 
                                                 cpus = 4){
  
  
  # Probability calculations use poibin; snowfall is optional for parallel evaluation.
  
  #Checking all the input data
  stopifnot(names(ccv.modeling.data)==c("modeling.id",
                                        "output.files",
                                        "speciesData.calibration",
                                        "speciesData.evaluation",
                                        "speciesData.full",
                                        "DataSplitTable",
                                        "singleSpecies.ensembleEvaluationScore",
                                        "singleSpecies.ensembleVariableImportance",
                                        "singleSpecies.calibrationSites.ensemblePredictions",
                                        "singleSpecies.evaluationSites.ensemblePredictions",
                                        "allSites.averagePredictions.cali",
                                        "allSites.averagePredictions.eval"))
  .ecospat.ccv.check.observations(ccv.modeling.data)
  
  stopifnot(community.metrics %in% c("SR.deviation","community.AUC","Max.Sorensen","Max.Jaccard","probabilistic.Sorensen","probabilistic.Jaccard"))
  
  #############################################################################################################
  #SUBFUNCTIONS################################################################################################
  #############################################################################################################
  
  #Community SR ##################################################################
  
  #For the SR.probability
  SR.prob <- function(data){
    Sj <- as.numeric(data[1])
    if(any(!is.finite(data))) return(NA_real_)
    pjk <- as.numeric(data[-1])
    return(poibin::dpoibin(kk=Sj, pp=pjk))
  }
  
  #For SR mean and sd
  SR.mean.sd <- function(data){
    if(any(!is.finite(data))) return(c(SR.mean=NA_real_, SR.dev=NA_real_,
                                      SR.sd=NA_real_, SR.prob=NA_real_))
    SR.mean <- sum(data[-1])
    SR.dev <- SR.mean - data[[1]]
    SR.sd <- sqrt(sum((1-data[-1])*data[-1]))
    if(SR.dev >= 0){
      SR.prob <- poibin::ppoibin(data[[1]], data[-1])
    }else{
      SR.prob <- 1-poibin::ppoibin(data[[1]]-1, data[-1])
    }
    return(unlist(c(SR.mean=SR.mean,SR.dev=SR.dev,SR.sd=SR.sd, SR.prob=SR.prob)))
  }
  
  #Community Composition ##################################################################
  
  #Community AUC
  Community.AUC <- function(data){
    if(!length(data) || any(!is.finite(data))) return(NA_real_)
    obs.data <- as.numeric(data[seq_len(length(data)/2)])
    pred.data <- as.numeric(data[length(data)/2 + seq_len(length(data)/2)])
    n1 <- sum(obs.data == 1); n0 <- sum(obs.data == 0)
    if(!all(obs.data %in% 0:1) || n1 == 0 || n0 == 0) return(NA_real_)
    # Directed rank AUC, with average ranks for tied predictions.
    (sum(rank(pred.data, ties.method = "average")[obs.data == 1]) -
       n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  #For the community.probability
  composition.prob <- function(data){
    if(!length(data) || any(!is.finite(data))) return(NA_real_)
    obs.data <- data[1:(length(data)/2)]
    pred.data <- data[((length(data)/2)+1):length(data)]
    if(sum(obs.data==1)>0 & sum(obs.data==0)>0){
      prob.list <- c(pred.data[which(obs.data==1)],1-pred.data[which(obs.data==0)])
    }
    if(sum(obs.data==1)>0 & sum(obs.data==0)==0){
      prob.list <- pred.data[which(obs.data==1)]
    }
    if(sum(obs.data==1)==0 & sum(obs.data==0)>0){
      prob.list <- 1-pred.data[which(obs.data==0)]
    }
    return(prod(prob.list))
  }
  
  #For the Max.Sorensen
  MaxSorensen <- function(data){
    if(!length(data) || any(!is.finite(data))) return(NA_real_)
    obs.data <- as.numeric(data[1:(length(data)/2)])
    pred.data <- as.numeric(data[((length(data)/2)+1):length(data)])
    temp.Sorensen <- rep(NA,101)
    th <- seq(0,1,0.01)
    for(i in 1:101){
      pred.temp <- pred.data
      pred.temp[pred.temp>=th[i]] <- 1
      pred.temp[pred.temp<th[i]] <- 0
      errors <- 2*pred.temp+obs.data
      a <- length(which(errors == 3)) #True Positives
      b <- length(which(errors == 2)) #False Positives
      c <- length(which(errors == 1)) #False Negatives
      if(a==0 & b==0 & c==0){
        Sorensen <- 1
      }else{
        Sorensen <- round((2 * a)/(2 * a + b + c), digits=3)
      }
      temp.Sorensen[i] <- Sorensen
    }
    return(max(temp.Sorensen))
  }
  
  #For the Max.Jaccard
  MaxJaccard <- function(data){
    if(!length(data) || any(!is.finite(data))) return(NA_real_)
    obs.data <- as.numeric(data[1:(length(data)/2)])
    pred.data <- as.numeric(data[((length(data)/2)+1):length(data)])
    temp.Jaccard <- rep(NA,101)
    th <- seq(0,1,0.01)
    for(i in 1:101){
      pred.temp <- pred.data
      pred.temp[pred.temp>=th[i]] <- 1
      pred.temp[pred.temp<th[i]] <- 0
      errors <- 2*pred.temp+obs.data
      a <- length(which(errors == 3)) #True Positives
      b <- length(which(errors == 2)) #False Positives
      c <- length(which(errors == 1)) #False Negatives
      if(a==0 & b==0 & c==0){
        Jaccard <- 1
      }else{
        Jaccard <- round((a)/(a + b + c), digits=3)
      }
      temp.Jaccard[i] <- Jaccard
    }
    return(max(temp.Jaccard))
  }
  
  #For probabilistic Sorensen
  probabilisticSorensen <- function(data){
    if(!length(data) || any(!is.finite(data))) return(NA_real_)
    temp.df <- data.frame(obs=as.numeric(data[1:(length(data)/2)]),pred=as.numeric(data[((length(data)/2)+1):length(data)]))
    temp.df <- temp.df[order(-temp.df$pred),]
    if(!any(temp.df$obs == 1)) return(NA_real_)
    AnB <- 2* sum(temp.df$pred[temp.df$obs==1])
    AuB <- sum(temp.df$pred[temp.df$obs==0 & temp.df$pred>=min(temp.df$pred[temp.df$obs==1])]) + 2* sum(temp.df$pred[temp.df$obs==1])
    if(!is.finite(AuB) || AuB == 0) return(NA_real_)
    return(AnB/AuB)
  }
  
  #For probabilistic Jaccard
  probabilisticJaccard <- function(data){
    if(!length(data) || any(!is.finite(data))) return(NA_real_)
    temp.df <- data.frame(obs=as.numeric(data[1:(length(data)/2)]),pred=as.numeric(data[((length(data)/2)+1):length(data)]))
    temp.df <- temp.df[order(-temp.df$pred),]
    if(!any(temp.df$obs == 1)) return(NA_real_)
    AnB <- sum(temp.df$pred[temp.df$obs==1])
    AuB <- sum(temp.df$pred[temp.df$pred>=min(temp.df$pred[temp.df$obs==1])])
    if(!is.finite(AuB) || AuB == 0) return(NA_real_)
    return(AnB/AuB)
  }
  
  #################################################################################################
  #The main sub-function to calculate the metrics##################################################
  #################################################################################################
  prob.community.metics <- function(obs, pred, metrics){
    
    #Some basic arrangements
    obs <- obs[,order(colnames(obs)),drop=FALSE]
    pred <- pred[,order(colnames(pred)),drop=FALSE]
    
    #Test the input data
    if(!identical(dim(obs),dim(pred))) stop("Dimensions of obs and pred differ")
    if(!identical(colnames(obs), colnames(pred))) stop("Columnames of obs and pred differ, make sure the species are matching")
    
    #Making the Null models###############################################################
    #Null model 1. Only the species pool and number of sites is known
    Null.pred.05 <- pred
    Null.pred.05[,] <- 0.5
    #Null model 2. Species pool, number of sites and average SR is known
    Null.pred.average.SR <- pred
    Null.pred.average.SR[,] <- mean(rowSums(obs))/dim(obs)[2]
    #Reflecting the observed prevalence
    Null.pred.prevalence <- pred
    Null.pred.prevalence[,] <- rep(colSums(obs)/dim(obs)[1], each=dim(obs)[1])
    
    #Calculating the SR metrics
    if("SR.deviation" %in% metrics){
      #The observed SR
      SR.obs <- rowSums(obs)
      #The three NULL predictions
      SR.Null.pred.05 <- apply(data.frame(SR.obs=SR.obs, Null.pred.05),1, SR.prob)
      SR.Null.pred.average.SR <- apply(data.frame(SR.obs=SR.obs, Null.pred.average.SR),1, SR.prob)
      SR.Null.pred.prevalence <- apply(data.frame(SR.obs=SR.obs, Null.pred.prevalence),1, SR.prob)
      #The actual probability
      SR.pred <- apply(data.frame(SR.obs=SR.obs, pred),1,SR.prob)
      #The mean and sd of the SR
      SR.stat <- data.frame(t(apply(data.frame(SR.obs=SR.obs, pred),1,SR.mean.sd)))
      #The improvement over the two NULL models
      SR.results <- signif(data.frame(SR.obs, SR.stat, SR.imp.05=SR.pred/SR.Null.pred.05, SR.imp.average.SR=SR.pred/SR.Null.pred.average.SR, SR.imp.prevalence=SR.pred/SR.Null.pred.prevalence),3)
    }
    
    #Calculating the composition metrics
    if(length(intersect(metrics,c("community.AUC","Max.Sorensen","Max.Jaccard","probabilistic.Sorensen","probabilistic.Jaccard")))>0){
      
      #The two NULL predictions
      composition.Null.pred.05 <- rep(0.5^dim(Null.pred.05)[2], dim(Null.pred.05)[1])
      composition.Null.pred.average.SR <- apply(data.frame(obs, Null.pred.average.SR),1, composition.prob)
      composition.Null.pred.prevalence <- apply(data.frame(obs, Null.pred.prevalence),1, composition.prob)
      
      #The actual probability
      composition.pred <- apply(data.frame(obs, pred),1, composition.prob)
      composition.results <- signif(data.frame(composition.imp.05 = composition.pred/composition.Null.pred.05, composition.imp.average.SR = composition.pred/composition.Null.pred.average.SR, composition.imp.prevalence = composition.pred/composition.Null.pred.prevalence),3)
      
      #The probabilistic.Sorensen
      if("probabilistic.Sorensen" %in% metrics){
        Sorensen.stat <- data.frame(t(apply(data.frame(obs, pred),1, probabilisticSorensen)))
        composition.results <- signif(data.frame(probabilistic.Sorensen=unlist(Sorensen.stat), composition.results),3)
      }
      
      #The probabilistic.Jaccard
      if("probabilistic.Jaccard" %in% metrics){
        Jaccard.stat <- data.frame(t(apply(data.frame(obs, pred),1, probabilisticJaccard)))
        composition.results <- signif(data.frame(probabilistic.Jaccard=unlist(Jaccard.stat), composition.results),3)
      }
      
      #The Max.Sorensen
      if("Max.Sorensen" %in% metrics){
        Sorensen.stat <- data.frame(t(apply(data.frame(obs, pred),1, MaxSorensen)))
        composition.results <- signif(data.frame(Max.Sorensen=unlist(Sorensen.stat), composition.results),3)
      }
      
      #The Max.Jaccard
      if("Max.Jaccard" %in% metrics){
        Jaccard.stat <- data.frame(t(apply(data.frame(obs, pred),1, MaxJaccard)))
        composition.results <- signif(data.frame(Max.Jaccard=unlist(Jaccard.stat), composition.results),3)
      }
      
      #The mean and sd AUC
      if("community.AUC" %in% metrics){
        AUC.stat <- apply(data.frame(obs, pred),1, Community.AUC)
        composition.results <- signif(data.frame(Community.AUC=AUC.stat, composition.results),3)
      }
    }
    
    # Zero-denominator comparisons are undefined, not infinite improvements.
    if(exists("SR.results", inherits=FALSE)) SR.results[!is.finite(as.matrix(SR.results))] <- NA_real_
    if(exists("composition.results", inherits=FALSE)) composition.results[!is.finite(as.matrix(composition.results))] <- NA_real_

    #Returning the results
    if("SR.deviation" %in% metrics & length(intersect(metrics,c("community.AUC","Max.Sorensen","Max.Jaccard","probabilistic.Sorensen","probabilistic.Jaccard")))==0){
      return(SR.results)
    }
    if(!("SR.deviation" %in% metrics) & length(intersect(metrics,c("community.AUC","Max.Sorensen","Max.Jaccard","probabilistic.Sorensen","probabilistic.Jaccard")))>0){
      return(composition.results)
    }
    if("SR.deviation" %in% metrics & length(intersect(metrics,c("community.AUC","Max.Sorensen","Max.Jaccard","probabilistic.Sorensen","probabilistic.Jaccard")))>0){
      return(data.frame(SR.results,composition.results))
    }
  }
  
  #################################################################################################
  #THE MAIN PROGRAMM###############################################################################
  #################################################################################################
  #Calculation of array width (nb of measurements)
  nb.mes <- 0
  if("SR.deviation" %in% community.metrics){
    nb.mes <- nb.mes+8
  }
  if(length(intersect(community.metrics,c("community.AUC","Max.Sorensen","Max.Jaccard","probabilistic.Sorensen","probabilistic.Jaccard")))>0){
    nb.mes <- nb.mes+3  
  }
  if("community.AUC" %in% community.metrics){
    nb.mes <- nb.mes+1 
  }
  if("Max.Sorensen" %in% community.metrics){
    nb.mes <- nb.mes+1 
  }
  if("Max.Jaccard" %in% community.metrics){
    nb.mes <- nb.mes+1 
  }
  if("probabilistic.Sorensen" %in% community.metrics){
    nb.mes <- nb.mes+1 
  }
  if("probabilistic.Jaccard" %in% community.metrics){
    nb.mes <- nb.mes+1 
  }
  
  
  #Array to save data
  ccv.cali <- array(data=NA, dim=c(dim(ccv.modeling.data$speciesData.calibration)[2],nb.mes, dim(ccv.modeling.data$speciesData.calibration)[3]))
  ccv.eval <- array(data=NA, dim=c(dim(ccv.modeling.data$speciesData.evaluation)[2],nb.mes, dim(ccv.modeling.data$speciesData.evaluation)[3]))
  
  #Making the computations
  if(parallel& requireNamespace("snowfall",quietly = TRUE)){
    snowfall::sfInit(parallel=TRUE, cpus=cpus)
    snowfall::sfExport(".ecospat.ccv.site.species", "SR.mean.sd", "SR.prob","prob.community.metics", "composition.prob","Community.AUC", "MaxJaccard", "MaxSorensen", "probabilisticJaccard", "probabilisticSorensen")
    snowfall::sfExport("ccv.modeling.data", "community.metrics")
    snowfall::sfLibrary("poibin", character.only=TRUE )
    snowfall::sfLibrary("PresenceAbsence", character.only=TRUE )
    
    #Calibration data
    temp <- snowfall::sfLapply(1:dim(ccv.modeling.data$speciesData.calibration)[3], 
                               function(x){
                                 obs.temp <- .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, x)[seq_len(sum(ccv.modeling.data$DataSplitTable[,x])),,drop=FALSE]
                                 pred.temp <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, x)[seq_len(sum(ccv.modeling.data$DataSplitTable[,x])),,drop=FALSE]/1000
                                 stopifnot(dim(obs.temp)==dim(pred.temp))
                                 prob.community.metics(obs=obs.temp, 
                                                       pred=pred.temp, 
                                                       metrics=community.metrics)
                               })
    for(i in 1:dim(ccv.modeling.data$speciesData.calibration)[3]){
      ccv.cali[1:dim(temp[[i]])[1],,i] <- unlist(temp[[i]])
    }
    dimnames(ccv.cali) <- list(dimnames(ccv.modeling.data$speciesData.calibration)[[2]], unlist(dimnames(temp[[1]])[2]), dimnames(ccv.modeling.data$speciesData.calibration)[[3]])
    
    #Evaluation data
    temp <- snowfall::sfLapply(1:dim(ccv.modeling.data$speciesData.evaluation)[3], 
                               function(x){
                                 obs.temp <- .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, x)[seq_len(sum(!ccv.modeling.data$DataSplitTable[,x])),,drop=FALSE]
                                 pred.temp <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, x)[seq_len(sum(!ccv.modeling.data$DataSplitTable[,x])),,drop=FALSE]/1000
                                 stopifnot(dim(obs.temp)==dim(pred.temp))
                                 prob.community.metics(obs=obs.temp, 
                                                       pred=pred.temp, 
                                                       metrics=community.metrics)
                               })
    for(i in 1:dim(ccv.modeling.data$speciesData.evaluation)[3]){
      ccv.eval[1:dim(temp[[i]])[1],,i] <- unlist(temp[[i]])
    }
    dimnames(ccv.eval) <- list(dimnames(ccv.modeling.data$speciesData.evaluation)[[2]], unlist(dimnames(temp[[1]])[2]), dimnames(ccv.modeling.data$speciesData.evaluation)[[3]])
    snowfall::sfStop( nostop=FALSE )
  }else{
    
    #Calibration data
    temp <- lapply(1:dim(ccv.modeling.data$speciesData.calibration)[3], 
                   function(x){
                     obs.temp <- .ecospat.ccv.site.species(ccv.modeling.data$speciesData.calibration, x)[seq_len(sum(ccv.modeling.data$DataSplitTable[,x])),,drop=FALSE]
                     pred.temp <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.calibrationSites.ensemblePredictions, x)[seq_len(sum(ccv.modeling.data$DataSplitTable[,x])),,drop=FALSE]/1000
                     stopifnot(dim(obs.temp)==dim(pred.temp))
                     prob.community.metics(obs=obs.temp, 
                                           pred=pred.temp, 
                                           metrics=community.metrics)
                   })
    for(i in 1:dim(ccv.modeling.data$speciesData.calibration)[3]){
      ccv.cali[1:dim(temp[[i]])[1],,i] <- unlist(temp[[i]])
    }
    dimnames(ccv.cali) <- list(dimnames(ccv.modeling.data$speciesData.calibration)[[2]], unlist(dimnames(temp[[1]])[2]), dimnames(ccv.modeling.data$speciesData.calibration)[[3]])
    
    #Evaluation data
    temp <- lapply(1:dim(ccv.modeling.data$speciesData.evaluation)[3], 
                   function(x){
                     obs.temp <- .ecospat.ccv.site.species(ccv.modeling.data$speciesData.evaluation, x)[seq_len(sum(!ccv.modeling.data$DataSplitTable[,x])),,drop=FALSE]
                     pred.temp <- .ecospat.ccv.site.species(ccv.modeling.data$singleSpecies.evaluationSites.ensemblePredictions, x)[seq_len(sum(!ccv.modeling.data$DataSplitTable[,x])),,drop=FALSE]/1000
                     stopifnot(dim(obs.temp)==dim(pred.temp))
                     prob.community.metics(obs=obs.temp, 
                                           pred=pred.temp, 
                                           metrics=community.metrics)
                   })
    for(i in 1:dim(ccv.modeling.data$speciesData.evaluation)[3]){
      ccv.eval[1:dim(temp[[i]])[1],,i] <- unlist(temp[[i]])
    }
    dimnames(ccv.eval) <- list(dimnames(ccv.modeling.data$speciesData.evaluation)[[2]], unlist(dimnames(temp[[1]])[2]), dimnames(ccv.modeling.data$speciesData.evaluation)[[3]])
  }
  
  #For all sites
  CommunityEvaluationMetrics.CalibrationSites <- array(data=NA, 
                                                       dim=c(dim(ccv.modeling.data$speciesData.full)[1],nb.mes, dim(ccv.modeling.data$speciesData.calibration)[3]),
                                                       dimnames=list(unlist(dimnames(ccv.modeling.data$speciesData.full)[1]), unlist(dimnames(ccv.cali)[2]), unlist(dimnames(ccv.cali)[3])))
  CommunityEvaluationMetrics.EvaluationSites <- array(data=NA, 
                                                      dim=c(dim(ccv.modeling.data$speciesData.full)[1],nb.mes, dim(ccv.modeling.data$speciesData.calibration)[3]),
                                                      dimnames=list(unlist(dimnames(ccv.modeling.data$speciesData.full)[1]), unlist(dimnames(ccv.cali)[2]), unlist(dimnames(ccv.cali)[3])))
  
  for(r in 1:dim(ccv.modeling.data$speciesData.calibration)[3]){
    CommunityEvaluationMetrics.CalibrationSites[which(ccv.modeling.data$DataSplitTable[,r]),,r] <- ccv.cali[1:sum(ccv.modeling.data$DataSplitTable[,r]),,r]
    CommunityEvaluationMetrics.EvaluationSites[which(!ccv.modeling.data$DataSplitTable[,r]),,r] <- ccv.eval[1:sum(!ccv.modeling.data$DataSplitTable[,r]),,r]
  }
  
  #Save and return
  ccv.evaluationMetrics.prob <- list(DataSplitTable = ccv.modeling.data$DataSplitTable,
                                     CommunityEvaluationMetrics.CalibrationSites=CommunityEvaluationMetrics.CalibrationSites,
                                     CommunityEvaluationMetrics.EvaluationSites=CommunityEvaluationMetrics.EvaluationSites)
  
  return(ccv.evaluationMetrics.prob)
}
