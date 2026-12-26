#####################################################################################
# Fit bivariate GLM, GAM, RF or GBM models and combine them into
# ensembles of small models using evaluation-based weights
# (Lomba et al., 2010; Breiner et al., 2015).
#
# a) ecospat.ESM.Modeling:
#    This function calibrates simple bivariate models as
#    in Lomba et al. 2010 and Breiner et al. 2015.
# b) ecospat.ESM.Projection:
#    Projects simple bivariate models on new.env
# c) ecospat.ESM.EnsembleModeling:
#    Evaluates and averages simple bivariate models by weighted means
#    to Ensemble Small Models as in Lomba et al. 2010 and Breiner et al. 2015.
# d) ecospat.ESM.EnsembleProjection:
#    Projecting calibrated ESMs into new space or time.
#    Enables to merge different ecospat.ESM.Modeling outputs which were produced
#    e.g. on different computers or on a cluster
#
# Breiner et al. found for rare species ESMs to be on average superior to Maxent
# when compared by AUC or BOYCE. While BOYCE generally showed better performance of
# ESMs, AUC was in a few cases indifferent or decreased slightly
#
#

#
# REFERENCES:
# Breiner F.T., Guisan A., Bergamini A., Nobis M.P. (2015):
#  Overcoming limitations of modeling rare species by using ensembles of small models. Methods in Ecology and Evolution, 6: 1210-1218. doi: 10.1111/2041-210X.12403
# Lomba, A., Pellissier, L., Randin, C.F., Vicente, J., Moreira, F., Honrado, J. & Guisan, A. (2010):
#  Overcoming the rare species modeling paradox: A novel hierarchical framework applied to an Iberian endemic plant. Biological Conservation, 143, 2647-2657.
#
# Frank Breiner, Swiss Federal Research Institute WSL, frank.breiner@wsl.ch, Dec 2015
#####################################################################################



############################
# a)  ecospat.ESM.Modeling  		calibrates simple bivariate models
############################

#Description
# Calibrates simple bivariate models as in Lomba et al. 2010 and Breiner et al. 2015.

# See ?ecospat.ESM.Modeling for arguments and returned fields.
# Input is a list containing response, predictors and species. Fitted models
# and predictions retain predictor-pair and run identities, including Full.

## Authors:
# Frank Breiner <frank.breiner@unil.ch>
# with contributions from Mirko Di Febbraro
# with the updates of Flavien Collart

## References
#Lomba, A., L. Pellissier, C. F. Randin, J. Vicente, F. Moreira, J. Honrado, and A. Guisan. 2010. Overcoming the rare species modeling paradox: A novel hierarchical framework applied to an Iberian endemic plant. Biological Conservation 143:2647-2657.
# Breiner F.T., Guisan A., Bergamini A., Nobis M.P. (2015):
#  Overcoming limitations of modeling rare species by using ensembles of small models. Methods in Ecology and Evolution, 6: 1210-1218. doi: 10.1111/2041-210X.12403

##See Also
#ecospat.ESM.EnsembleModeling

#' @name esm_modeling
#' @usage esm_modeling(
#'   data,
#'   NbRunEval = NULL,
#'   DataSplit = NULL,
#'   DataSplitTable = NULL,
#'   Prevalence = 0.5,
#'   weighting.score,
#'   models,
#'   tune = FALSE,
#'   modeling.id = as.character(format(Sys.time(), "\%s")),
#'   models.options = NULL,
#'   which.biva = NULL,
#'   parallel = FALSE,
#'   cleanup = FALSE,
#'   Yweights = NULL,
#'   outdir = NULL
#' )
#'
#' ecospat.ESM.Modeling(
#'   data,
#'   NbRunEval = NULL,
#'   DataSplit = NULL,
#'   DataSplitTable = NULL,
#'   Prevalence = 0.5,
#'   weighting.score,
#'   models,
#'   tune = FALSE,
#'   modeling.id = as.character(format(Sys.time(), "\%s")),
#'   models.options = NULL,
#'   which.biva = NULL,
#'   parallel = FALSE,
#'   cleanup = FALSE,
#'   Yweights = NULL,
#'   outdir = NULL
#' )
#' @title Fit Bivariate Models for Ensembles of Small Models
#' @description Fits models for pairs of environmental predictors to construct an ensemble
#' of small models (ESM). Each pair is fitted using the calibration subsets and
#' all observations (Lomba et al., 2010; Breiner et al., 2015).
#' @param data A list with three fields:
#' \describe{
#' \item{response}{A complete numeric vector of 0/1 observations containing both classes.}
#' \item{predictors}{A data frame with at least two finite numeric predictor columns,
#' one row per response observation, in the same order. Column names must be unique,
#' nonempty and different from \code{response}.}
#' \item{species}{A single nonempty character string naming the species.}
#' }
#' @param NbRunEval Positive integer number of stratified calibration splits, required when \code{DataSplitTable} is omitted.
#' @param DataSplit Percentage of observations used for calibration in each
#' automatic split, strictly between 0 and 100. Required when
#' \code{DataSplitTable} is omitted.
#' @param DataSplitTable Logical matrix or data frame with one row per observation, one column per run
#' and no missing values. \code{TRUE} denotes calibration and \code{FALSE} validation.
#' Supplied row names must match predictor sites; rows are aligned by name.
#' Supplied run names must be unique and nonempty; \code{Full} is reserved.
#' When supplied, this argument takes precedence over \code{NbRunEval} and \code{DataSplit}.
#' @param Prevalence Target prevalence strictly between 0 and 1 for response weighting.
#' The default and \code{NULL} both use 0.5. At 0.5, total presence and absence
#' weights are balanced before integer rounding. Supplied \code{Yweights} take precedence.
#' @param weighting.score Default metric for subsequent ensemble weighting:
#' \code{"AUC"}, \code{"SomersD"} (2 AUC minus 1), \code{"Kappa"},
#' \code{"TSS"} or \code{"Boyce"}. Stored in the modeling result for use by
#' \code{\link{esm_ensemble_modeling}}.
#' @param models One or more distinct algorithms: \code{"GLM"}, \code{"GAM"}, \code{"RF"} or \code{"GBM"}.
#' @param tune Logical; must be \code{FALSE}. Fitting uses the fixed settings in Details.
#' @param modeling.id Character identifier for the modeling run; defaults to a timestamp in seconds.
#' @param models.options Must be \code{NULL}; fitting settings are specified in Details.
#' @param Yweights Optional numeric vector with one finite, nonnegative weight
#' per response observation, in observation order. RF requires strictly positive
#' weights. Supplied weights override \code{Prevalence}. Each calibration subset
#' must contain both response classes with positive weights.
#' @param which.biva Distinct integer indices of the predictor pairs to fit,
#' in the order given by \code{combn(names(data$predictors), 2)}.
#' \code{NULL} selects all pairs.
#' @param parallel Logical; must be \code{FALSE}. Fitting is sequential.
#' @param cleanup Retained for compatibility; must be \code{FALSE}.
#' @param outdir Optional export directory. \code{NULL} keeps results in memory without creating a workspace.
#' @details An ESM combines models fitted to pairs of predictors using performance-based
#' weights. With \eqn{p} predictors, there are \eqn{p(p-1)/2} possible unordered
#' pairs; use \code{which.biva} to select a subset.
#'
#' \strong{Workflow:}
#' \enumerate{
#'   \item Fit the bivariate models with \code{esm_modeling}.
#'   \item Combine and evaluate them with
#'   \code{\link{esm_ensemble_modeling}}, which also returns pooled
#'   evaluation scores by default.
#'   \item Project the full-data models with \code{\link{esm_projection}}
#'   and combine the projections with \code{\link{esm_ensemble_projection}}.
#' }
#' Use \code{\link{esm_ensemble_evaluation}} separately if different
#' pooled metrics or evaluations of individual bivariate models are needed.
#' @section Calibration partitions and observation weights:
#'
#' If \code{DataSplitTable} is omitted, each run samples presences and
#' absences separately without replacement, using
#' \code{round(class_size * DataSplit / 100)} calibration observations per
#' class. Repeated splits may overlap and are generated using the caller's
#' random number generator. Both response classes must remain in calibration
#' and evaluation after rounding. Automatic run names are \code{RUN1},
#' \code{RUN2}, etc.
#'
#' Alternatively, supply shared or user-defined partitions. Calibration must
#' contain both response classes with positive weights; evaluation subsets
#' may lack a class, in which case some scores are undefined. All observations
#' and supplied run names are retained. The all-\code{TRUE} column
#' \code{Full} is appended to fit models on all observations for subsequent
#' projection. The returned \code{calib.lines} (excluding \code{Full}) can
#' be reused as \code{DataSplitTable}.
#'
#' Unless \code{Yweights} is supplied, prevalence-derived observation weights
#' are calculated over the complete dataset, multiplied by 10 and rounded.
#' The default target prevalence of 0.5 balances total presence and absence
#' weights before rounding; it does not change the observed responses or
#' their calibration membership.
#' @section Fitting settings:
#'
#' All four algorithms use fixed settings. RF requires \pkg{randomForest};
#' GBM requires \pkg{gbm} version 2.3.0 or later for weighted internal
#' cross-validation.
#' \describe{
#'   \item{GLM}{Binomial logit with linear and squared terms for the two
#'   predictors, without interactions or model selection. Fits use
#'   \code{mustart = 0.5}, \code{epsilon = 1e-8} and at most 50 iterations.}
#'   \item{GAM}{Binomial logit with additive thin-plate smooths (default
#'   \code{k = 10}), without interactions or term selection. Fits use
#'   \code{mgcv::gam}, \code{method = "GCV.Cp"} (UBRE for binomial responses),
#'   \code{optimizer = c("outer", "newton")}, \code{epsilon = 1e-6},
#'   \code{maxit = 100} and \code{trace = FALSE}; other options use mgcv defaults.}
#'   \item{RF}{Two-class \pkg{randomForest} classification with 500 trees,
#'   \code{mtry = 2} and \code{nodesize = 5}. Each tree draws a calibration-size
#'   bootstrap sample using observation weights as sampling probabilities,
#'   without class weights or stratified sampling. Predictions are class-1
#'   vote proportions, not class labels or out-of-bag predictions.}
#'   \item{GBM}{Bernoulli models with 2,500 trees, interaction depth 7,
#'   shrinkage 0.001, minimum node size 5, bag fraction 0.5 and train fraction 1.
#'   Three unstratified internal cross-validation folds select the
#'   minimum-deviance tree count using \code{gbm.perf(method = "cv")} for
#'   each calibration and Full fit. Fitting uses one core,
#'   \code{keep.data = FALSE} and no monotonic constraints. Predictions use
#'   \code{type = "response"} and the selected tree count
#'   (\code{n.trees_optim} in the fitted model). Case weights are passed
#'   unchanged to gbm, which normalizes them internally.}
#' }
#' Use \code{set.seed} before fitting for reproducibility with the same data,
#' partitions, algorithm order and package versions. Models are fitted by
#' algorithm; no per-model seeds are imposed and GBM generates its own
#' internal cross-validation seeds.
#' @section Unavailable models and predictions:
#'
#' Individual fitting, confirmed convergence or prediction failures leave
#' named unavailable slots and generate a summary warning. Predictions must
#' contain one finite probability between 0 and 1 per observation; otherwise
#' the entire prediction vector for that run is unavailable. Successful fits
#' are retained if prediction fails, and constant probabilities are accepted.
#' Fitting stops if no run has usable predictions or if global inputs or
#' calibration specifications are invalid.
#'
#' Other fitting warnings remain visible. GAM smoothing-optimizer warnings
#' alone do not discard an otherwise converged fit; inspect \code{outer.info}
#' in the fitted GAM when such warnings occur. Ensemble construction can use
#' partial modeling results, but only members with usable Full models and
#' predictions can be selected for deployment.
#' @returns A list for use with \code{\link{esm_ensemble_modeling}} and
#' \code{\link{esm_projection}}, containing:
#' \item{mymodels}{Fitted bivariate models indexed by pair ID and run name.
#' With multiple algorithms, member keys have the form \code{<algorithm>.<pair ID>},
#' for example \code{RF.6}. Unavailable fits are \code{NULL}.}
#' \item{predictions}{Unrounded probabilities on the 0--1 scale, one matrix
#' per member with observations in rows and runs (including \code{Full}) in
#' columns. Member keys match \code{mymodels}. Unavailable predictions are
#' \code{NA}; subsequent ensemble construction and projection use a rounded
#' 0--1000 scale.}
#' \item{pairs, which.biva}{Predictor names for each pair and the selected pair indices.}
#' \item{case.weights}{Observation weights used for fitting.}
#' \item{calib.lines, NbRunEval}{Calibration membership, including the all-\code{TRUE}
#' \code{Full} column, and the number of evaluation runs.}
#' \item{failures}{A data frame recording \code{algorithm}, \code{pair.id},
#' \code{run}, \code{stage} (fitting, convergence or prediction) and \code{reason}.
#' It has no rows when all runs succeed.}
#' \item{weighting.score}{The evaluation metric used for ensemble weighting.}
#' \item{backend, modeling.id, models}{The backend identifier (\code{"native"}),
#' modeling identifier and fitted algorithms.}
#' \item{data}{The supplied response, predictors and species name.}
#' \item{wd}{The normalized export directory, or \code{NULL} when no exports are requested.}
#' @section Files and side effects:
#'
#' With \code{outdir = NULL}, creates no workspace or persistent files.
#' An explicit \code{outdir} creates the export directory used by subsequent
#' ensemble modeling and projection calls. Fitted models are returned in memory;
#' save the result explicitly with \code{saveRDS} for use in a later session.
#' @author Frank Breiner \email{frank.breiner@wsl.ch} and Mirko Di Febbraro \email{mirkodifebbraro@gmail.com},
#' with contributions from Olivier Broennimann \email{olivier.broennimann@unil.ch},
#' Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
#' @references Lomba, A., L. Pellissier, C.F. Randin, J. Vicente, F. Moreira, J. Honrado and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant.
#' \emph{Biological Conservation}, \bold{143},2647-2657.
#'
#' Breiner F.T., A. Guisan, A. Bergamini and M.P. Nobis. 2015. Overcoming limitations of modelling rare species by using ensembles of small models. \emph{Methods in Ecology and Evolution}, \bold{6},1210-1218.
#'
#' Breiner F.T., Nobis M.P., Bergamini A., Guisan A. 2018. Optimizing ensembles of small models for predicting the distribution of species with few occurrences. \emph{Methods in Ecology and Evolution}. \doi{10.1111/2041-210X.12957}
#' @seealso \code{\link[ecospat]{esm_projection}}, \code{\link[ecospat]{esm_ensemble_modeling}},   \code{\link[ecospat]{esm_ensemble_projection}}, \code{\link[ecospat]{esm_ensemble_evaluation}},
#' \code{\link[ecospat]{esm_threshold}},\code{\link[ecospat]{esm_var_contrib}},
#' \code{\link[ecospat]{esm_response_plot}}
#' @examples # Species occurrence data and three environmental predictors.
#' data("ecospat_test_niche_inv", package = "ecospat")
#' predictor_names <- c("aetpet", "gdd", "p")
#' observations <- ecospat_test_niche_inv
#' observations <- observations[complete.cases(observations[,
#'   c("x", "y", "species_occ", predictor_names)]), ]
#' species_data <- list(response = as.numeric(observations$species_occ),
#'   predictors = observations[, predictor_names], species = "demo_species")
#'
#' # Fit all three pairs using two stratified calibration splits.
#' set.seed(42)
#' modeling <- esm_modeling(species_data, NbRunEval = 2,
#'   DataSplit = 70, models = "GLM", weighting.score = "AUC")
#' modeling$pairs
#'
#' # Construct the ensemble and examine per-run and pooled scores.
#' ensemble <- esm_ensemble_modeling(modeling)
#' ensemble$weights
#' ensemble$ESM.evaluations
#' ensemble$pooled.evaluation$result$ESM.evaluations
#'
#' # Optional: pool and evaluate each bivariate model separately.
#' pooled <- esm_ensemble_evaluation(modeling, ensemble,
#'   metrics = c("AUC", "MaxTSS"), EachSmallModels = TRUE)
#' pooled$ESM.evaluations.bivariate.models
#' @export ecospat.ESM.Modeling
ecospat.ESM.Modeling <- function(
    data,
    NbRunEval = NULL,
    DataSplit = NULL,
    DataSplitTable = NULL,
    Prevalence = 0.5,
    weighting.score,
    models,
    tune = FALSE,
    modeling.id = as.character(format(Sys.time(), "%s")),
    models.options = NULL,
    which.biva = NULL,
    parallel = FALSE,
    cleanup = FALSE,
    Yweights = NULL,
    outdir = NULL
) {
  if (!is.list(data) || isS4(data))
    stop("ecospat.ESM.Modeling requires native list input with response, predictors and species; legacy S4/BIOMOD.formated.data inputs are no longer supported")
  if (is.list(data) && !isS4(data)) {
    if (!length(models) || anyNA(models) || anyDuplicated(models) ||
        !all(models %in% c("GLM", "GAM", "RF", "GBM")) || tune || parallel || !is.null(models.options) || cleanup) {
      stop("Native ESM currently supports only untuned, sequential GLM, GAM, RF and GBM fitting")
    }
    if ("RF" %in% models && !requireNamespace("randomForest", quietly = TRUE)) {
      stop("Native RF requires the randomForest package")
    }
    if (!weighting.score %in% c("AUC", "TSS", "Boyce", "Kappa", "SomersD")) {
      stop("weighting score not supported")
    }
    response <- data$response
    predictors <- data$predictors
    if (!is.numeric(response) || !is.null(dim(response)) || length(response) == 0L ||
        anyNA(response) || !all(response %in% c(0, 1)) || length(unique(response)) != 2L) {
      stop("Native ESM requires a complete binary response containing both classes")
    }
    if (!is.data.frame(predictors) || nrow(predictors) != length(response) ||
        ncol(predictors) < 2L || anyNA(names(predictors)) || anyDuplicated(names(predictors)) ||
        any(!nzchar(names(predictors))) || "response" %in% names(predictors) ||
        !all(vapply(predictors, is.numeric, logical(1))) ||
        any(!is.finite(as.matrix(predictors)))) {
      stop("Native ESM requires complete, finite numeric predictors with unique names, excluding 'response'")
    }
    if (!is.character(data$species) || length(data$species) != 1L ||
        is.na(data$species) || !nzchar(data$species)) {
      stop("Native ESM requires a species name")
    }
    if (is.null(DataSplitTable)) {
      if (!is.numeric(NbRunEval) || length(NbRunEval) != 1L || !is.finite(NbRunEval) ||
          NbRunEval < 1 || NbRunEval != floor(NbRunEval)) {
        stop("NbRunEval must be a positive integer when DataSplitTable is omitted")
      }
      if (!is.numeric(DataSplit) || length(DataSplit) != 1L || !is.finite(DataSplit) ||
          DataSplit <= 0 || DataSplit >= 100) {
        stop("DataSplit must be a percentage strictly between 0 and 100 when DataSplitTable is omitted")
      }
      pres <- which(response == 1)
      abs <- which(response == 0)
      sizes <- round(c(length(pres), length(abs)) * DataSplit / 100)
      if (any(sizes < 1 | sizes >= c(length(pres), length(abs)))) {
        stop("DataSplit must leave both response classes in calibration and validation after rounding")
      }
      calib.lines <- matrix(FALSE, nrow(predictors), NbRunEval,
                            dimnames = list(rownames(predictors), paste0("RUN", seq_len(NbRunEval))))
      for (run in seq_len(NbRunEval)) {
        # Preserve the historical draw order and caller's RNG stream.
        calib.lines[sample(pres, size = sizes[1]), run] <- TRUE
        calib.lines[sample(abs, size = sizes[2]), run] <- TRUE
      }
    } else {
      if (!(is.matrix(DataSplitTable) || is.data.frame(DataSplitTable))) {
        stop("DataSplitTable must be a logical matrix or data frame")
      }
      calib.lines <- as.matrix(DataSplitTable)
    }
    if (!is.logical(calib.lines) || anyNA(calib.lines) ||
        nrow(calib.lines) != length(response) || ncol(calib.lines) == 0L) {
      stop("DataSplitTable must be logical, without missing values, with one row per observation")
    }
    observation.ids <- rownames(predictors)
    partition.ids <- rownames(calib.lines)
    if (is.null(observation.ids) || anyNA(observation.ids) ||
        any(!nzchar(observation.ids)) || anyDuplicated(observation.ids) ||
        (!is.null(partition.ids) && (anyNA(partition.ids) ||
          any(!nzchar(partition.ids)) || anyDuplicated(partition.ids) ||
          !setequal(partition.ids, observation.ids)))) {
      stop("DataSplitTable observation identities must be unique, non-empty and match the predictor rows")
    }
    # Resolve membership once, before fitting; retain the same identities for pooling.
    if (!is.null(partition.ids)) {
      calib.lines <- calib.lines[match(observation.ids, partition.ids), , drop = FALSE]
    }
    rownames(calib.lines) <- observation.ids
    if (is.null(colnames(calib.lines))) colnames(calib.lines) <- paste0("RUN", seq_len(ncol(calib.lines)))
    if (anyNA(colnames(calib.lines)) || any(!nzchar(colnames(calib.lines))) ||
        anyDuplicated(colnames(calib.lines)) || "Full" %in% colnames(calib.lines)) {
      stop("Calibration run names must be unique, non-empty and different from 'Full'")
    }
    NbRunEval <- ncol(calib.lines)
    calib.lines <- cbind(calib.lines, Full = TRUE)
    combinations <- combn(names(predictors), 2)
    if (is.null(which.biva)) which.biva <- seq_len(ncol(combinations))
    if (!is.numeric(which.biva) || length(which.biva) == 0L || anyNA(which.biva) ||
        any(!is.finite(which.biva)) || any(which.biva != floor(which.biva)) ||
        any(which.biva < 1 | which.biva > ncol(combinations)) || anyDuplicated(which.biva)) {
      stop("which.biva must contain distinct valid predictor-pair indices")
    }
    pairs <- combinations[, which.biva, drop = FALSE]
    colnames(pairs) <- as.character(which.biva)

    # Match biomod2's full-dataset prevalence weighting, including integer rounding.
    weights <- Yweights
    if (is.null(weights)) {
      if (is.null(Prevalence)) Prevalence <- 0.5
      if (length(Prevalence) != 1L || !is.finite(Prevalence) || Prevalence <= 0 || Prevalence >= 1) {
        stop("Prevalence must be between zero and one")
      }
      n.pres <- sum(response == 1)
      n.abs <- sum(response == 0)
      weights <- rep(1, length(response))
      if (n.abs > n.pres) {
        weights[response == 1] <- Prevalence * n.abs / (n.pres * (1 - Prevalence))
      } else {
        weights[response == 0] <- n.pres * (1 - Prevalence) / (Prevalence * n.abs)
      }
      weights <- round(weights * 10)
    }
    if (!is.numeric(weights) || length(weights) != length(response) ||
        any(!is.finite(weights)) || any(weights < 0)) {
      stop("Yweights must provide one finite, nonnegative weight per observation")
    }
    if ("RF" %in% models && any(weights <= 0)) {
      stop("Native RF requires strictly positive observation weights")
    }
    mymodels <- predictions <- list()
    failures <- data.frame(algorithm = character(), pair.id = character(), run = character(),
                           stage = character(), reason = character(), stringsAsFactors = FALSE)
    successful.runs <- 0L
    for (algorithm in models) {
      for (pair.id in colnames(pairs)) {
        key <- if (length(models) == 1L) pair.id else paste(algorithm, pair.id, sep = ".")
        pair.names <- pairs[, pair.id]
        terms <- paste0("`", pair.names, "`")
        if (algorithm == "GLM") {
          formula <- stats::reformulate(as.vector(rbind(terms, paste0("I(", terms, "^2)"))), response = "response")
        } else if (algorithm == "GAM") {
          formula <- stats::reformulate(paste0("s(", terms, ")"), response = "response",
                                        env = asNamespace("mgcv"))
        } else {
          formula <- stats::reformulate(terms, response = "response")
        }
        pair.data <- data.frame(response = response, predictors[, pair.names, drop = FALSE],
                                check.names = FALSE)
        if (algorithm == "RF") pair.data$response <- factor(response, levels = c(0, 1))
        mymodels[[key]] <- setNames(vector("list", ncol(calib.lines)), colnames(calib.lines))
        predictions[[key]] <- matrix(NA_real_, nrow(predictors), ncol(calib.lines),
                                      dimnames = list(rownames(predictors), colnames(calib.lines)))
        for (run in colnames(calib.lines)) {
          rows <- calib.lines[, run]
          if (length(unique(response[rows & weights > 0])) != 2L) {
            stop(algorithm, " pair ", pair.id, ", run ", run, ": calibration requires both response classes with positive weights")
          }
          stage <- "fitting"
          result <- tryCatch({
            fit <- {
              if (algorithm == "GLM") {
                stats::glm(formula, data = pair.data[rows, , drop = FALSE],
                           family = stats::binomial("logit"), weights = weights[rows],
                           mustart = rep(0.5, sum(rows)), na.action = stats::na.fail,
                           control = stats::glm.control(epsilon = 1e-8, maxit = 50))
              } else if (algorithm == "GAM") {
                # Match bigboss's smooths and UBRE fitting for binomial responses.
                do.call(mgcv::gam, list(formula = formula, data = pair.data[rows, , drop = FALSE],
                          family = stats::binomial("logit"), weights = weights[rows],
                          method = "GCV.Cp", optimizer = c("outer", "newton"),
                          control = mgcv::gam.control(epsilon = 1e-6, maxit = 100, trace = FALSE),
                          na.action = stats::na.fail))
              } else if (algorithm == "RF") {
                randomForest::randomForest(formula, data = pair.data[rows, , drop = FALSE],
                  weights = weights[rows], ntree = 500, mtry = 2, nodesize = 5,
                  replace = TRUE, sampsize = sum(rows), na.action = stats::na.fail)
              } else {
                # gbmDoFold prints CV progress even with verbose = FALSE.
                gbm.output <- utils::capture.output(
                  fit <- do.call(gbm::gbm, list(formula = formula, data = pair.data[rows, , drop = FALSE],
                  distribution = "bernoulli", weights = weights[rows], n.trees = 2500,
                  interaction.depth = 7, n.minobsinnode = 5, shrinkage = 0.001,
                  bag.fraction = 0.5, train.fraction = 1, cv.folds = 3,
                  keep.data = FALSE, verbose = FALSE, class.stratify.cv = NULL, n.cores = 1)))
                gbm.output <- gbm.output[!grepl("^CV: [0-9]+[[:space:]]*$|^[[:space:]]*$", gbm.output)]
                if (length(gbm.output)) cat(gbm.output, sep = "\n")
                fit$n.trees_optim <- gbm::gbm.perf(fit, method = "cv", plot.it = FALSE)
                if (length(fit$n.trees_optim) != 1L || !is.finite(fit$n.trees_optim) ||
                    fit$n.trees_optim < 1 || fit$n.trees_optim > fit$n.trees) {
                  stop("GBM cross-validation did not select a valid tree count")
                }
                fit
              }
            }
            stage <- "convergence"
            if (algorithm %in% c("GLM", "GAM") && !isTRUE(fit$converged)) {
              stop("fit did not converge")
            }
            # Retain a successful fit even if prediction subsequently fails.
            mymodels[[key]][run] <- list(fit)
            stage <- "prediction"
            pred <- if (algorithm == "RF") {
              stats::predict(fit, newdata = predictors, type = "prob")[, "1"]
            } else if (algorithm == "GBM") {
              stats::predict(fit, newdata = predictors, n.trees = fit$n.trees_optim, type = "response")
            } else stats::predict(fit, newdata = predictors, type = "response")
            if (!is.numeric(pred) || length(dim(pred)) > 1L || length(pred) != nrow(predictors)) {
              stop("prediction must be a numeric vector with one value per observation")
            }
            if (any(!is.finite(pred)) || any(pred < 0 | pred > 1)) {
              stop("prediction must contain finite probabilities in [0, 1]")
            }
            pred
          }, error = function(e) e)
          if (inherits(result, "error")) {
            failures[nrow(failures) + 1L, ] <- list(algorithm, pair.id, run, stage, conditionMessage(result))
          } else {
            predictions[[key]][, run] <- result
            successful.runs <- successful.runs + 1L
          }
        }
      }
    }
    if (nrow(failures)) {
      details <- paste0(failures$algorithm, " pair ", failures$pair.id, ", run ", failures$run,
                        " (", failures$stage, "): ", failures$reason)
      summary <- paste(head(details, 3L), collapse = "; ")
      if (length(details) > 3L) summary <- paste0(summary, "; ", length(details) - 3L, " further failures")
      if (!successful.runs) stop("No usable native ESM models: all ", nrow(failures),
                                 " model runs failed; ", summary, call. = FALSE)
      warning("Native ESM: ", nrow(failures), " model run(s) unavailable; ", summary, call. = FALSE)
    }
    if (!is.null(outdir)) {
      dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
      outdir <- normalizePath(outdir, mustWork = TRUE)
    }
    return(list(backend = "native", modeling.id = modeling.id, models = models,
                calib.lines = calib.lines, NbRunEval = NbRunEval, data = data,
                which.biva = which.biva, pairs = pairs, mymodels = mymodels,
                predictions = predictions, case.weights = weights, weighting.score = weighting.score,
                wd = outdir, failures = failures))
  }

}

############################
# b)  ecospat.ESM.Projection    projects simple bivariate models on new.env.
############################

# Project Full-data members onto named tabular or SpatRaster predictors.
# See ?ecospat.ESM.Projection for arguments, missing-data rules and saved-file metadata.

## Authors:
# Frank Breiner <frank.breiner@unil.ch>
# with the updates of Flavien Collart

## References
# Lomba, A., L. Pellissier, C. F. Randin, J. Vicente, F. Moreira, J. Honrado, and A. Guisan. 2010. Overcoming the rare species modeling paradox: A novel hierarchical framework applied to an Iberian endemic plant. Biological Conservation 143:2647-2657.
# Breiner F.T., Guisan A., Bergamini A., Nobis M.P. (2015): Overcoming limitations of modeling rare species by using ensembles of small models. Methods in Ecology and Evolution, 6: 1210-1218. doi: 10.1111/2041-210X.12403

##See Also
# ecospat.ESM.Modeling; ecospat.ESM.EnsembleModeling; ecospat.ESM.EnsembleProjection

#' @name esm_projection
#' @usage esm_projection(
#'   ESM.modeling.output,
#'   new.env,
#'   name.env = NULL,
#'   models = NULL,
#'   parallel = FALSE,
#'   cleanup = FALSE
#' )
#'
#' ecospat.ESM.Projection(
#'   ESM.modeling.output,
#'   new.env,
#'   name.env = NULL,
#'   models = NULL,
#'   parallel = FALSE,
#'   cleanup = FALSE
#' )
#' @title Project Bivariate Models onto New Environments
#' @description Projects fitted bivariate models onto new environmental observations or
#' rasters for ensembles of small models (ESMs).
#' @param ESM.modeling.output A fitted-model list returned by \code{\link{esm_modeling}}.
#' @param new.env Projection predictors as a numeric \code{data.frame},
#' \code{matrix} or \code{SpatRaster}. Column or layer names must include
#' all predictors in the fitted pairs. Required raster layer names must
#' be unique. Predictor order need not match the fitting data.
#' Missing values are allowed; required tabular predictors must not
#' contain infinite values.
#' @param name.env Environment identifier, for example \code{"current"} or
#' \code{"future"}. \code{NULL} uses \code{"projection"}. If exporting
#' multiple projections to the same directory, use distinct names.
#' @param models One or more distinct fitted algorithms from \code{GLM}, \code{GAM}, \code{RF} and \code{GBM}. \code{NULL} selects all fitted algorithms.
#' @param parallel Logical; must be \code{FALSE}. Projection is sequential.
#' @param cleanup Retained for compatibility; must be \code{FALSE}.
#' @details Projection uses only the models fitted to all observations (\code{Full})
#' by \code{\link{esm_modeling}}, not the models fitted to calibration
#' subsets. It predicts each available bivariate member of the requested
#' algorithms, without weighting or combining the predictions. Use
#' \code{\link{esm_ensemble_projection}} afterwards with the matching
#' ensemble weights.
#'
#' The required predictors must have the same meaning and units as in the
#' fitting data. Each member selects its two predictors by name.
#' Missing values in either predictor give missing member predictions,
#' independently of the values in unrelated predictors.
#'
#' Member predictions are probabilities multiplied by 1,000 and rounded.
#' GLM and GAM use fitted response probabilities, including null-deviance
#' fits; RF and GBM use the fitting-specific prediction settings described
#' in \code{\link{esm_modeling}}. Raster prediction uses terra's block
#' processing and preserves extent, resolution, coordinate reference system
#' and cell order.
#'
#' At least one member must be projectable. Unavailable Full models and
#' projection failures are recorded in the \code{native.projection}
#' attribute. A member must return one finite probability between 0 and 1
#' for each row or raster cell with both required predictors available.
#' Each selected positive-weight member must be recoverable when constructing
#' the final ensemble; failure of an excluded member need not prevent
#' ensemble projection.
#' @returns A list for use with \code{\link{esm_ensemble_projection}}, containing:
#' \item{member.predictions}{Named list of member predictions on the rounded
#' 0--1000 scale, indexed by algorithm and original pair identity (e.g.,
#' \code{GLM.ESM.BIOMOD.1}). Elements are named numeric vectors for tabular
#' inputs or single-layer \code{SpatRaster} objects for raster inputs.
#' Ensemble projection uses these values directly.}
#' \item{pred.biva}{Paths to the bivariate predictions: GeoTIFF files for raster
#' inputs, or RData files containing named \code{map} vectors for tabular inputs.
#' Empty when no export directory is requested.}
#' \item{proj.name, name.env}{The projection identifier and environment name.}
#' \item{modeling.id, models, which.biva}{The modeling identifier, projected
#' algorithms and selected predictor-pair indices.}
#' \item{NbRunEval}{The number of evaluation runs in the modeling result.}
#' \item{new.env.raster}{Whether the projection uses raster predictors.}
#' \item{wd}{The export directory, or \code{NULL} when no exports are requested.}
#' The \code{native.projection} attribute records observation identities
#' or raster geometry, unavailable members, and rows with missing required
#' predictors in tabular projections.
#' @section Files and side effects:
#'
#' By default, no persistent files are created. Raster predictions may use
#' temporary backing files managed by terra.
#'
#' If \code{outdir} was supplied to \code{esm_modeling}, member
#' predictions are also saved as GeoTIFFs (rasters) or RData files containing
#' named \code{map} vectors (tabular predictions); paths are returned in
#' \code{pred.biva}. Raster projection metadata is saved in
#' \code{ESM_Projections.<name>.<id>.out}, an RData-format archive
#' containing file references rather than the returned raster objects.
#' Tabular metadata is returned only. Existing files of the same name are
#' overwritten. These exports are optional, not required for the default
#' projection workflow.
#'
#' Use \code{saveRDS} to retain returned tabular predictions across sessions,
#' or \code{terra::writeRaster} to save durable raster outputs.
#' @section Example workflow:
#'
#' After running the example in \code{\link{esm_modeling}}, project the
#' Full models at the observation sites:
#' \preformatted{
#' members <- esm_projection(modeling, species_data$predictors)
#' head(members$member.predictions[[1]] / 1000)
#' }
#' For a spatial projection, supply a \code{SpatRaster} with the required named
#' predictor layers instead of the predictor table. Combine either type of
#' projection using \code{\link{esm_ensemble_projection}}.
#' @author Frank Breiner \email{frank.breiner@wsl.ch},
#' with contributions from Olivier Broennimann \email{olivier.broennimann@unil.ch},
#' Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
#' @references Lomba, A., L. Pellissier, C.F. Randin, J. Vicente, F. Moreira, J. Honrado and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant. \emph{Biological Conservation}, \bold{143},2647-2657.
#'
#' Breiner F.T., A. Guisan, A. Bergamini and M.P. Nobis. 2015. Overcoming limitations of modelling rare species by using ensembles of small models. \emph{Methods in Ecology and Evolution}, \bold{6},1210-1218.
#'
#' Breiner F.T., Nobis M.P., Bergamini A., Guisan A. 2018. Optimizing ensembles of small models for predicting the distribution of species with few occurrences. \emph{Methods in Ecology and Evolution}. \doi{10.1111/2041-210X.12957}
#' @seealso \code{\link{esm_modeling}},
#' \code{\link{esm_ensemble_modeling}},
#' \code{\link{esm_ensemble_projection}}
#' @export ecospat.ESM.Projection
ecospat.ESM.Projection <- function(ESM.modeling.output, new.env, name.env = NULL, models = NULL, parallel = FALSE, cleanup = FALSE) {
  if (!is.list(ESM.modeling.output) || isS4(ESM.modeling.output) ||
      !identical(ESM.modeling.output$backend, "native"))
    stop("ecospat.ESM.Projection requires a native fitted object from ecospat.ESM.Modeling; legacy S4/biomod2 projection inputs are no longer supported")
  if (identical(ESM.modeling.output$backend, "native")) {
    if (is.null(models)) models <- ESM.modeling.output$models
    if (!length(models) || anyNA(models) || anyDuplicated(models) ||
        !all(models %in% ESM.modeling.output$models) || parallel || cleanup) {
      stop("Native projection requires fitted algorithms and sequential prediction")
    }
    if ("RF" %in% models && !requireNamespace("randomForest", quietly = TRUE))
      stop("Native RF requires the randomForest package")
    if (is.matrix(new.env)) new.env <- as.data.frame(new.env)
    raster <- inherits(new.env, "SpatRaster")
    required <- unique(as.vector(ESM.modeling.output$pairs))
    if (raster) {
      if (!all(required %in% names(new.env)) ||
          anyDuplicated(names(new.env)[names(new.env) %in% required])) {
        stop("Native raster projection requires uniquely named fitted predictor layers")
      }
    } else if (!is.data.frame(new.env) || !all(required %in% names(new.env)) ||
        !all(vapply(new.env[, required, drop = FALSE], is.numeric, logical(1))) ||
        any(is.infinite(as.matrix(new.env[, required, drop = FALSE])))) {
      stop("Native projection requires numeric fitted predictors without infinite values")
    }
    if (is.null(name.env)) name.env <- "projection"
    predict.member <- function(model, data) {
      # terra may inspect a block containing only missing predictor cells.
      present <- stats::complete.cases(data)
      result <- rep(NA_real_, nrow(data))
      if (!any(present)) return(result)
      data <- data[present, , drop = FALSE]
      if (any(!is.finite(as.matrix(data)))) stop("nonfinite required predictor values")
      prediction <- if (algorithm == "RF") {
        stats::predict(model, newdata = data, type = "prob")[, "1"]
      } else if (algorithm == "GBM") {
        stats::predict(model, newdata = data, n.trees = model$n.trees_optim, type = "response")
      } else stats::predict(model, newdata = data, type = "response")
      if (!is.numeric(prediction) || length(dim(prediction)) > 1L || length(prediction) != nrow(data)) {
        stop("prediction must have one probability per observation")
      }
      if (any(!is.finite(prediction)) || any(prediction < 0 | prediction > 1)) {
        stop("prediction must contain finite probabilities in [0, 1]")
      }
      result[present] <- round(prediction * 1000)
      result
    }
    export <- !is.null(ESM.modeling.output$wd)
    files <- unavailable <- character()
    member.predictions <- list()
    missing.rows <- list()
    failures <- ESM.modeling.output$failures
    for (algorithm in models) {
      for (pair.id in colnames(ESM.modeling.output$pairs)) {
        key <- if (length(ESM.modeling.output$models) == 1L) pair.id else paste(algorithm, pair.id, sep = ".")
        id <- paste0(algorithm, ".ESM.BIOMOD.", pair.id)
        fits <- ESM.modeling.output$mymodels[[key]]
        fit <- if (is.list(fits)) fits[["Full"]]
        recorded <- if (!is.null(failures)) failures[failures$algorithm == algorithm &
          failures$pair.id == pair.id & failures$run == "Full", , drop = FALSE]
        reason <- NULL
        if (!is.null(recorded) && nrow(recorded)) {
          reason <- paste0("recorded Full ", recorded$stage[1], " failure: ", recorded$reason[1])
        } else if (!is.list(fit) || !inherits(fit, switch(algorithm, GLM = "glm", GAM = "gam",
                    RF = "randomForest", GBM = "gbm"))) {
          reason <- "missing or invalid Full-data model"
        } else if (algorithm %in% c("GLM", "GAM") && !isTRUE(fit$converged)) {
          reason <- "Full-data model did not converge"
        } else if (algorithm == "GBM" && (!is.numeric(fit$n.trees_optim) ||
                   length(fit$n.trees_optim) != 1L ||
                   !is.finite(fit$n.trees_optim) || fit$n.trees_optim < 1 ||
                   !is.numeric(fit$n.trees) || length(fit$n.trees) != 1L ||
                   !is.finite(fit$n.trees) || fit$n.trees_optim > fit$n.trees)) {
          reason <- "invalid Full-data GBM optimal tree count"
        }
        if (!is.null(reason)) {
          unavailable[id] <- reason
          next
        }
        basename <- paste0("proj_", name.env, ".", algorithm, ".ESM.BIOMOD.",
                           pair.id, ".", ESM.modeling.output$modeling.id)
        file <- character()
        if (export && raster) {
          folder <- file.path(ESM.modeling.output$wd, paste0("ESM.BIOMOD.", pair.id),
            paste0("proj_", name.env, ".ESM.BIOMOD.", pair.id, ".", ESM.modeling.output$modeling.id))
          dir.create(folder, recursive = TRUE, showWarnings = FALSE)
          file <- file.path(folder, paste0(basename, ".tif"))
        } else if (export) file <- file.path(ESM.modeling.output$wd, paste0(basename, ".RData"))
        existed <- export && file.exists(file)
        error <- tryCatch({
          if (raster) {
            # Only this pair's predictors determine its spatial mask.
            map <- terra::predict(new.env[[ESM.modeling.output$pairs[, pair.id]]], fit,
              fun = predict.member, na.rm = TRUE, index = 1, filename = "",
              wopt = list(names = sub("^proj_", "", basename)))
            if (export) terra::writeRaster(map, file, overwrite = TRUE)
          } else {
            pair.env <- new.env[, ESM.modeling.output$pairs[, pair.id], drop = FALSE]
            map <- predict.member(fit, pair.env)
            names(map) <- rownames(new.env)
            missing.rows[[id]] <- names(map)[!stats::complete.cases(pair.env)]
            if (export) save(map, file = file)
          }
          NULL
        }, error = function(e) conditionMessage(e))
        if (!is.null(error)) {
          unavailable[id] <- paste0("Full-data projection failed: ", error)
          if (export && !existed) unlink(file)
        } else {
          files <- c(files, file)
          member.predictions[[id]] <- map
        }
      }
    }
    if (!length(member.predictions)) stop("No usable native Full-data projections; ",
      sub("[.]ESM[.]BIOMOD[.]", " pair ", names(unavailable)[1]), ": ", unavailable[1])
    if (length(unavailable)) warning("Unavailable native projection members: ",
      paste(paste0(sub("[.]ESM[.]BIOMOD[.]", " pair ", names(unavailable)), ": ", unavailable), collapse = "; "))
    output <- list(proj.name = name.env, modeling.id = ESM.modeling.output$modeling.id,
                models = models, pred.biva = files, NbRunEval = ESM.modeling.output$NbRunEval,
                name.env = name.env, new.env.raster = raster, wd = ESM.modeling.output$wd,
                which.biva = ESM.modeling.output$which.biva)
    # Record observation identities, geometry and missing rows for saved-file validation.
    attr(output, "native.projection") <- list(observations = if (!raster) rownames(new.env),
      geometry = if (raster) list(dim = c(terra::nrow(new.env), terra::ncol(new.env)),
        extent = as.vector(terra::ext(new.env)), crs = terra::crs(new.env)), unavailable = unavailable, missing.rows = missing.rows)
    if (export && raster) save(output, file = file.path(output$wd,
      paste("ESM_Projections", name.env, output$modeling.id, "out", sep = ".")))
    output$member.predictions <- member.predictions
    return(output)
  }
}

############################
# c)  ecospat.ESM.EnsembleModeling		Evaluates and averages simple bivariate models to	ESMs
############################


#Description
## Evaluates and averages simple bivariate models  by weighted means to Ensemble Small Models as in Lomba et al. 2010 and Breiner et al. 2015.

# See ?ecospat.ESM.EnsembleModeling for weighting, eligibility and outputs.
# Member and algorithm weights use validation scores from individual runs,
# not pooled scores.

## Authors:
# Frank Breiner
# With the updates of Flavien Collart

## References
#Lomba, A., L. Pellissier, C. F. Randin, J. Vicente, F. Moreira, J. Honrado, and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant. Biological Conservation 143:2647-2657.
# Breiner, F. T., Guisan, A., Bergamini, A. & Nobis, M. P. (2015). Overcoming limitations of modelling rare species by using ensembles of small models. Methods in Ecology and Evolution, 6, 1210-1218. DOI: 10.1111/2041-210X.12403.

## See also
# ecospat.ESM.Modeling

#' @name esm_ensemble_modeling
#' @usage esm_ensemble_modeling(
#'   ESM.modeling.output,
#'   weighting.score,
#'   threshold = NULL,
#'   models = NULL,
#'   pooled.evaluation = TRUE
#' )
#'
#' ecospat.ESM.EnsembleModeling(
#'   ESM.modeling.output,
#'   weighting.score,
#'   threshold = NULL,
#'   models = NULL,
#'   pooled.evaluation = TRUE
#' )
#' @title Construct and Evaluate Ensembles of Small Models
#' @description Evaluates bivariate models on held-out observations, selects and weights
#' models, and combines them into algorithm-level and, optionally,
#' mixed-algorithm ensembles (Lomba et al., 2010; Breiner et al., 2015).
#' @param ESM.modeling.output A modeling result list returned by \code{\link[ecospat]{esm_modeling}}.
#' @param weighting.score Evaluation metric for ensemble weighting: \code{"AUC"}, \code{"TSS"}, \code{"Boyce"}, \code{"Kappa"} or \code{"SomersD"}. If omitted, uses the metric stored in \code{ESM.modeling.output}.
#' @param threshold Single finite numeric cutoff for selecting bivariate-model
#' and algorithm-level weights. \code{NULL} uses 0.5 for AUC and 0 for the
#' other metrics. Only strictly positive weights above the cutoff are eligible.
#' @param models One or more distinct fitted algorithms from \code{"GLM"}, \code{"GAM"}, \code{"RF"} and \code{"GBM"}. \code{NULL} selects all fitted algorithms.
#' @param pooled.evaluation Logical indicating whether to evaluate predictions
#' pooled across runs in addition to the per-run evaluations. Defaults to
#' \code{TRUE}; pooling does not affect model selection or weights.
#' @details Use this function after \code{\link{esm_modeling}} to construct
#' ensembles from fitted bivariate models. For each requested algorithm,
#' eligible bivariate predictions are combined using validation-based weights.
#' If multiple algorithms are selected, the algorithm-level ensembles are
#' also combined into a final ensemble (\code{EF}).
#'
#' Individual member probabilities are multiplied by 1,000 and rounded before
#' evaluation and aggregation. Unrounded fitting predictions remain available
#' in the modeling result. Rounding can introduce ties and affect scores
#' and weights.
#' @section Member evaluation and weighting:
#'
#' Weights are based on the mean performance of each bivariate member across
#' evaluation runs (excluding the Full-data fit). The selected metric determines
#' how these scores are calculated:
#' \describe{
#'   \item{AUC}{Validation AUCs are rounded to three decimals, averaged across
#'   available runs and rounded to four decimals.}
#'   \item{SomersD}{Twice the four-decimal mean AUC minus one.}
#'   \item{TSS and Kappa}{For each run, the selected metric is optimized on
#'   calibration predictions using a rounded 100-point prediction-range
#'   threshold grid (with special handling for constant predictions and
#'   short grids). The median of tied optimal cutoffs is applied to the
#'   validation predictions. Validation scores are rounded to three decimals,
#'   and their available-run mean to four decimals.}
#'   \item{Boyce}{Calculated from held-out predictions and the predictions
#'   at held-out presences, using \code{\link{boyce}}. The mean of
#'   available validation scores is rounded to four decimals.}
#' }
#' Undefined or unavailable validation scores are omitted from the mean.
#' A member with no defined validation score receives no weight.
#' The same pair weights are used for each run and the Full-data ensemble.
#'
#' A member is eligible only when its weight is finite, strictly positive and
#' above \code{threshold}, and its Full-data fit and predictions are usable
#' (with no recorded Full failure). Every requested algorithm must retain at
#' least one eligible pair. Within a run, weights are renormalized over members
#' with available predictions; if none are available, predictions remain
#' \code{NA}. Calibration and validation diagnostics are retained for
#' unavailable or excluded members where calculable.
#'
#' Single-algorithm ensembles return only the retained member weights.
#' Mixed-algorithm ensembles also retain named zero weights for evaluated
#' members with usable Full fits and predictions that fail the weight
#' selection rule; members with undefined weights or unavailable Full results
#' are omitted. This distinction matters for
#' \code{\link{esm_var_contrib}}.
#' @section Algorithm-level and mixed ensembles:
#'
#' Each algorithm-level ensemble is evaluated separately on the held-out
#' observations of each run. AUC is direction-preserving (values below 0.5
#' are retained and ties receive half credit); SomersD is signed
#' (2 AUC minus 1). AUC standard errors use the rank-based definition.
#'
#' For these ensemble-level scores, the validation cutoff maximizes
#' sensitivity plus specificity (\code{MaxSens+Spec}); Kappa is evaluated
#' at that same cutoff, rather than at its own optimum. These are descriptive
#' held-out evaluation scores, not scores using a cutoff independently
#' selected on calibration data. This differs from the bivariate TSS and
#' Kappa weighting procedure described above.
#'
#' When multiple algorithms are selected, the mean available per-run score
#' for the selected weighting metric determines each algorithm's weight.
#' Nonfinite, nonpositive and below-or-equal-threshold weights are excluded
#' (set to zero); construction stops if no positive algorithm weight remains.
#' The final ensemble averages available algorithm-level predictions, with
#' weights matched by algorithm identity and renormalized at each observation.
#' @section Pooled evaluation:
#'
#' By default, \code{\link{esm_ensemble_evaluation}} is called after
#' selection, weighting and per-run evaluation, using AUC, SomersD, Boyce,
#' MaxTSS and MaxKappa. It averages held-out predictions across runs for
#' each observation before scoring, excluding observations never held out.
#' This evaluation does not refit models, draw additional random numbers,
#' replace per-run scores or determine weights.
#'
#' Pooled MaxTSS and MaxKappa each optimize their cutoff on the pooled
#' observations. The mixed-ensemble assessment pools each algorithm first,
#' then combines their pooled predictions using the stored algorithm weights.
#' Set \code{pooled.evaluation = FALSE} to disable automatic pooling.
#' \code{\link{ccv_modeling}} uses per-run evaluation without
#' automatic ESM pooling. Call the standalone evaluator to choose different
#' metrics or also evaluate the individual small models.
#' @returns A list containing:
#' \item{species}{The species name.}
#' \item{ESM.fit}{A data frame containing the observed binary response
#' (\code{resp.var}) and rounded ensemble predictions on the 0--1000 scale.
#' Each run's predictions cover all modeling observations; \code{Full} columns
#' contain algorithm-level predictions from full-data fits. Run columns use
#' sequential labels \code{RUN1}, \code{RUN2}, etc.}
#' \item{ESM.evaluations}{A data frame of held-out ensemble scores for each
#' algorithm and run (and \code{EF} for mixed ensembles), including AUC, SomersD,
#' TSS, Kappa and Boyce. The \code{threshold} column is on the 0--1000 scale.
#' Full-data fits have no evaluation row.}
#' \item{weights}{Named bivariate-model weights based on the selected metric;
#' the stored values are not normalized to sum to one.}
#' \item{weights.EF}{Two-column table of algorithm identities and their
#' weights, included when multiple algorithms are selected.}
#' \item{failed}{Bivariate fitting, convergence or prediction failure records;
#' successful pairs have \code{"none"} entries.}
#' \item{bivariate.evaluations}{A data frame of calibration and validation
#' scores for the selected metric, retaining original pair and run identities
#' (and algorithm identities when the modeling result includes multiple
#' algorithms). Full-data records have no validation score.}
#' \item{pooled.evaluation}{A list with three components:
#' \describe{
#' \item{status}{\code{"computed"} for complete pooled results;
#' \code{"partial"} for incomplete coverage or undefined metrics;
#' \code{"unavailable"} when no usable pooled evaluation exists; or
#' \code{"disabled"} when pooling is disabled.}
#' \item{result}{Pooled scores and predictions in the format returned by
#' \code{\link{esm_ensemble_evaluation}}, or \code{NULL} when unavailable or disabled.}
#' \item{reason}{An explanation of the status, or \code{NULL} for computed results.}
#' }}
#' The per-run mixed \code{EF} predictions are included in \code{ESM.fit},
#' but there is no Full combined-EF column. For projection onto new environments,
#' combine the projected members using the stored weights with
#' \code{\link{esm_ensemble_projection}}. No member prediction files
#' are required when using the default in-memory projection workflow.
#' @section Files and side effects:
#'
#' With an explicit modeling \code{outdir}, saves the complete returned list as \code{output} in an RData-format \code{.out}
#' file in \code{ESM.modeling.output$wd}. Filenames begin with
#' \code{ESM_EnsembleModeling} and include the weighting score, threshold and
#' modeling identifier. Existing files with the same name are overwritten.
#' With the default \code{outdir = NULL}, no archive is written. Save the returned
#' list explicitly with \code{saveRDS} to retain it across sessions.
#' @author Frank Breiner \email{frank.breiner@wsl.ch},
#' with contributions from Olivier Broennimann \email{olivier.broennimann@unil.ch},
#' Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
#' @references Lomba, A., L. Pellissier, C.F. Randin, J. Vicente, F. Moreira, J. Honrado and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant. \emph{Biological Conservation}, \bold{143},2647-2657.
#'
#' Breiner F.T., A. Guisan, A. Bergamini and M.P. Nobis. 2015. Overcoming limitations of modelling rare species by using ensembles of small models. \emph{Methods in Ecology and Evolution}, \bold{6},1210-1218.
#'
#' Breiner F.T., Nobis M.P., Bergamini A., Guisan A. 2018. Optimizing ensembles of small models for predicting the distribution of species with few occurrences. \emph{Methods in Ecology and Evolution}. \doi{10.1111/2041-210X.12957}
#' @seealso \code{\link{esm_modeling}} (including a complete modeling and
#' evaluation example), \code{\link{esm_ensemble_evaluation}},
#' \code{\link{esm_ensemble_projection}},
#' \code{\link{esm_var_contrib}},
#' \code{\link{esm_threshold}}
#' @export ecospat.ESM.EnsembleModeling
ecospat.ESM.EnsembleModeling <- function(ESM.modeling.output, weighting.score, threshold = NULL, models=NULL, pooled.evaluation = TRUE){
  if (!is.list(ESM.modeling.output) || isS4(ESM.modeling.output) ||
      !identical(ESM.modeling.output$backend, "native"))
    stop("ecospat.ESM.EnsembleModeling requires a native modeling output from ecospat.ESM.Modeling; legacy S4/biomod2 ensemble inputs are no longer supported")
  if (!is.logical(pooled.evaluation) || length(pooled.evaluation) != 1L || is.na(pooled.evaluation))
    stop("pooled.evaluation must be a single logical value")
  native <- identical(ESM.modeling.output$backend, "native")
  if (native) {
    if (missing(weighting.score)) weighting.score <- ESM.modeling.output$weighting.score
    if (is.null(models)) models <- ESM.modeling.output$models
    if (!length(models) || anyNA(models) || anyDuplicated(models) ||
        !all(models %in% ESM.modeling.output$models) || !weighting.score %in% c("AUC", "TSS", "Kappa", "Boyce", "SomersD")) {
      stop("Native ensemble modeling supports fitted GLM/GAM/RF/GBM algorithms with AUC, TSS, Kappa, Boyce or SomersD weighting")
    }
    if (is.null(threshold)) threshold <- if (weighting.score == "AUC") 0.5 else 0
    if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold)) {
      stop("threshold must be a finite number")
    }
    iniwd <- getwd()
    response <- ESM.modeling.output$data$response
    species <- ESM.modeling.output$data$species
    calib.lines <- as.data.frame(ESM.modeling.output$calib.lines)
    NbRunEval <- ESM.modeling.output$NbRunEval
    pair.ids <- colnames(ESM.modeling.output$pairs)
    bivariate.evaluations <- NULL
    weights <- numeric()
    test.ESM <- NULL
    failures <- ESM.modeling.output$failures
    if (is.null(failures)) failures <- data.frame(algorithm = character(), pair.id = character(),
      run = character(), stage = character(), reason = character())
    for (algorithm in models) {
      keys <- if (length(ESM.modeling.output$models) == 1L) pair.ids else paste(algorithm, pair.ids, sep = ".")
      predictions <- ESM.modeling.output$predictions[keys]
      full.available <- logical(length(pair.ids))
      algorithm.weights <- setNames(numeric(length(pair.ids)), paste0(algorithm, ".ESM.BIOMOD.", pair.ids))
      for (i in seq_along(pair.ids)) {
        pair.id <- pair.ids[i]
        pred <- predictions[[i]]
        runs <- names(calib.lines)
        if (is.null(pred)) pred <- matrix(NA_real_, length(response), length(runs))
        if (!is.matrix(pred) || !is.numeric(pred) ||
            !identical(dim(pred), c(length(response), length(runs)))) {
          stop(algorithm, " pair ", pair.id, ": invalid prediction matrix dimensions")
        }
        if (!is.null(colnames(pred))) {
          if (anyDuplicated(colnames(pred)) || !setequal(colnames(pred), runs)) {
            stop(algorithm, " pair ", pair.id, ": prediction run identities do not match calibration")
          }
          pred <- pred[, runs, drop = FALSE]
        }
        ids <- rownames(ESM.modeling.output$data$predictors)
        if (!is.null(ids) && !is.null(rownames(pred))) {
          if (anyDuplicated(rownames(pred)) || !setequal(rownames(pred), ids)) {
            stop(algorithm, " pair ", pair.id, ": prediction observation identities do not match modeling data")
          }
          pred <- pred[ids, , drop = FALSE]
        }
        fits <- ESM.modeling.output$mymodels[[keys[i]]]
        available <- vapply(runs, function(run) {
          fit <- fits[[run]]
          registered <- !is.null(failures) && nrow(failures) > 0L &&
            any(failures$algorithm == algorithm & failures$pair.id == pair.id & failures$run == run)
          column <- match(run, runs)
          fit.valid <- inherits(fit, switch(algorithm, GLM = "glm", GAM = "gam",
            RF = "randomForest", GBM = "gbm"))
          converged <- !(algorithm %in% c("GLM", "GAM") && fit.valid &&
            !is.null(fit$converged) && !isTRUE(fit$converged))
          pred.valid <- all(is.finite(pred[, column]) & pred[, column] >= 0 & pred[, column] <= 1)
          if (!registered && (!fit.valid || !converged || !pred.valid)) {
            failures[nrow(failures) + 1L, ] <<- list(algorithm, pair.id, run,
              if (!fit.valid) "fitting" else if (!converged) "convergence" else "prediction",
              if (!fit.valid) "fitted model unavailable or invalid" else if (!converged)
                "fit did not converge" else "prediction unavailable or invalid")
          }
          !registered && fit.valid && converged && pred.valid
        }, logical(1))
        full.available[i] <- available["Full"]
        pred[, !available] <- NA_real_
        # Evaluate and aggregate member probabilities on the rounded 0--1000 scale.
        predictions[i] <- list(round(pred * 1000))
        validation <- rep(NA_real_, NbRunEval)
        for (run in seq_len(NbRunEval + 1L)) {
          rows <- calib.lines[, run]
          if (!available[run]) {
            calibration <- score <- NA_real_
          } else if (weighting.score %in% c("AUC", "SomersD")) {
            calibration <- .ecospat.evaluationScores(
              cbind(resp = response[rows], pred = predictions[[i]][rows, run] / 1000), "auc")[1, "AUC"]
            score <- NA_real_
            if (run <= NbRunEval) {
              if (length(unique(response[!rows])) == 2L) {
                score <- .ecospat.evaluationScores(
                  cbind(resp = response[!rows], pred = predictions[[i]][!rows, run] / 1000), "auc")[1, "AUC"]
              }
              validation[run] <- round(score, 3)
            }
          } else if (weighting.score == "Boyce") {
            calibration <- ecospat.boyce(predictions[[i]][rows, run],
              predictions[[i]][rows & response == 1, run], PEplot = FALSE)$cor
            score <- NA_real_
            if (run <= NbRunEval && any(!rows) && any(!rows & response == 1)) {
              score <- ecospat.boyce(predictions[[i]][!rows, run],
                predictions[[i]][!rows & response == 1, run], PEplot = FALSE)$cor
              validation[run] <- score
            }
          } else {
            # Calibration selects the cutoff; validation uses the same cutoff.
            binary.score <- function(obs, pred, cutoff) {
              if (length(unique(obs)) != 2L) return(NA_real_)
              positive <- pred >= cutoff
              sensitivity <- mean(positive[obs == 1])
              specificity <- mean(!positive[obs == 0])
              if (weighting.score == "TSS") return(sensitivity + specificity - 1)
              observed <- mean(obs == 1)
              expected <- mean(positive) * observed + mean(!positive) * (1 - observed)
              (mean(positive == obs) - expected) / (1 - expected)
            }
            fit <- predictions[[i]][rows, run]
            scale <- if (max(fit) <= 1) 1 else 1000
            digits <- if (scale == 1) 3 else 0
            if (length(unique(fit)) == 1L) {
              cutoffs <- round(c(mean(c(0, fit[1])), mean(c(scale, fit[1]))))
            } else {
              cutoffs <- unique(round(c(seq(min(fit), max(fit), length.out = 100),
                                        min(fit), max(fit)), digits))
              if (length(cutoffs) < 3L) {
                cutoffs <- round(c(min(fit) / 2, cutoffs, mean(c(scale, max(fit)))))
              }
            }
            scores <- vapply(cutoffs, function(cutoff)
              binary.score(response[rows], fit, cutoff), numeric(1))
            # Preserve historical arithmetic when identifying tied optimal cutoffs.
            scores <- 1 - abs(1 - scores)
            calibration <- score <- NA_real_
            if (any(is.finite(scores))) {
              calibration <- max(scores[is.finite(scores)])
              cutoff <- median(cutoffs[is.finite(scores) & scores == calibration])
              if (run <= NbRunEval) {
                score <- binary.score(response[!rows], predictions[[i]][!rows, run], cutoff)
              }
            }
            if (run <= NbRunEval) validation[run] <- round(score, 3)
          }
          if (!is.finite(calibration)) calibration <- NA_real_
          if (!is.finite(score)) score <- NA_real_
          if (weighting.score == "SomersD") {
            calibration <- 2 * round(calibration, 3) - 1
            score <- 2 * round(score, 3) - 1
          }
          evaluation <- data.frame(pair.id = as.integer(pair.id), RUN = names(calib.lines)[run],
                       calibration = round(calibration, 3), validation = round(score, 3), row.names = NULL)
          if (length(ESM.modeling.output$models) > 1L) evaluation$algorithm <- algorithm
          bivariate.evaluations <- rbind(bivariate.evaluations, evaluation)
        }
        if (any(!is.finite(validation))) {
          warning(algorithm, " pair ", pair.id, ": undefined ", weighting.score,
                  " validation scores omitted for runs: ",
                  paste(names(calib.lines)[which(!is.finite(validation))], collapse = ", "),
                  " (reduced evaluation coverage)")
        }
        algorithm.weights[i] <- if (any(is.finite(validation))) {
          round(mean(validation[is.finite(validation)]), 4)
        } else NA_real_
        if (weighting.score == "SomersD") algorithm.weights[i] <- 2 * algorithm.weights[i] - 1
      }
      evaluated <- is.finite(algorithm.weights) & full.available
      keep <- evaluated & algorithm.weights > threshold & algorithm.weights > 0
      if (!any(keep)) stop("No bivariate ", algorithm, "s have positive ", weighting.score,
        " weights above threshold with available Full models; unavailable Full pairs: ",
        paste(pair.ids[!full.available], collapse = ", "), "; no valid validation scores: ",
        paste(pair.ids[!is.finite(algorithm.weights)], collapse = ", "))
      if (any(!full.available)) warning(algorithm, ": unavailable Full models excluded for pairs: ",
                                       paste(pair.ids[!full.available], collapse = ", "))
      if (any(evaluated & !keep)) warning("Bivariate ", algorithm, "s excluded by the ", weighting.score, " threshold: ",
                              paste(pair.ids[evaluated & !keep], collapse = ", "))
      # Mixed contribution means count known evaluated exclusions as zeros.
      stored.weights <- algorithm.weights
      stored.weights[evaluated & !keep] <- 0
      stored.weights[!evaluated] <- NA_real_
      weights <- c(weights, if (length(models) > 1L) stored.weights[is.finite(stored.weights)]
                           else algorithm.weights[keep])
      algorithm.weights <- algorithm.weights[keep]
      predictions <- predictions[keep]
      algorithm.predictions <- matrix(NA_real_, length(response), NbRunEval + 1L,
        dimnames = list(NULL, c(paste0("RUN", seq_len(NbRunEval), "_", algorithm), paste0("Full_", algorithm))))
      for (run in seq_len(ncol(algorithm.predictions))) {
        members <- do.call(cbind, lapply(predictions, function(x) x[, run]))
        available <- vapply(seq_len(ncol(members)), function(j) all(is.finite(members[, j])), logical(1))
        if (!all(available)) warning(algorithm, ": reduced member coverage in run ",
          names(calib.lines)[run], " (", sum(available), "/", length(available), " eligible members)")
        if (any(available)) {
          algorithm.predictions[, run] <- apply(members[, available, drop = FALSE], 1,
            weighted.mean, w = algorithm.weights[available])
        }
      }
      test.ESM <- cbind(test.ESM, algorithm.predictions)
    }
    test.ESM <- as.data.frame(test.ESM)
    failed.mod <- lapply(pair.ids, function(id) {
      f <- if (!is.null(failures)) failures[failures$pair.id == id & failures$algorithm %in% models, , drop = FALSE]
      if (is.null(f) || !nrow(f)) return(paste0("ESM.BIOMOD.", id, ": none"))
      paste0("ESM.BIOMOD.", id, "_", f$run, "_", f$algorithm, " (", f$stage, "): ", f$reason)
    })
  }
  # Evaluate available columns independently; unavailable predictions never become zeros.
  evaluate.run <- function(DATA1, rows) {
    columns <- names(DATA1)[-(1:2)]
    EVAL1 <- data.frame(model = columns, threshold = NA_real_, sensitivity = NA_real_,
      specificity = NA_real_, Kappa = NA_real_, AUC = NA_real_, sensitivity.sd = NA_real_,
      specificity.sd = NA_real_, Kappa.sd = NA_real_, AUC.sd = NA_real_)
    obs <- DATA1[rows, 2]
    valid <- vapply(columns, function(column) length(obs) > 0L &&
      all(is.finite(obs)) && all(is.finite(DATA1[rows, column])), logical(1))
    if (length(unique(obs)) == 2L && any(valid)) {
      input <- DATA1[rows, c(names(DATA1)[1:2], columns[valid]), drop = FALSE]
      scores <- PresenceAbsence::presence.absence.accuracy(input,
        threshold = as.vector(PresenceAbsence::optimal.thresholds(input,
          opt.methods = "MaxSens+Spec")[-1], mode = "numeric"))
      # PresenceAbsence folds AUC below .5; retain its other metrics and rank-based SE.
      scores$AUC <- vapply(input[-(1:2)], function(prediction) {
        if (length(unique(prediction)) == 1L) return(0.5)
        .ecospat.evaluationScores(cbind(resp = obs, prediction = prediction), "auc")[1, "AUC"]
      }, numeric(1))
      scores <- scores[c(1, 2, 4:7, 9:12)]
      EVAL1[valid, ] <- scores
    }
    EVAL1$TSS <- EVAL1$sensitivity + EVAL1$specificity - 1
    EVAL1$SomersD <- EVAL1$AUC * 2 - 1
    EVAL1$Boyce <- EVAL1$MPA <- NA_real_
    for (column in columns[valid]) {
      if (any(obs == 1)) {
        EVAL1$MPA[EVAL1$model == column] <- ecospat.mpa(DATA1[rows & DATA1[, 2] == 1, column])
        EVAL1$Boyce[EVAL1$model == column] <- ecospat.boyce(DATA1[rows, column],
          DATA1[rows & DATA1[, 2] == 1, column], PEplot = FALSE)$cor
      }
    }
    EVAL1
  }
  DATA <- cbind(1:length(response), resp.var = response,
                test.ESM/1000)
  DATA$resp.var[is.na(DATA$resp.var)] <- 0
  EVAL <- NULL
  for (i in 1:NbRunEval) {
    ToKeep <- grep(paste("RUN", 
                         i, "_", sep = ""),colnames(DATA))
    DATA1 <- DATA[, c(1, 2, ToKeep), drop = FALSE]
    EVAL1 <- evaluate.run(DATA1, !calib.lines[, i])
    EVAL1$technique <- unlist(strsplit(EVAL1$model, split = "_"))[seq(2, 
                                                                      nrow(EVAL1) * 2, 2)]
    EVAL1$RUN <- paste("RUN", i, sep = "")
    EVAL <- rbind(EVAL, EVAL1)
  }
  if (native && weighting.score != "AUC" && is.null(EVAL)) {
    stop("No valid ensemble: no evaluable validation runs")
  }
  if (length(models) > 1) {
    if (native && any(!is.finite(EVAL[, weighting.score]))) {
      warning("Undefined ", weighting.score, " algorithm evaluation scores omitted")
      EVAL[!is.finite(EVAL[, weighting.score]), weighting.score] <- NA_real_
    }
    weights.double <- stats::aggregate(EVAL[, weighting.score], 
                                by = list(EVAL$technique), FUN = mean, na.rm = TRUE)
    weights.double <- weights.double[order(weights.double[, 
                                                          1]), ]
    if (native) weights.double <- weights.double[match(models, weights.double[, 1]), , drop = FALSE]
    if (native) {
      invalid <- !is.finite(weights.double[, 2]) | weights.double[, 2] <= 0 |
        weights.double[, 2] <= threshold
      if (any(invalid)) warning("Algorithm weights excluded by the ", weighting.score,
                               " threshold or undefined scores: ",
                               paste(weights.double[invalid, 1], collapse = ", "))
      weights.double[invalid, 2] <- 0
      if (!any(weights.double[, 2] > 0)) stop("No valid ensemble: no eligible algorithm weights")
    }
    weights.double[is.na(weights.double[,2]),2] =0
    if (!is.null(threshold) && !native) {
      weights.double[weights.double <= threshold] <- 0
      if (sum(weights.double == 0) > 0) {
        warning(cat(paste("\n\n\n################################\n", 
                          paste("The following ESM model(s) is (are) not included for building the 'double ensemble'\n because evaluation score is smaller or equal to the given threshold:\n", 
                                list(weights.double[weights.double[, 2] == 
                                                      0, 1]), sep = " ", "\n################################\n"))))
      }
    }
    for (run in 1:(ncol(calib.lines)-1)) {
      columns <- paste0("RUN", run, "_", models)
      w <- weights.double[match(models, weights.double[, 1]), 2]
      test.ESM[[paste0("RUN", run, "_EF")]] <- apply(test.ESM[, columns, drop = FALSE], 1,
        function(x) {
          available <- is.finite(x) & is.finite(w) & w > 0
          if (any(available)) weighted.mean(x[available], w[available]) else NA_real_
        })
    }
    DATA <- cbind(1:length(response), resp.var = response,
                  test.ESM/1000)
    EVAL <- NULL
    for (i in 1:NbRunEval) {
      columns <- grep(paste("RUN", i, "_", sep = ""), colnames(DATA))
      DATA1 <- DATA[, c(1, 2, columns), drop = FALSE]
      EVAL1 <- evaluate.run(DATA1, !calib.lines[, i])
      EVAL1$technique <- unlist(strsplit(EVAL1$model, split = "_"))[seq(2, 
                                                                        nrow(EVAL1) * 2, 2)]
      EVAL1$RUN <- paste("RUN", i, sep = "")
      EVAL <- rbind(EVAL, EVAL1)
    }
  }
  
  colnames(DATA) <- gsub(paste("RUN", NbRunEval + 1, sep = ""), 
                         "Full", colnames(DATA))
  colnames(DATA)[3:ncol(DATA)] <- paste(colnames(DATA)[3:ncol(DATA)], 
                                        "ESM", sep = "_")
  DATA[, -c(1, 2)] <- DATA[, -c(1, 2)] * 1000
  EVAL[, 2:14] <- round(EVAL[, 2:14], 3)
  EVAL[, 2] <- EVAL[, 2] * 1000
  if (length(models) > 1) {
    output <- list(species = species, ESM.fit = round(DATA[,
                                                                -1]), ESM.evaluations = EVAL, weights = weights, 
                   weights.EF = weights.double, failed = failed.mod)
  }
  else {
    output <- list(species = species, ESM.fit = round(DATA[,
                                                                -1]), ESM.evaluations = EVAL, weights = weights, 
                   failed = failed.mod)
  }
  if (native) output$bivariate.evaluations <- bivariate.evaluations
  output$pooled.evaluation <- list(status = "disabled", result = NULL,
    reason = "Pooled evaluation explicitly disabled")
  if (pooled.evaluation) {
    pooling.warning <- FALSE
    unavailable <- NULL
    pooled <- tryCatch(withCallingHandlers(
      ecospat.ESM.EnsembleEvaluation(ESM.modeling.output, output, EachSmallModels = FALSE),
      warning = function(w) {
        # Retain the evaluator's warnings, without repeating its coverage/metric diagnostics.
        if (grepl("missing held-out predictions reduce coverage|undefined .* pooled evaluation",
                  conditionMessage(w))) pooling.warning <<- TRUE
      }), error = function(e) {
        anticipated <- c(
          "No usable held-out predictions: no observations were held out",
          "No usable held-out predictions for the selected algorithms",
          "No usable held-out predictions with positive finite ensemble weights")
        if (!conditionMessage(e) %in% anticipated) stop(e)
        unavailable <<- conditionMessage(e)
        NULL
      })
    if (!is.null(pooled) && !any(is.finite(pooled$ESM.evaluations)))
      unavailable <- "All pooled evaluation metrics are undefined"
    if (!is.null(unavailable)) {
      output$pooled.evaluation <- list(status = "unavailable", result = NULL, reason = unavailable)
      warning("Automatic pooled evaluation unavailable: ", unavailable, call. = FALSE)
    } else {
      # Coverage includes never-held-out sites and missing held-out run predictions,
      # even when another run provides a finite pooled value for the same site.
      ids <- rownames(ESM.modeling.output$data$predictors)
      if (is.null(ids)) ids <- as.character(seq_len(nrow(output$ESM.fit)))
      membership <- as.matrix(ESM.modeling.output$calib.lines)
      runs <- setdiff(unique(bivariate.evaluations$RUN), "Full")
      if (!is.null(rownames(membership))) membership <- membership[ids, , drop = FALSE]
      membership <- membership[, runs, drop = FALSE]
      fit <- as.matrix(output$ESM.fit)
      if (!is.null(rownames(fit))) fit <- fit[ids, , drop = FALSE]
      incomplete <- nrow(pooled$ESM.fit) < length(ids) ||
        any(!is.finite(pooled$ESM.fit[, -1, drop = FALSE]))
      for (algorithm in intersect(models, rownames(pooled$ESM.evaluations))) {
        columns <- paste0("RUN", seq_len(NbRunEval), "_", algorithm, "_ESM")
        incomplete <- incomplete || any(!membership & !is.finite(fit[, columns, drop = FALSE]))
      }
      partial <- incomplete || any(!is.finite(pooled$ESM.evaluations))
      reason <- if (partial) "Incomplete held-out coverage or undefined pooled metrics" else NULL
      output$pooled.evaluation <- list(status = if (partial) "partial" else "computed",
        result = pooled, reason = reason)
      if (partial && !pooling.warning)
        warning("Automatic pooled evaluation partial: ", reason, call. = FALSE)
    }
  }
  if (!is.null(ESM.modeling.output$wd)) save(output, file = file.path(ESM.modeling.output$wd,
    paste("ESM_EnsembleModeling..", weighting.score,
          threshold, ESM.modeling.output$modeling.id, "out", sep = ".")))
  setwd(iniwd)
  return(output)
}

############################
# d)  ecospat.ESM.EnsembleProjection
############################


#Description
## Projecting calibrated ESMs into new space or time

## FUNCTION'S ARGUMENTS
## ESM.prediction.output,:          Object returned by ecospat.ESM.Projection
## ESM.EnsembleModeling.output:     Object returned by ecospat.ESM.EnsembleModeling

## Values:
# ESM.projections:    Returns the projections of ESMs for the selected single models and their ensemble (data frame or SpatRaster).


## Authors:
# Frank Breiner
# With the updates of Flavien Collart

## References
#Lomba, A., L. Pellissier, C. F. Randin, J. Vicente, F. Moreira, J. Honrado, and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant. Biological Conservation 143:2647-2657.
# Breiner F.T., Guisan A., Bergamini A., Nobis M.P. (2015):
#  Overcoming limitations of modelling rare species by using ensembles of small models. Methods in Ecology and Evolution, 6: 1210-1218. doi: 10.1111/2041-210X.12403

## See also
# ecospat.ESM.Modeling; ecospat.ESM.EnsembleModeling

#' @name esm_ensemble_projection
#' @usage esm_ensemble_projection(
#'   ESM.prediction.output,
#'   ESM.EnsembleModeling.output,
#'   chosen.models = "all"
#' )
#'
#' ecospat.ESM.EnsembleProjection(
#'   ESM.prediction.output,
#'   ESM.EnsembleModeling.output,
#'   chosen.models = "all"
#' )
#' @title Combine Projected Bivariate Models into Ensembles of Small Models
#' @description Combines projected bivariate predictions using the previously calculated
#' ensemble weights, for tabular or spatial predictions in new environments.
#' @param ESM.prediction.output A projection result list returned by \code{\link[ecospat]{esm_projection}}.
#' @param ESM.EnsembleModeling.output The corresponding ensemble result list returned by \code{\link[ecospat]{esm_ensemble_modeling}}.
#' @param chosen.models Distinct algorithms available in both input results,
#' for example \code{c("GLM", "GBM")}, or \code{"all"} (the default) to
#' project all algorithms selected by ensemble modeling.
#' @details Use this function after \code{\link{esm_projection}}, with the
#' corresponding result from \code{\link{esm_ensemble_modeling}}.
#' Bivariate projections are derived from models fitted to all observations
#' (\code{Full}); their weights are derived from evaluation runs. No new
#' models are fitted and no new evaluation weights are calculated.
#'
#' \strong{Aggregation:} within each selected algorithm, projected members
#' are combined by their finite positive weights. If more than one algorithm
#' is selected and algorithm-level weights are available, a final
#' \code{EF} ensemble is calculated using the finite positive algorithm
#' weights. Selected algorithms with zero algorithm-level weight can still
#' have their own algorithm-level prediction, but do not contribute to
#' \code{EF}. At each row or raster cell, weights are renormalized over
#' available predictions; locations with no eligible predictions remain
#' missing. Thus missing environmental data need not mask an ensemble
#' prediction if other eligible pairs can predict the location.
#'
#' \strong{Member availability:} predictions are matched to weights by
#' algorithm and original predictor-pair identity, not by their position.
#' All positive-weight bivariate members for the selected algorithms must
#' be available as prediction objects or, for older path-only results,
#' readable files. Missing, duplicate or invalid required members cause an
#' error; unused or zero-weight members are not required. Native projection
#' metadata also checks observation identities, tabular missingness against
#' the required-predictor mask, and raster geometry. A member may have
#' missing predictions at individual locations without being unavailable as
#' a whole.
#'
#' Member predictions are rounded to the 0--1000 scale; weighted means can
#' retain fractional values on that scale. Divide the returned predictions
#' by 1,000 to obtain probabilities on the 0--1 scale.
#' @returns A data frame or \code{SpatRaster} with one column or layer per selected
#' algorithm and, for mixed ensembles with algorithm weights, an additional
#' \code{EF} ensemble. Predictions use the 0--1000 scale and may contain
#' fractional values. A single-algorithm raster has one prediction layer;
#' its name need not be the algorithm name. Floating-point raster storage
#' can introduce small precision differences.
#' @section Files and side effects:
#'
#' Uses returned \code{member.predictions} from
#' \code{\link{esm_projection}}, without requiring file exports.
#' Older projection objects lacking \code{member.predictions} use referenced
#' member files, which must be retained. Final ensemble results are not
#' automatically saved. Use \code{saveRDS} for tabular results and
#' \code{terra::writeRaster} for raster predictions that must remain available
#' across sessions.
#' @section Example workflow:
#'
#' After running the example in \code{\link{esm_modeling}}, the
#' following returns predicted probabilities at the observation sites
#' without creating output files:
#' \preformatted{
#' members <- esm_projection(modeling, species_data$predictors)
#' predictions <- esm_ensemble_projection(members, ensemble)
#' head(predictions / 1000)
#' }
#' Use a named environmental \code{SpatRaster} in the first projection call
#' to obtain a spatial ensemble prediction.
#' @author Frank Breiner \email{frank.breiner@wsl.ch},
#' with contributions from Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
#' @references Lomba, A., L. Pellissier, C.F. Randin, J. Vicente, F. Moreira, J. Honrado and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant. \emph{Biological Conservation}, \bold{143},2647-2657.
#'
#' Breiner F.T., A. Guisan, A. Bergamini and M.P. Nobis. 2015. Overcoming limitations of modelling rare species by using ensembles of small models. \emph{Methods in Ecology and Evolution}, \bold{6},1210-1218.
#'
#' Breiner F.T., Nobis M.P., Bergamini A., Guisan A. 2018. Optimizing ensembles of small models for predicting the distribution of species with few occurrences. \emph{Methods in Ecology and Evolution}. \doi{10.1111/2041-210X.12957}
#' @seealso \code{\link{esm_modeling}},
#' \code{\link{esm_projection}},
#' \code{\link{esm_ensemble_modeling}},
#' \code{\link{esm_threshold}}
#' @export ecospat.ESM.EnsembleProjection
ecospat.ESM.EnsembleProjection <- function(
    ESM.prediction.output,
    ESM.EnsembleModeling.output,
    chosen.models = "all"
) {
  
  models <- ESM.prediction.output$models
  weights <- ESM.EnsembleModeling.output$weights
  weights.EF <- ESM.EnsembleModeling.output$weights.EF
  provenance <- attr(ESM.prediction.output, "native.projection")
  raster <- isTRUE(ESM.prediction.output$new.env.raster)
  member.error <- function(id, reason) {
    stop(sub("[.]ESM[.]BIOMOD[.]", " pair ", id), ": ", reason, call. = FALSE)
  }
  if (!is.numeric(weights) || is.null(names(weights)) || anyNA(names(weights)) || anyDuplicated(names(weights))) {
    stop("Bivariate weights must have unique member identities")
  }
  selected <- if (!is.null(weights.EF)) as.character(weights.EF[, 1]) else
    unique(as.character(ESM.EnsembleModeling.output$ESM.evaluations$technique))
  if (!length(selected)) selected <- unique(sub("[.]ESM[.]BIOMOD[.].*$", "", names(weights)))
  if (!length(chosen.models) || anyNA(chosen.models) || anyDuplicated(chosen.models)) stop("Invalid chosen.models")
  if (chosen.models[1] == "all") {
    if (any(!selected %in% models)) stop("Selected ensemble algorithm missing from projection metadata: ",
                                       paste(setdiff(selected, models), collapse = ", "))
    models <- models[models %in% selected]
  } else {
    if (any(!chosen.models %in% models) || any(!chosen.models %in% selected)) {
      stop("chosen.models must be a subset of the algorithms selected by ensemble modeling and projection")
    }
    models <- chosen.models
  }
  if (!length(models)) stop("No selected ensemble algorithms found")
  required <- names(weights)[is.finite(weights) & weights > 0 &
    sub("[.]ESM[.]BIOMOD[.].*$", "", names(weights)) %in% models]
  for (algorithm in models) if (!any(startsWith(required, paste0(algorithm, ".ESM.BIOMOD.")))) {
    stop(algorithm, ": no positive-weight members selected for projection")
  }
  extract_id <- function(x) {
    sub("^.*?((GLM|GAM|RF|GBM|ANN|CTA|FDA|MARS|MAXENT|MAXNET|SRE)[.]ESM[.]BIOMOD[.][0-9]+)([.].*)?$",
        "\\1", basename(gsub("\\\\", "/", x)), perl = TRUE)
  }
  members <- ESM.prediction.output$member.predictions
  direct <- !is.null(members)
  if (direct) {
    if (!is.list(members) || is.null(names(members)) || anyNA(names(members)) ||
        any(!nzchar(names(members))) || anyDuplicated(names(members)))
      stop("In-memory predictions must have unique member identities")
    ids <- sort(names(members))
    pred.biva <- ids
  } else {
    pred.biva <- sort(ESM.prediction.output$pred.biva)
    ids <- extract_id(pred.biva)
  }
  for (id in required) {
    pair <- sub("^.*[.]ESM[.]BIOMOD[.]", "", id)
    if (!is.null(ESM.prediction.output$which.biva) && !pair %in% as.character(ESM.prediction.output$which.biva)) {
      member.error(id, "no original predictor-pair mapping in projection metadata")
    }
    found <- which(ids == id)
    if (length(found) > 1L) member.error(id, "duplicate projection files")
    if (!length(found) || (!direct && !file.exists(pred.biva[found]))) {
      reason <- provenance$unavailable[id]
      if (!length(reason) || is.na(reason)) reason <- if (direct) "required positive-weight in-memory prediction is missing" else
        "required positive-weight projection file is missing"
      member.error(id, reason)
    }
  }
  # Excluded and unused members are not dependencies, even when their files are corrupt.
  keep <- ids %in% required
  pred.biva <- pred.biva[keep]
  ids <- ids[keep]
  biva.proj <- vector("list", length(pred.biva))
  observations <- provenance$observations
  geometry <- if (raster && !is.null(provenance$geometry)) {
    g <- provenance$geometry
    terra::rast(nrows = g$dim[1], ncols = g$dim[2], extent = terra::ext(g$extent), crs = g$crs)
  }
  for (i in seq_along(pred.biva)) {
    tryCatch({
      if (!raster) {
        if (direct) {
          object <- members[[ids[i]]]
          if (!is.numeric(object) || !is.null(dim(object)) || is.null(names(object)))
            stop("in-memory prediction must be a named numeric vector")
        } else {
          env <- new.env(parent = emptyenv())
          objects <- load(pred.biva[i], envir = env)
          object <- if ("map" %in% objects) env$map else if (length(objects) == 1L) env[[objects]] else
            stop("ambiguous saved prediction objects")
        }
        aa <- as.data.frame(object)
        if (ncol(aa) != 1L || !is.numeric(aa[[1]])) stop("prediction source must contain one numeric output layer")
        if ((!is.null(provenance) && any(is.nan(aa[[1]]))) ||
            any(!is.na(aa[[1]]) & (!is.finite(aa[[1]]) | aa[[1]] < 0 | aa[[1]] > 1000))) {
          stop("invalid prediction values on the 0--1000 scale")
        }
        if (is.null(observations)) observations <- rownames(aa)
        if (nrow(aa) != length(observations)) stop("incorrect prediction length")
        if (anyDuplicated(rownames(aa)) || !setequal(rownames(aa), observations)) stop("invalid observation identities")
        aa <- aa[observations, , drop = FALSE]
        if (!is.null(provenance)) {
          expected.missing <- observations %in% provenance$missing.rows[[ids[i]]]
          if (!identical(is.na(aa[[1]]), expected.missing)) {
            stop("prediction missingness differs from recorded required-predictor coverage")
          }
        }
        colnames(aa) <- sub("[.]RData$", "", sub("^proj_", "", basename(pred.biva[i])))
        biva.proj[[i]] <- aa
      } else {
        r <- if (direct) members[[ids[i]]] else terra::rast(pred.biva[i])
        if (!inherits(r, "SpatRaster")) stop("in-memory prediction must be a SpatRaster")
        if (terra::nlyr(r) != 1L) stop("prediction source must contain one raster layer")
        if (is.null(geometry)) geometry <- terra::rast(r)
        if (!terra::compareGeom(r, geometry, stopOnError = FALSE)) stop("incompatible raster geometry")
        # Built-in reductions stream through files rather than materializing all cells.
        count <- terra::global(r, "notNA")[[1]]
        if (count > 0) {
          lo <- terra::global(r, "min", na.rm = TRUE)[[1]]
          hi <- terra::global(r, "max", na.rm = TRUE)[[1]]
          if (!is.finite(lo) || !is.finite(hi) || lo < 0 || hi > 1000) stop("invalid raster predictions on the 0--1000 scale")
        }
        names(r) <- sub("[.]tif$", "", sub("^proj_", "", basename(pred.biva[i])))
        biva.proj[[i]] <- r
      }
    }, error = function(e) member.error(ids[i], paste0(if (direct) "cannot use in-memory prediction " else "cannot use projection file ", pred.biva[i], ": ", conditionMessage(e))))
  }
  pred.ESM <- list()
  if (raster) stack <- terra::rast(biva.proj) else stack <- do.call(cbind, biva.proj)
  for (algorithm in models) {
    columns <- which(startsWith(ids, paste0(algorithm, ".ESM.BIOMOD.")))
    w <- weights[ids[columns]]
    if (raster) pred.ESM[[algorithm]] <- terra::weighted.mean(stack[[columns]], w, na.rm = TRUE)
    else pred.ESM[[algorithm]] <- apply(stack[, columns, drop = FALSE], 1, function(x) {
      present <- is.finite(x)
      if (any(present)) stats::weighted.mean(x[present], w[present]) else NA_real_
    })
  }
  pred.ESM <- if (raster) terra::rast(pred.ESM) else as.data.frame(pred.ESM)
  if (length(models) > 1L && !is.null(weights.EF)) {
    if (anyNA(weights.EF[, 1]) || anyDuplicated(weights.EF[, 1]) || any(!models %in% weights.EF[, 1])) {
      stop("Invalid algorithm weight identities")
    }
    w <- as.numeric(weights.EF[match(models, weights.EF[, 1]), 2])
    eligible <- is.finite(w) & w > 0
    if (!any(eligible)) stop("No positive finite algorithm weights for projection")
    if (raster) {
      ef <- terra::weighted.mean(pred.ESM[[which(eligible)]], w[eligible], na.rm = TRUE)
      pred.ESM <- c(pred.ESM, ef)
      names(pred.ESM)[terra::nlyr(pred.ESM)] <- "EF"
    } else pred.ESM$EF <- apply(pred.ESM[, eligible, drop = FALSE], 1, function(x) {
      present <- is.finite(x)
      if (any(present)) stats::weighted.mean(x[present], w[eligible][present]) else NA_real_
    })
  }

  return(pred.ESM)
}
############################
# e)  ecospat.mpa
############################

## This function calculates the Minimal Predicted Area.

## FUNCTION'S ARGUMENTS
## Pred:      numeric or, SpatRaster .predicted suitabilities from a SDM prediction
## Sp.occ.xy: xy-coordinates of the species (if Pred is a  SpatRaster)
## perc:      Percentage of Sp.occ.xy that should be encompassed by the binary map.

## Details:

## Value
# Returns the Minimal Predicted Area

## Author(s)
# Frank Breiner with the contribution of Flavien Collart

## References
# Engler, R., A. Guisan, and L. Rechsteiner. 2004. An improved approach for predicting the distribution of rare and endangered species from occurrence and pseudo-absence data. Journal of Applied Ecology 41:263-274.


#' @name mpa
#' @usage mpa(Pred, Sp.occ.xy = NULL, perc = 0.9)
#'
#' ecospat.mpa(Pred, Sp.occ.xy = NULL, perc = 0.9)
#' @title Minimal Predicted Area
#' @description Calculate the minimal predicted area.
#' @param Pred Numeric or, SpatRaster predicted suitabilities from a SDM prediction.
#' @param Sp.occ.xy xy-coordinates of the species (if Pred is a RasterLayer or a SpatRaster).
#' @param perc Percentage of Sp.occ.xy that should be encompassed by the binary map.
#' @details The minimal predicted area (MPA) is the minimal surface obtained by considering all pixels with predictions above a defined probability threshold (e.g. 0.7) that still encompasses 90 percent of the species` occurrences (Engler et al. 2004).
#' @returns Returns the minimal predicted area.
#' @author Frank Breiner \email{frank.breiner@wsl.ch} with the contribution of Flavien Collart
#' @references Engler, R., A. Guisan and L. Rechsteiner. 2004. An improved approach for predicting the distribution of rare and endangered species from occurrence and pseudo-absence data. \emph{Journal of Applied Ecology}, \bold{41}, 263-274.
#' @examples data(ecospat_test_data)
#' obs <- (ecospat_test_data$glm_Saxifraga_oppositifolia
#' [which(ecospat_test_data$Saxifraga_oppositifolia==1)])
#'
#' mpa(obs)
#' mpa(obs,perc=1) ## 100 percent of the presences encompassed
#' @export ecospat.mpa
ecospat.mpa <- function(Pred, Sp.occ.xy = NULL, perc = 0.9) {
  perc <- 1 - perc
  if (!is.null(Sp.occ.xy)) {
    Pred <- terra::extract(Pred, as.matrix(Sp.occ.xy))
  }
  round(quantile(Pred, probs = perc,na.rm = TRUE), 3)
}

### EXAMPLE

# obs <- (ecospat.testData$glm_Saxifraga_oppositifolia
# [which(ecospat.testData$Saxifraga_oppositifolia==1)]) ecospat.mpa(obs) ecospat.mpa(obs,perc=1) ##
# 100% of the presences encompassed


## Example script for using Ensemble Small Models ESMs according to Lomba et al. 2010 Written by
## Frank Breiner Swiss Federal Research Institute WSL, July 2014.

## References: Lomba, A., Pellissier, L., Randin, C.F., Vicente, J., Moreira, F., Honrado, J. &
## Guisan, A. (2010). Overcoming the rare species modeling paradox: A novel hierarchical framework
## applied to an Iberian endemic plant. Biological Conservation, 143, 2647-2657.



############################
# b)  ecospat.ESM.VarContrib          get Variable contribution for each variable and method (mean across model runs)
############################

# Inputs are native Modeling and EnsembleModeling result lists.
# For each algorithm, contribution is the mean pair weight for members containing
# a predictor divided by the mean weight for members excluding it.
# EF combines these ratios using algorithm weights.
# See ?ecospat.ESM.VarContrib for zero-weight and missing-value rules.

## Authors:
# Olivier Broennimann <Olivier.Broennimann@unil.ch>

##See Also
# ecospat.ESM.Modeling; ecospat.ESM.EnsembleModeling; ecospat.ESM.EnsembleProjection

#' @name esm_var_contrib
#' @usage esm_var_contrib(ESM.modeling.output, ESM_EF.output)
#'
#' ecospat.ESM.VarContrib(ESM.modeling.output, ESM_EF.output)
#' @title Relative Predictor Contribution in Ensembles of Small Models
#' @description Compares the weights of bivariate models that contain or exclude a
#' predictor, for each selected algorithm.
#' @param ESM.modeling.output A modeling result list returned by \code{\link[ecospat]{esm_modeling}}.
#' @param ESM_EF.output The corresponding ensemble result list returned by \code{\link[ecospat]{esm_ensemble_modeling}}.
#' @details For each predictor and algorithm, contribution is calculated as the ratio
#' of the mean weight of bivariate members containing that predictor to the
#' mean weight of members not containing it:
#' \describe{
#'   \item{Ratio greater than 1}{Members containing the predictor have
#'   higher mean weights than those excluding it.}
#'   \item{Ratio equal to 1}{Both groups have equal mean weights.}
#'   \item{Ratio below 1}{Members containing the predictor have lower mean
#'   weights than those excluding it.}
#' }
#' The ratio is dimensionless, not a percentage; contributions need not sum
#' to one and are not restricted to the interval 0--1. They describe the
#' association between predictor membership and the evaluation-based weights,
#' not permutation importance, causal effects or isolated predictor effects.
#' Correlations among predictors and the other predictor in each pair can
#' influence the ratio.
#'
#' \strong{Which members enter the comparison?} Single-algorithm ensembles
#' use the retained members only. Mixed-algorithm ensembles include known
#' zero weights assigned to evaluated members excluded during selection;
#' these zeros enter both the sums and group counts. Unavailable member
#' weights are not treated as zeros. Mixed calculations require all
#' predictor pairs, so incomplete pair coverage or missing weights give
#' undefined contributions.
#'
#' For mixed ensembles, \code{EF} is the algorithm-weighted mean of the
#' algorithm-specific ratios, omitting missing ratios and matching weights
#' by name. At least three predictors and nonempty comparison groups are
#' needed to calculate the ratio. An empty group, missing required weights
#' or a zero denominator gives \code{NA}. Undefined contributions and
#' nonfinite aggregate results are reported with warnings.
#'
#' The calculation uses the native modeling and ensemble result lists,
#' without refitting. It differs from the ESM contribution measure returned
#' by \code{\link{ccv_modeling}}, which uses a difference of mean
#' weights rescaled to 0--1 rather than this ratio.
#' @returns A data frame with environmental predictors in rows, selected algorithms
#' in columns and an additional \code{EF} column for mixed-algorithm
#' ensembles. Undefined contributions are \code{NA}.
#' @section Example workflow:
#'
#' After running the example in \code{\link{esm_modeling}}:
#' \preformatted{
#' contributions <- esm_var_contrib(modeling, ensemble)
#' contributions
#' }
#' @author Olivier Broennimann <Olivier.Broennimann@unil.ch>,
#' with contributions from Heidi Mod \email{Heidi.mod1@gmail.com},
#' Daniel Scherrer \email{daniel.j.a.scherrer@gmail.com} and Antoine Adde \email{antoine.adde@unil.ch}.
#' @seealso \code{\link{esm_modeling}},
#' \code{\link{esm_ensemble_modeling}},
#' \code{\link{esm_response_plot}},
#' \code{\link{ccv_modeling}}
#' @export ecospat.ESM.VarContrib
ecospat.ESM.VarContrib <- function(ESM.modeling.output,ESM_EF.output) {
  if (isS4(ESM.modeling.output) || !is.list(ESM.modeling.output) ||
      !identical(ESM.modeling.output$backend, "native") ||
      isS4(ESM_EF.output) || !is.list(ESM_EF.output)) {
    stop("ecospat.ESM.VarContrib requires native modeling and ensemble output lists; legacy S4/biomod2 inputs are no longer supported")
  }
  variables <- names(ESM.modeling.output$data$predictors)
  pairs <- ESM.modeling.output$pairs
  if (!is.matrix(pairs) || nrow(pairs) != 2L ||
      (ncol(pairs) && (is.null(colnames(pairs)) || anyNA(colnames(pairs)) ||
       anyDuplicated(colnames(pairs)) || any(!nzchar(colnames(pairs))) ||
       anyNA(pairs) || any(!pairs %in% variables) || any(pairs[1, ] == pairs[2, ])))) {
    stop("Invalid predictor-pair identities")
  }
  weights <- ESM_EF.output$weights
  if (length(weights) && (!is.numeric(weights) || is.null(names(weights)) ||
      anyNA(names(weights)) || anyDuplicated(names(weights)))) stop("Bivariate weights must have unique model identities")
  models <- ESM.modeling.output$models
  algorithm.weights <- ESM_EF.output$weights.EF
  selected <- if (!is.null(algorithm.weights)) algorithm.weights[, 1] else ESM_EF.output$ESM.evaluations$technique
  if (!is.null(selected)) models <- models[models %in% selected]
  if (!length(models)) stop("No selected ensemble algorithms found")
  contrib <- as.data.frame(matrix(NA_real_, length(variables), length(models),
    dimnames = list(variables, models)))
  for (algorithm in models) {
    keys <- if (ncol(pairs)) paste0(algorithm, ".ESM.BIOMOD.", colnames(pairs)) else character()
    supplied <- if (length(weights)) startsWith(names(weights), paste0(algorithm, ".ESM.BIOMOD.")) else logical()
    if (any(supplied & is.finite(weights) & weights > 0 & !names(weights) %in% keys)) {
      stop("No predictor-pair mapping for ", algorithm, " weights")
    }
    # Single-algorithm ensemble outputs have already removed excluded members.
    present <- if (length(models) == 1L) keys %in% names(weights) else rep(TRUE, length(keys))
    member.weights <- weights[match(keys[present], names(weights))]
    member.pairs <- pairs[, present, drop = FALSE]
    complete <- length(models) == 1L || ncol(pairs) == choose(length(variables), 2)
    if (complete) for (variable in variables) {
      contains <- colSums(member.pairs == variable) > 0
      if (any(contains) && any(!contains)) {
        denominator <- mean(member.weights[!contains])
        ratio <- mean(member.weights[contains]) / denominator
        if (is.finite(denominator) && denominator != 0 && is.finite(ratio)) contrib[variable, algorithm] <- ratio
      }
    }
    undefined <- variables[!is.finite(contrib[, algorithm])]
    if (length(undefined)) warning("Undefined contributions for ", algorithm, ": ",
      paste(undefined, collapse = ", "), " (missing pair weights, empty comparison group or invalid denominator)")
  }
  if (length(models) > 1L) {
    if (is.null(algorithm.weights) || anyDuplicated(algorithm.weights[, 1])) stop("Invalid algorithm weight identities")
    w <- as.numeric(algorithm.weights[match(models, algorithm.weights[, 1]), 2])
    contrib$EF <- matrixStats::rowWeightedMeans(as.matrix(contrib[, models, drop = FALSE]), w = w, na.rm = TRUE)
    undefined <- !is.finite(contrib$EF)
    if (any(undefined) && (any(!is.finite(w)) || !is.finite(sum(w)) || sum(w) == 0)) {
      warning("Undefined EF contributions: invalid or zero total algorithm weights")
    }
    contrib$EF[undefined] <- NA_real_
  }
  contrib
}

