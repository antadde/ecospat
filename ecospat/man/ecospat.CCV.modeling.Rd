\name{ecospat.CCV.modeling}
\alias{ecospat.CCV.modeling}
\title{Species Modeling for Community Cross-Validation}
\description{Fits species distribution models (SDMs) or ensembles of bivariate
small models (ESMs) for community cross-validation (CCV), using shared
calibration and evaluation sites for all species. In hybrid mode, the modeling
approach is selected separately for each species according to data availability.}
\usage{
ecospat.CCV.modeling(sp.data, env.data, xy, DataSplitTable = NULL,
  DataSplit = 70, NbRunEval = 25, minNbPredictors = 5,
  validation.method = "cross-validation", models.sdm = c("GLM", "RF"),
  models.esm = "GLM", modeling.options.sdm = NULL,
  modeling.options.esm = NULL, ensemble.metric = "AUC", ESM = "YES",
  parallel = FALSE, cpus = 4, VarImport = 10,
  modeling.id = as.character(format(Sys.time(), "\%s")))
}
\arguments{
  \item{sp.data}{Data frame of complete numeric or logical 0/1 responses, with sites in rows and distinctly named species in columns. Species names must remain unique after underscores are replaced by dots.}
  \item{env.data}{Data frame of complete predictors with rows in the same site order as \code{sp.data}. SDMs accept finite numeric and factor predictors; ESMs require at least two finite numeric predictors.}
  \item{xy}{Two-column coordinate data frame, with rows in the same site order as \code{sp.data}.}
  \item{DataSplitTable}{Logical matrix with sites in rows and runs in columns, shared by all species. Rows must follow the order of the responses and predictors. \code{TRUE} denotes calibration and \code{FALSE} evaluation; both subsets must be nonempty in each run. When supplied, its columns determine the number of runs.}
  \item{DataSplit, NbRunEval, validation.method}{Calibration percentage, number of runs and partition method used when \code{DataSplitTable} is \code{NULL}; see \code{\link{ecospat.CCV.createDataSplitTable}}.}
  \item{minNbPredictors}{Minimum number of presences and minimum number of absences per predictor in each calibration subset; must exceed one. Multiply this count by the total number of predictors for SDMs and by two for ESMs. For example, with five predictors and \code{minNbPredictors = 5}, an SDM requires at least 25 presences and 25 absences in each calibration run, whereas a bivariate ESM requires at least 10 of each.}
  \item{models.sdm}{One or more distinct full-predictor algorithms: \code{"GLM"}, \code{"GAM"}, \code{"RF"} or \code{"GBM"}. Multiple algorithms form a weighted SDM ensemble.}
  \item{models.esm}{One or more bivariate ESM algorithms chosen from \code{"GLM"}, \code{"GAM"}, \code{"RF"} and \code{"GBM"}.}
  \item{modeling.options.sdm, modeling.options.esm}{Must be \code{NULL}; fitting settings are specified in Details.}
  \item{ensemble.metric}{Ensemble weighting metric: \code{"AUC"}, \code{"KAPPA"} or \code{"TSS"}. Values are case-sensitive.}
  \item{ESM}{\code{"NO"}: SDMs only. \code{"ALL"}: ESMs only. \code{"YES"}: SDMs for eligible species and ESMs for species meeting only the ESM requirements. Each species uses the same model type across runs; species ineligible for the selected mode are excluded.}
  \item{parallel, cpus}{\code{parallel} must be \code{FALSE}. \code{cpus} must be at least one and does not control sequential fitting.}
  \item{VarImport}{Nonnegative integer number of permutations for SDM variable importance; \code{0} disables this calculation. ESM contributions are weight-based and do not depend on this argument.}
  \item{modeling.id}{Result identifier; defaults to a timestamp. It does not select an output directory.}
}
\details{
All species use the same site partitions. Species must satisfy both presence
and absence requirements in every calibration run. Excluded species remain
in \code{speciesData.full}, but not in the modeled-species arrays. Supply at
least one SDM algorithm for \code{ESM = "NO"} or \code{"YES"}.

Both SDMs and ESMs use the fixed fitting settings described below or in
\code{\link{ecospat.ESM.Modeling}}. RF requires \pkg{randomForest}; GBM
requires \pkg{gbm} version 2.3.0 or later. Use \code{set.seed} before
partition generation and modeling for reproducibility.

For multialgorithm SDMs, scores and weights are rounded before normalization.
At each site, the ensemble averages finite predictions from selected
positive-weight members, renormalizing their weights to sum to one.
If no member is available, the prediction is \code{NA}. Standalone SDMs
require complete prediction vectors; multialgorithm SDMs can use partially
available member predictions. Finite predictions outside the valid probability range
are rejected rather than clipped. Ensemble construction fails if no models
are eligible. ESMs use their own selection, weighting and availability rules;
see \code{\link{ecospat.ESM.EnsembleModeling}}.

Complete binary observations are required before partition generation and
eligibility checks. Community evaluations retain unavailable prediction sites
and mark undefined prediction-dependent measurements as \code{NA}.

\strong{Evaluation and thresholds:} SDMs and ESMs use different procedures.
For SDMs, Kappa and TSS cutoffs are optimized separately on calibration
predictions using rounded prediction-range candidates and the median of tied
optimal cutoffs. The cutoffs are applied to held-out predictions, with values
strictly above the cutoff classified as present.

Bivariate ESM members use their own metric-specific calibration cutoffs before
validation scoring. For algorithm-level and mixed ESM ensembles, per-run
validation uses the cutoff maximizing sensitivity plus specificity
(\code{MaxSens+Spec}); Kappa is calculated at this same cutoff, not at its
own optimum. ESM selection and weighting use validation scores; see
\code{\link{ecospat.ESM.EnsembleModeling}}.

CCV returns per-run scores and disables automatic pooled ESM evaluation.
For the separate standalone ESM evaluation and training threshold procedures,
see \code{\link{ecospat.ESM.EnsembleEvaluation}} and
\code{\link{ecospat.ESM.threshold}}.
}
\section{Native full-predictor SDMs}{
SDMs use all supplied predictors. Numeric and factor predictors are supported;
bivariate ESMs require numeric predictors and use the fitting specifications in
\code{\link{ecospat.ESM.Modeling}}.
\describe{
\item{GLM}{Binomial logit with an intercept, linear and squared terms for each
numeric predictor, and parametric factor terms. There are no interactions or
automatic model selection. Fits use \code{mustart = 0.5},
\code{epsilon = 1e-8} and at most 50 iterations.}
\item{GAM}{Binomial logit with additive thin-plate smooths for numeric predictors
(default \code{k = 10}) and parametric factor terms. Fits use
\code{mgcv::gam}, \code{method = "GCV.Cp"} (UBRE for binomial responses),
\code{optimizer = c("outer", "newton")}, \code{epsilon = 1e-6},
\code{maxit = 100} and \code{trace = FALSE}.}
\item{RF}{Two-class \pkg{randomForest} classification with 500 trees,
\code{mtry = 2} and \code{nodesize = 5}. Each tree draws a calibration-size
bootstrap sample with replacement, without class-specific sampling quotas.
SDM RF receives no prevalence or case weights, unlike ESM RF. Predictions are class-1 vote proportions.}
\item{GBM}{Bernoulli models with 2,500 trees, interaction depth 7,
shrinkage 0.001, minimum node size 5, bag fraction 0.5 and train fraction 1.
Three unstratified internal cross-validation folds select the minimum-deviance
tree count via \code{gbm.perf(method = "cv")}. Fitting uses one core and
\code{keep.data = FALSE}; prediction uses the selected tree count and
\code{type = "response"}.}
}
For GLM, GAM and GBM, weights are computed from the complete species response
before partitioning. Majority-class observations have weight 1; minority-class
observations have weight \code{round(n_majority / n_minority)}. Balanced classes
have weight 1. This differs from ESM target-prevalence weighting. SDM prediction
probabilities are multiplied by 1,000 and rounded before evaluation and assembly.
}
\section{Variable contributions}{
For SDMs, permutation importance is calculated separately for each predictor
and run. It measures the change in predictions after permuting the predictor,
using one minus the Pearson correlation between the original and permuted
predictions (negative correlations are set to zero), averaged over \code{VarImport} permutations. Values
are unavailable when \code{VarImport = 0}.

For ESMs, contribution is calculated from the difference between the mean
weight of bivariate members containing a predictor and the mean weight of all
members. Contributions are then rescaled between 0 and 1 across predictors.
Weights represent performance across runs, so the same contributions are
returned for each run. Genuinely threshold-excluded members contribute zero
weight, whereas unavailable weights or undefined normalization (e.g., all
contributions are equal) yield \code{NA} contributions.

SDM permutation importance and ESM weight-based contributions measure
different quantities and should not be interpreted as directly comparable.
}

\value{
A list with twelve fields, containing predictions, observations and evaluations
for community analyses rather than fitted model objects for spatial projection.
The fields are returned in the following order:
\item{modeling.id}{The modeling identifier.}
\item{output.files}{Empty character vector retained for structural compatibility.}
\item{speciesData.calibration, speciesData.evaluation}{Compact response arrays:
modeled species by subset position by run.}
\item{speciesData.full}{Site-by-species responses after name normalization,
including excluded species.}
\item{DataSplitTable}{The shared logical calibration matrix.}
\item{singleSpecies.ensembleEvaluationScore}{Array of held-out scores:
metric (KAPPA, TSS, AUC) by modeled species by run.}
\item{singleSpecies.ensembleVariableImportance}{Array of variable
contributions: predictor by modeled species by run. See Variable contributions
for the distinction between SDM and ESM measures.}
\item{singleSpecies.calibrationSites.ensemblePredictions,
singleSpecies.evaluationSites.ensemblePredictions}{Compact prediction arrays
on the rounded 0--1000 scale, with the same axes as the compact response arrays.}
\item{allSites.averagePredictions.cali, allSites.averagePredictions.eval}{Site-by-full-species
matrices averaging available run predictions for each subset. Unavailable
averages can be \code{NaN}.}
Subset positions in the compact arrays correspond to \code{which(DataSplitTable[, run])} for
calibration and its complement for evaluation, with trailing \code{NA} padding
when run sizes differ. Run labels are \code{1}, \code{2}, etc. The result is used
by \code{\link{ecospat.CCV.communityEvaluation.bin}} and
\code{\link{ecospat.CCV.communityEvaluation.prob}}.
}
\section{Files and side effects}{
Returns results in memory without creating files or directories or changing
the working directory. Use \code{saveRDS} and \code{readRDS} to save and restore
the result for subsequent community evaluation.
}
\references{Scherrer, D. et al. (2018). How to best threshold and validate stacked
species assemblages? Community optimisation might hold the answer.
\emph{Methods in Ecology and Evolution}, 9, 2155--2166.}
\seealso{\code{\link{ecospat.CCV.createDataSplitTable}},
\code{\link{ecospat.CCV.communityEvaluation.bin}},
\code{\link{ecospat.CCV.communityEvaluation.prob}}}
\author{
Daniel Scherrer, with contributions from Flavien Collart, Olivier Broennimann, Antoine Adde \email{antoine.adde@unil.ch}
and the ecospat contributors.
}
\examples{
data("ecospat.testData", package = "ecospat")
set.seed(42)
sites <- sample(seq_len(nrow(ecospat.testData)), size = 96)
species <- ecospat.testData[sites,
  c("Agrostis_capillaris", "Leontodon_hispidus_sl")]
predictors <- ecospat.testData[sites, c("ddeg", "mind")]
coordinates <- ecospat.testData[sites, c("long", "lat")]
print(table(rowSums(species)))

# Use the same calibration sites for both species.
folds <- ecospat.CCV.createDataSplitTable(NbRunEval = 1, DataSplit = 75,
  validation.method = "split-sample", NbSites = nrow(species),
  sp.data = species, minNbPresences = 8, minNbAbsences = 8)
colnames(folds) <- "_allData_RUN1"
fit <- ecospat.CCV.modeling(sp.data = species, env.data = predictors,
  xy = coordinates, DataSplitTable = folds, minNbPredictors = 2,
  ESM = "NO", models.sdm = "GLM", VarImport = 0, modeling.id = "native-glm")
binary <- ecospat.CCV.communityEvaluation.bin(fit, thresholds = "FIXED")
probabilistic <- ecospat.CCV.communityEvaluation.prob(fit,
  community.metrics = "SR.deviation")
# Species-level evaluation and community-level results at held-out sites.
print(fit$singleSpecies.ensembleEvaluationScore[, , 1])
head(binary$CommunityEvaluationMetrics.EvaluationSites[!folds[, 1], "FIXED", , 1])
head(probabilistic$CommunityEvaluationMetrics.EvaluationSites[!folds[, 1], , 1])
}
