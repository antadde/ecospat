\name{ecospat.ESM.Modeling}
\alias{ecospat.ESM.Modeling}

\title{Fit Bivariate Models for Ensembles of Small Models}
\description{
Fits models for pairs of environmental predictors to construct an ensemble
of small models (ESM). Each pair is fitted using the calibration subsets and
all observations (Lomba et al., 2010; Breiner et al., 2015).
}
\usage{
    ecospat.ESM.Modeling( data,
                          NbRunEval = NULL,
                          DataSplit = NULL,
                          DataSplitTable = NULL,
                          Prevalence = 0.5,
                          weighting.score,
                          models,
                          tune = FALSE,
                          modeling.id = as.character(format(Sys.time(), "\%s")),
                          models.options = NULL,
                          which.biva = NULL,
                          parallel = FALSE,
                          cleanup = FALSE,
                          Yweights = NULL,
                          outdir = NULL)
}

\arguments{
    \item{data}{A list with three fields:
\describe{
\item{response}{A complete numeric vector of 0/1 observations containing both classes.}
\item{predictors}{A data frame with at least two finite numeric predictor columns,
one row per response observation, in the same order. Column names must be unique,
nonempty and different from \code{response}.}
\item{species}{A single nonempty character string naming the species.}
}}
    \item{NbRunEval}{Positive integer number of stratified calibration splits, required when \code{DataSplitTable} is omitted.}
    \item{DataSplit}{Percentage of observations used for calibration in each
automatic split, strictly between 0 and 100. Required when
\code{DataSplitTable} is omitted.}
    \item{DataSplitTable}{Logical matrix or data frame with one row per observation, one column per run
and no missing values. \code{TRUE} denotes calibration and \code{FALSE} validation.
Supplied row names must match predictor sites; rows are aligned by name.
Supplied run names must be unique and nonempty; \code{Full} is reserved.
When supplied, this argument takes precedence over \code{NbRunEval} and \code{DataSplit}.}
    \item{Prevalence}{Target prevalence strictly between 0 and 1 for response weighting.
The default and \code{NULL} both use 0.5. At 0.5, total presence and absence
weights are balanced before integer rounding. Supplied \code{Yweights} take precedence.}
    \item{weighting.score}{Default metric for subsequent ensemble weighting:
\code{"AUC"}, \code{"SomersD"} (2 AUC minus 1), \code{"Kappa"},
\code{"TSS"} or \code{"Boyce"}. Stored in the modeling result for use by
\code{\link{ecospat.ESM.EnsembleModeling}}.}
    \item{models}{One or more distinct algorithms: \code{"GLM"}, \code{"GAM"}, \code{"RF"} or \code{"GBM"}.}
    \item{tune}{Logical; must be \code{FALSE}. Fitting uses the fixed settings in Details.}
    \item{modeling.id}{Character identifier for the modeling run; defaults to a timestamp in seconds.}
    \item{models.options}{Must be \code{NULL}; fitting settings are specified in Details.}
    \item{Yweights}{Optional numeric vector with one finite, nonnegative weight
per response observation, in observation order. RF requires strictly positive
weights. Supplied weights override \code{Prevalence}. Each calibration subset
must contain both response classes with positive weights.}
    \item{which.biva}{Distinct integer indices of the predictor pairs to fit,
in the order given by \code{combn(names(data$predictors), 2)}.
\code{NULL} selects all pairs.}
    \item{parallel}{Logical; must be \code{FALSE}. Fitting is sequential.}
    \item{cleanup}{Retained for compatibility; must be \code{FALSE}.}
    \item{outdir}{Optional export directory. \code{NULL} keeps results in memory without creating a workspace.}
}
\details{
An ESM combines models fitted to pairs of predictors using performance-based
weights. With \eqn{p} predictors, there are \eqn{p(p-1)/2} possible unordered
pairs; use \code{which.biva} to select a subset.

\strong{Workflow:}
\enumerate{
  \item Fit the bivariate models with \code{ecospat.ESM.Modeling}.
  \item Combine and evaluate them with
  \code{\link{ecospat.ESM.EnsembleModeling}}, which also returns pooled
  evaluation scores by default.
  \item Project the full-data models with \code{\link{ecospat.ESM.Projection}}
  and combine the projections with \code{\link{ecospat.ESM.EnsembleProjection}}.
}
Use \code{\link{ecospat.ESM.EnsembleEvaluation}} separately if different
pooled metrics or evaluations of individual bivariate models are needed.
}
\section{Calibration partitions and observation weights}{
If \code{DataSplitTable} is omitted, each run samples presences and
absences separately without replacement, using
\code{round(class_size * DataSplit / 100)} calibration observations per
class. Repeated splits may overlap and are generated using the caller's
random number generator. Both response classes must remain in calibration
and evaluation after rounding. Automatic run names are \code{RUN1},
\code{RUN2}, etc.

Alternatively, supply shared or user-defined partitions. Calibration must
contain both response classes with positive weights; evaluation subsets
may lack a class, in which case some scores are undefined. All observations
and supplied run names are retained. The all-\code{TRUE} column
\code{Full} is appended to fit models on all observations for subsequent
projection. The returned \code{calib.lines} (excluding \code{Full}) can
be reused as \code{DataSplitTable}.

Unless \code{Yweights} is supplied, prevalence-derived observation weights
are calculated over the complete dataset, multiplied by 10 and rounded.
The default target prevalence of 0.5 balances total presence and absence
weights before rounding; it does not change the observed responses or
their calibration membership.
}
\section{Fitting settings}{
All four algorithms use fixed settings. RF requires \pkg{randomForest};
GBM requires \pkg{gbm} version 2.3.0 or later for weighted internal
cross-validation.
\describe{
  \item{GLM}{Binomial logit with linear and squared terms for the two
  predictors, without interactions or model selection. Fits use
  \code{mustart = 0.5}, \code{epsilon = 1e-8} and at most 50 iterations.}
  \item{GAM}{Binomial logit with additive thin-plate smooths (default
  \code{k = 10}), without interactions or term selection. Fits use
  \code{mgcv::gam}, \code{method = "GCV.Cp"} (UBRE for binomial responses),
  \code{optimizer = c("outer", "newton")}, \code{epsilon = 1e-6},
  \code{maxit = 100} and \code{trace = FALSE}; other options use mgcv defaults.}
  \item{RF}{Two-class \pkg{randomForest} classification with 500 trees,
  \code{mtry = 2} and \code{nodesize = 5}. Each tree draws a calibration-size
  bootstrap sample using observation weights as sampling probabilities,
  without class weights or stratified sampling. Predictions are class-1
  vote proportions, not class labels or out-of-bag predictions.}
  \item{GBM}{Bernoulli models with 2,500 trees, interaction depth 7,
  shrinkage 0.001, minimum node size 5, bag fraction 0.5 and train fraction 1.
  Three unstratified internal cross-validation folds select the
  minimum-deviance tree count using \code{gbm.perf(method = "cv")} for
  each calibration and Full fit. Fitting uses one core,
  \code{keep.data = FALSE} and no monotonic constraints. Predictions use
  \code{type = "response"} and the selected tree count
  (\code{n.trees_optim} in the fitted model). Case weights are passed
  unchanged to gbm, which normalizes them internally.}
}
Use \code{set.seed} before fitting for reproducibility with the same data,
partitions, algorithm order and package versions. Models are fitted by
algorithm; no per-model seeds are imposed and GBM generates its own
internal cross-validation seeds.
}
\section{Unavailable models and predictions}{
Individual fitting, confirmed convergence or prediction failures leave
named unavailable slots and generate a summary warning. Predictions must
contain one finite probability between 0 and 1 per observation; otherwise
the entire prediction vector for that run is unavailable. Successful fits
are retained if prediction fails, and constant probabilities are accepted.
Fitting stops if no run has usable predictions or if global inputs or
calibration specifications are invalid.

Other fitting warnings remain visible. GAM smoothing-optimizer warnings
alone do not discard an otherwise converged fit; inspect \code{outer.info}
in the fitted GAM when such warnings occur. Ensemble construction can use
partial modeling results, but only members with usable Full models and
predictions can be selected for deployment.
}
\value{
A list for use with \code{\link{ecospat.ESM.EnsembleModeling}} and
\code{\link{ecospat.ESM.Projection}}, containing:
\item{mymodels}{Fitted bivariate models indexed by pair ID and run name.
With multiple algorithms, member keys have the form \code{<algorithm>.<pair ID>},
for example \code{RF.6}. Unavailable fits are \code{NULL}.}
\item{predictions}{Unrounded probabilities on the 0--1 scale, one matrix
per member with observations in rows and runs (including \code{Full}) in
columns. Member keys match \code{mymodels}. Unavailable predictions are
\code{NA}; subsequent ensemble construction and projection use a rounded
0--1000 scale.}
\item{pairs, which.biva}{Predictor names for each pair and the selected pair indices.}
\item{case.weights}{Observation weights used for fitting.}
\item{calib.lines, NbRunEval}{Calibration membership, including the all-\code{TRUE}
\code{Full} column, and the number of evaluation runs.}
\item{failures}{A data frame recording \code{algorithm}, \code{pair.id},
\code{run}, \code{stage} (fitting, convergence or prediction) and \code{reason}.
It has no rows when all runs succeed.}
\item{weighting.score}{The evaluation metric used for ensemble weighting.}
\item{backend, modeling.id, models}{The backend identifier (\code{"native"}),
modeling identifier and fitted algorithms.}
\item{data}{The supplied response, predictors and species name.}
\item{wd}{The normalized export directory, or \code{NULL} when no exports are requested.}
}
\section{Files and side effects}{
With \code{outdir = NULL}, creates no workspace or persistent files.
An explicit \code{outdir} creates the export directory used by subsequent
ensemble modeling and projection calls. Fitted models are returned in memory;
save the result explicitly with \code{saveRDS} for use in a later session.
}
\author{
Frank Breiner \email{frank.breiner@wsl.ch} and Mirko Di Febbraro \email{mirkodifebbraro@gmail.com},
with contributions from Olivier Broennimann \email{olivier.broennimann@unil.ch},
Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
}
\references{
Lomba, A., L. Pellissier, C.F. Randin, J. Vicente, F. Moreira, J. Honrado and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant.
\emph{Biological Conservation}, \bold{143},2647-2657.

Breiner F.T., A. Guisan, A. Bergamini and M.P. Nobis. 2015. Overcoming limitations of modelling rare species by using ensembles of small models. \emph{Methods in Ecology and Evolution}, \bold{6},1210-1218.

Breiner F.T., Nobis M.P., Bergamini A., Guisan A. 2018. Optimizing ensembles of small models for predicting the distribution of species with few occurrences. \emph{Methods in Ecology and Evolution}. \doi{10.1111/2041-210X.12957}
}

\seealso{
\code{\link[ecospat]{ecospat.ESM.Projection}}, \code{\link[ecospat]{ecospat.ESM.EnsembleModeling}},   \code{\link[ecospat]{ecospat.ESM.EnsembleProjection}}, \code{\link[ecospat]{ecospat.ESM.EnsembleEvaluation}},
\code{\link[ecospat]{ecospat.ESM.threshold}},\code{\link[ecospat]{ecospat.ESM.VarContrib}},
\code{\link[ecospat]{ecospat.ESM.responsePlot}}

}
\examples{
# Species occurrence data and three environmental predictors.
data("ecospat.testNiche.inv", package = "ecospat")
predictor_names <- c("aetpet", "gdd", "p")
observations <- ecospat.testNiche.inv
observations <- observations[complete.cases(observations[,
  c("x", "y", "species_occ", predictor_names)]), ]
species_data <- list(response = as.numeric(observations$species_occ),
  predictors = observations[, predictor_names], species = "demo_species")

# Fit all three pairs using two stratified calibration splits.
set.seed(42)
modeling <- ecospat.ESM.Modeling(species_data, NbRunEval = 2,
  DataSplit = 70, models = "GLM", weighting.score = "AUC")
modeling$pairs

# Construct the ensemble and examine per-run and pooled scores.
ensemble <- ecospat.ESM.EnsembleModeling(modeling)
ensemble$weights
ensemble$ESM.evaluations
ensemble$pooled.evaluation$result$ESM.evaluations

# Optional: pool and evaluate each bivariate model separately.
pooled <- ecospat.ESM.EnsembleEvaluation(modeling, ensemble,
  metrics = c("AUC", "MaxTSS"), EachSmallModels = TRUE)
pooled$ESM.evaluations.bivariate.models

}
