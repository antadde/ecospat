\name{ecospat.CCV.communityEvaluation.bin}
\alias{ecospat.CCV.communityEvaluation.bin}
\title{Evaluate Binary Community Predictions}
\description{Converts species-level probabilities from community
cross-validation (CCV) into presence--absence predictions and evaluates
species richness and composition at calibration and held-out sites.}
\usage{
ecospat.CCV.communityEvaluation.bin(ccv.modeling.data,
  thresholds = c("MAX.KAPPA", "MAX.ROC", "PS_SDM"),
  community.metrics = c("SR.deviation", "Sorensen"), parallel = FALSE,
  cpus = 4, fix.threshold = 0.5, MCE = 5, MEM = NULL)
}
\arguments{
  \item{ccv.modeling.data}{The result returned by \code{\link{ecospat.CCV.modeling}()}.}
  \item{thresholds}{One or more thresholding methods: a fixed cutoff
(\code{FIXED}); species-specific cutoffs (\code{MAX.KAPPA},
\code{MAX.ACCURACY}, \code{MAX.TSS}, \code{SENS_SPEC}, \code{MAX.ROC},
\code{OBS.PREVALENCE}, \code{AVG.PROBABILITY}, \code{MCE}); or site-specific
richness-based thresholds (\code{PS_SDM}, \code{MEM}). See Details.}
  \item{community.metrics}{One or more of \code{SR.deviation}, \code{community.overprediction}, \code{community.underprediction}, \code{community.accuracy}, \code{community.sensitivity}, \code{community.specificity}, \code{community.kappa}, \code{community.tss}, \code{Sorensen}, \code{Jaccard}, \code{Simpson}.}
  \item{parallel, cpus}{Whether to evaluate in parallel using the optional \pkg{snowfall} package, and the number of workers. Evaluation is sequential when \pkg{snowfall} is unavailable.}
  \item{fix.threshold}{Probability cutoff strictly between 0 and 1 for \code{FIXED}; predictions equal to the cutoff are classified as present.}
  \item{MCE}{Percentage strictly between 0 and 100 for the \code{MCE}
threshold. Sets the calibration sensitivity target to
\code{(100-MCE)/100}; for example, \code{MCE = 5} targets a sensitivity
of 0.95 (5\% omission).}
  \item{MEM}{One predicted richness value per original site, in the same site
order as the modeling data; required for the \code{MEM} method. Richness
predictions should refer to the modeled species pool.}
}
\details{
Probabilities stored on the 0--1000 scale by
\code{\link{ecospat.CCV.modeling}} are divided by 1000 before thresholding.
Computations use the modeled species only, and the original site order is
reconstructed using \code{DataSplitTable}.

\strong{Thresholding methods:}
\describe{
  \item{Fixed cutoff}{\code{FIXED} applies the same probability cutoff to all
  species, sites and runs.}
  \item{Species-specific cutoffs}{A cutoff is determined independently for each
  species and run using calibration data (via
  \code{PresenceAbsence::optimal.thresholds}). The same cutoff is applied to
  the corresponding evaluation predictions.}
  \item{Richness-based thresholds}{Species are ranked by their predicted
  probability at each site. \code{PS_SDM} uses the rounded sum of species
  probabilities as target richness, while \code{MEM} uses rounded supplied
  richness predictions. For \code{PS_SDM}, ties at the cutoff can result in
  more predicted presences than the target richness.}
}

\strong{Unavailable data:} community metrics require a complete prediction
for the modeled species at a site. Missing or nonfinite predictions are not
treated as absences. \code{FIXED} retains the available species' binary
predictions; richness-based thresholds require complete rankings (and finite
supplied richness for \code{MEM}). Species-specific thresholds require
complete predictions for that species at its calibration sites; otherwise
its cutoff and binary predictions are unavailable for the run.

Excluded species are not included in metric denominators and remain
\code{NA} in the full-species prediction array. Observed responses must
be complete numeric or logical 0/1 values; structural padding is ignored.
}
\section{Community metrics}{
All metrics compare the observed and predicted communities of modeled species
at each site.
\describe{
  \item{\code{SR.deviation}}{Predicted minus observed species richness.
  Positive values indicate overprediction of richness.}
  \item{\code{community.overprediction}, \code{community.underprediction}}{
  False-positive rate among observed absences and false-negative rate among
  observed presences, respectively.}
  \item{\code{community.accuracy}, \code{community.sensitivity},
  \code{community.specificity}}{Proportion of correct classifications,
  correctly predicted presences and correctly predicted absences,
  respectively (each relative to the relevant set of species).}
  \item{\code{community.kappa}, \code{community.tss}}{Cohen's Kappa and the
  true skill statistic (sensitivity plus specificity minus one).}
  \item{\code{Sorensen}, \code{Jaccard}, \code{Simpson}}{Similarity of observed
  and predicted species assemblages. Simpson similarity is the number of
  shared species divided by the richness of the smaller assemblage.}
}
Rates with zero denominators and undefined Kappa or TSS return \code{NA}.
By convention, Sorensen and Jaccard equal one when both communities are empty;
Simpson equals one when either community is empty. Known empty communities are
distinct from sites with unavailable predictions.
}
\value{
A list with four fields:
\item{DataSplitTable}{The shared calibration matrix.}
\item{CommunityEvaluationMetrics.CalibrationSites,
CommunityEvaluationMetrics.EvaluationSites}{Community scores by site, threshold,
requested metric and run. Values outside the corresponding subset are \code{NA}.}
\item{PA.allSites}{Binary predictions by full species, original site, threshold
and run. Species follow \code{speciesData.full}; run labels follow the compact
arrays. Unavailable predictions are \code{NA}.}
}
\section{Files and side effects}{Returns results without creating files or
directories. Use \code{saveRDS} and \code{readRDS} for user-controlled saving.}
\references{Scherrer, D. et al. (2018). How to best threshold and validate stacked
species assemblages? Community optimisation might hold the answer.
\emph{Methods in Ecology and Evolution}, 9, 2155--2166.}
\seealso{\code{\link{ecospat.CCV.modeling}},
\code{\link{ecospat.CCV.communityEvaluation.prob}}}
\author{
Daniel Scherrer, with contributions from Antoine Adde \email{antoine.adde@unil.ch}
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
evaluation <- ecospat.CCV.communityEvaluation.bin(fit,
  thresholds = "FIXED", community.metrics = c("SR.deviation", "Sorensen"))
# Richness deviation and Sorensen similarity at held-out sites.
head(evaluation$CommunityEvaluationMetrics.EvaluationSites[!folds[, 1],
  "FIXED", , 1])
}
