\name{ecospat.CCV.communityEvaluation.prob}
\alias{ecospat.CCV.communityEvaluation.prob}
\title{Evaluate Probabilistic Community Predictions}
\description{Evaluates species richness and community composition from
community cross-validation (CCV) probability predictions, without requiring a
predefined binary threshold. Calibration and held-out sites are evaluated
separately.}
\usage{
ecospat.CCV.communityEvaluation.prob(ccv.modeling.data,
  community.metrics = c("SR.deviation", "community.AUC", "Max.Sorensen",
    "Max.Jaccard", "probabilistic.Sorensen", "probabilistic.Jaccard"),
  parallel = FALSE, cpus = 4)
}
\arguments{
  \item{ccv.modeling.data}{The result returned by \code{\link{ecospat.CCV.modeling}()}.}
  \item{community.metrics}{Character vector selecting from \code{"SR.deviation"}, \code{"community.AUC"}, \code{"Max.Sorensen"}, \code{"Max.Jaccard"}, \code{"probabilistic.Sorensen"} and \code{"probabilistic.Jaccard"}. See the sections below for the interpretation of the measurements and null-model comparisons.}
  \item{parallel, cpus}{Whether to evaluate in parallel using the optional \pkg{snowfall} package, and the number of workers. Evaluation is sequential when \pkg{snowfall} is unavailable.}
}
\details{
Probabilities stored on the 0--1000 scale by
\code{\link{ecospat.CCV.modeling}} are divided by 1000. Computations use the
modeled species only, and the original site order is reconstructed using
\code{DataSplitTable}. Excluded species contribute neither to metric
denominators nor to null-model species pools. The modeled species pool is
the same across runs.

Missing or nonfinite predictions are unavailable. Prediction-dependent
measurements are \code{NA} for an incomplete community prediction, but
observed richness (\code{SR.obs}) remains known when requested. Observed
responses must be complete numeric or logical 0/1 values; structural padding
is ignored.
}
\section{Species richness}{
Selecting \code{"SR.deviation"} returns observed richness and predictions
based on the Poisson-binomial distribution (\pkg{poibin}), which assumes
independent Bernoulli species occurrences given their predicted probabilities.
\describe{
  \item{\code{SR.obs}}{Observed number of species.}
  \item{\code{SR.mean}}{Expected richness, equal to the sum of species
  presence probabilities.}
  \item{\code{SR.dev}}{Expected minus observed richness (positive values
  indicate overprediction).}
  \item{\code{SR.sd}}{Standard deviation of predicted richness.}
  \item{\code{SR.prob}}{One-sided cumulative probability: the probability of
  predicted richness at or below the observed value when expected richness
  is at least as large as observed, and at or above the observed value
  otherwise. This differs from the probability of exactly the observed
  richness.}
  \item{\code{SR.imp.*}}{Ratio of the probability of exactly the observed
  richness under the predictions to that under a null model.}
}
}
\section{Community composition}{
\describe{
  \item{\code{community.AUC}}{Directed rank AUC across species at a site:
  the probability that a randomly selected observed-present species receives
  a higher prediction than a randomly selected observed-absent species,
  counting ties as half credit. Both observed classes are required and
  scores below 0.5 are retained. The returned column is \code{Community.AUC}.
  This differs from the species-level AUC across sites.}
  \item{\code{Max.Sorensen}, \code{Max.Jaccard}}{Maximum binary similarity
  at each site across 101 common probability cutoffs from 0 to 1 in steps of
  0.01. The observed community at the site is used to identify the maximum.
  These are descriptive best-agreement scores, not evaluations of a threshold
  selected independently of the observations at that site. Both similarities
  equal one when the observed and thresholded communities are empty.}
  \item{\code{probabilistic.Sorensen}, \code{probabilistic.Jaccard}}{
  Probabilistic similarity measures based on predicted probabilities.
  Let A be the sum of probabilities of observed-present species, and F the
  sum of probabilities of observed-absent species at or above the minimum
  probability of an observed-present species. Sorensen follows Scherrer
  et al. (2020), Equation 9, \eqn{2A/(2A+F)}; Jaccard is \eqn{A/(A+F)}.
  Ties are included. A perfect binary match with at least one observed
  presence returns one. No observed presences or a zero denominator gives
  \code{NA}.}
  \item{\code{composition.imp.*}}{Ratio of the probability of the exact
  observed presence--absence assemblage under the predictions to that under
  a null model. This probability is the product of the presence probabilities
  for observed-present species and the absence probabilities for
  observed-absent species, under the same independence assumption.}
}
}
\section{Null-model comparisons}{
Richness and composition improvement ratios compare the predictions with
three null models:
\describe{
  \item{\code{.05}}{Presence probability 0.5 for every species and site.}
  \item{\code{.average.SR}}{A common presence probability equal to mean
  observed richness divided by the number of modeled species.}
  \item{\code{.prevalence}}{Presence probability for each species equal to
  its observed prevalence.}
}
Mean richness and species prevalences are calculated separately for each
calibration or evaluation subset in each run, using all observations in
that subset, including sites lacking predictions. These are descriptive
reference models, not independently fitted predictions.

A ratio greater than one means that the predicted probabilities assign a
higher probability to the observed richness or assemblage than the null
model; a ratio of one indicates equal probabilities, and a ratio below one
favors the null model. Zero-denominator comparisons return \code{NA}.
}
\value{
A list with three fields:
\item{DataSplitTable}{The shared calibration matrix.}
\item{CommunityEvaluationMetrics.CalibrationSites,
CommunityEvaluationMetrics.EvaluationSites}{Scores by site, measurement and run,
rounded to three significant digits. Original site order is preserved; values
outside the corresponding subset are \code{NA}. Run labels follow the compact arrays.}
With all metrics selected, there are 16 measurement columns. Selecting
\code{"SR.deviation"} returns the eight richness columns
\code{SR.obs}, \code{SR.mean}, \code{SR.dev}, \code{SR.sd}, \code{SR.prob},
\code{SR.imp.05}, \code{SR.imp.average.SR} and \code{SR.imp.prevalence}.
Selecting any composition metric returns the requested composition columns
(including \code{Community.AUC} when requested) and the three null-model
comparisons \code{composition.imp.05}, \code{composition.imp.average.SR}
and \code{composition.imp.prevalence}.
For binary predictions by species, see
\code{\link{ecospat.CCV.communityEvaluation.bin}}.
}
\section{Files and side effects}{Returns results without creating files or
directories. Use \code{saveRDS} and \code{readRDS} for user-controlled saving.}
\references{
Scherrer, D., Mod, H. K. & Guisan, A. (2020). How to evaluate community predictions without thresholding? \emph{Methods in Ecology and Evolution}, \bold{11}(1), 51--63. \doi{10.1111/2041-210X.13312}
}
\seealso{\code{\link{ecospat.CCV.modeling}}, \code{\link{ecospat.CCV.communityEvaluation.bin}}}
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
evaluation <- ecospat.CCV.communityEvaluation.prob(fit,
  community.metrics = "SR.deviation")
# Observed and expected richness at held-out sites.
head(evaluation$CommunityEvaluationMetrics.EvaluationSites[!folds[, 1],
  c("SR.obs", "SR.mean", "SR.dev", "SR.prob"), 1])
}
