\name{ecospat.ESM.EnsembleEvaluation}
\alias{ecospat.ESM.EnsembleEvaluation}

\title{Evaluate Ensembles of Small Models by Pooling Held-Out Predictions}
\description{
Evaluates ensembles of small models by averaging held-out predictions
across runs for each observation before calculating performance scores
(Collart et al., 2021; Collart and Guisan, 2023).
}
\usage{
ecospat.ESM.EnsembleEvaluation(ESM.modeling.output,
                               ESM.EnsembleModeling.output,
                               metrics = c("SomersD","AUC","MaxTSS","MaxKappa","Boyce"),
                               EachSmallModels = FALSE)
}
\arguments{
  \item{ESM.modeling.output}{A modeling result list returned by \code{\link[ecospat]{ecospat.ESM.Modeling}}.}
  \item{ESM.EnsembleModeling.output}{The corresponding ensemble result list returned by \code{\link[ecospat]{ecospat.ESM.EnsembleModeling}}.}
  \item{metrics}{Character vector of evaluation metrics: \code{"SomersD"}, \code{"AUC"}, \code{"MaxTSS"}, \code{"MaxKappa"} or \code{"Boyce"}.}
  \item{EachSmallModels}{Logical indicating whether to also pool and
evaluate each individual bivariate model, including fitted pairs not
retained in the ensemble.}
}
\details{
\code{\link{ecospat.ESM.EnsembleModeling}} already returns pooled ensemble
evaluations by default in \code{pooled.evaluation$result}. Use this function
to select different metrics, evaluate individual bivariate models, or
evaluate a saved ensemble. Native GLM, GAM, RF and GBM result lists are
evaluated without refitting.

\strong{Pooling:} for each observation, average its available predictions
from runs in which it was held out. Full-data and calibration predictions
are excluded. For example, an observation held out in three runs receives
one pooled prediction, the mean of its three held-out predictions if all
are available. An observation never held out is excluded entirely.
Thus each observation contributes at most once to each pooled evaluation,
rather than being counted again for each validation run.

Member predictions are rounded to the 0--1000 scale before pooling;
the pooled predictions are expressed on the 0--1 scale. Ensemble predictions
are pooled from the stored rounded per-run predictions. With multiple
algorithms, each algorithm's predictions are pooled first; their weighted
mean is then calculated using the existing algorithm weights, renormalized
over available predictions with finite positive weights. This need not equal
pooling the per-run combined \code{EF} predictions.

\strong{Evaluation metrics:} AUC and SomersD assess discrimination
(SomersD = 2 AUC minus 1); Boyce assesses suitability at observed presences
relative to the available predictions. \code{MaxTSS} and \code{MaxKappa}
separately optimize their thresholds from 0.01 to 1.00 on the pooled
evaluation observations. They are descriptive maxima, not scores based
on thresholds selected on independent calibration data. Pooled scores
do not determine ensemble weights.

\strong{Evaluation coverage:} observations held out at least once
remain in the output even if their held-out predictions are unavailable.
Each metric is calculated using finite predictions and valid binary
responses; different models can therefore be evaluated on different
subsets. Reduced coverage and undefined metrics produce warnings, with
undefined scores returned as \code{NA}. Evaluation stops if no usable
held-out predictions are available.

With \code{EachSmallModels = TRUE}, the individual-model lists are named
by the original predictor-pair IDs, in selection order, for all selected
algorithms. Member predictions come from the modeling result, without
loading linked files. Prediction matrices retain observation identities.
}
\value{
A list containing:
  \item{ESM.evaluations}{Matrix with algorithms (and \code{ensemble} for
the mixed ensemble) in rows and requested metrics in columns.}
  \item{ESM.fit}{Matrix of pooled predictions on the 0--1 scale, with retained
observations in rows. The \code{resp} column contains the observed binary
response, \code{Fit_<algorithm>} columns contain algorithm predictions,
and \code{Fit_ensemble} contains the mixed prediction when applicable.}
  \item{ESM.evaluations.bivariate.models}{A list of score matrices, one per bivariate model, included only when \code{EachSmallModels = TRUE}.}
  \item{ESM.fit.bivariate.models}{List of pooled prediction matrices, one per
predictor pair, with a response column and prediction column for each
algorithm. Included only when \code{EachSmallModels = TRUE}.}
}
\references{
Collart, F., & Guisan, A. (2023). Small to train, small to test: Dealing with low sample size in model evaluation. \emph{Ecological Informatics}. \bold{75}, 102106. \doi{10.1016/j.ecoinf.2023.102106}

Collart, F., Hedenas, L., Broennimann, O., Guisan, A. and Vanderpoorten, A. 2021. Intraspecific differentiation: Implications for niche and distribution modelling. \emph{Journal of Biogeography}. \bold{48}, 415-426. \doi{10.1111/jbi.14009}
}
\author{
Flavien Collart \email{flavien.collart@unil.ch},
with contributions from Olivier Broennimann \email{olivier.broennimann@unil.ch}
and Antoine Adde \email{antoine.adde@unil.ch}.
}

\seealso{
\code{\link{ecospat.ESM.Modeling}} (including a complete modeling and
evaluation example), \code{\link{ecospat.ESM.EnsembleModeling}},
\code{\link{ecospat.ESM.threshold}}

}
