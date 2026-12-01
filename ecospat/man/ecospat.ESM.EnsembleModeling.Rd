\name{ecospat.ESM.EnsembleModeling}
\alias{ecospat.ESM.EnsembleModeling}

\title{Construct and Evaluate Ensembles of Small Models}
\description{
Evaluates bivariate models on held-out observations, selects and weights
models, and combines them into algorithm-level and, optionally,
mixed-algorithm ensembles (Lomba et al., 2010; Breiner et al., 2015).
}
\usage{
    ecospat.ESM.EnsembleModeling( ESM.modeling.output,
                                  weighting.score,
                                  threshold=NULL,
                                  models=NULL,
                                  pooled.evaluation=TRUE)
}
\arguments{
    \item{ESM.modeling.output}{A modeling result list returned by \code{\link[ecospat]{ecospat.ESM.Modeling}}.}

    \item{weighting.score}{Evaluation metric for ensemble weighting: \code{"AUC"}, \code{"TSS"}, \code{"Boyce"}, \code{"Kappa"} or \code{"SomersD"}. If omitted, uses the metric stored in \code{ESM.modeling.output}.}
    \item{threshold}{Single finite numeric cutoff for selecting bivariate-model
and algorithm-level weights. \code{NULL} uses 0.5 for AUC and 0 for the
other metrics. Only strictly positive weights above the cutoff are eligible.}
    \item{models}{One or more distinct fitted algorithms from \code{"GLM"}, \code{"GAM"}, \code{"RF"} and \code{"GBM"}. \code{NULL} selects all fitted algorithms.}

    \item{pooled.evaluation}{Logical indicating whether to evaluate predictions
pooled across runs in addition to the per-run evaluations. Defaults to
\code{TRUE}; pooling does not affect model selection or weights.}
}
\details{
Use this function after \code{\link{ecospat.ESM.Modeling}} to construct
ensembles from fitted bivariate models. For each requested algorithm,
eligible bivariate predictions are combined using validation-based weights.
If multiple algorithms are selected, the algorithm-level ensembles are
also combined into a final ensemble (\code{EF}).

Individual member probabilities are multiplied by 1,000 and rounded before
evaluation and aggregation. Unrounded fitting predictions remain available
in the modeling result. Rounding can introduce ties and affect scores
and weights.
}
\section{Member evaluation and weighting}{
Weights are based on the mean performance of each bivariate member across
evaluation runs (excluding the Full-data fit). The selected metric determines
how these scores are calculated:
\describe{
  \item{AUC}{Validation AUCs are rounded to three decimals, averaged across
  available runs and rounded to four decimals.}
  \item{SomersD}{Twice the four-decimal mean AUC minus one.}
  \item{TSS and Kappa}{For each run, the selected metric is optimized on
  calibration predictions using a rounded 100-point prediction-range
  threshold grid (with special handling for constant predictions and
  short grids). The median of tied optimal cutoffs is applied to the
  validation predictions. Validation scores are rounded to three decimals,
  and their available-run mean to four decimals.}
  \item{Boyce}{Calculated from held-out predictions and the predictions
  at held-out presences, using \code{\link{ecospat.boyce}}. The mean of
  available validation scores is rounded to four decimals.}
}
Undefined or unavailable validation scores are omitted from the mean.
A member with no defined validation score receives no weight.
The same pair weights are used for each run and the Full-data ensemble.

A member is eligible only when its weight is finite, strictly positive and
above \code{threshold}, and its Full-data fit and predictions are usable
(with no recorded Full failure). Every requested algorithm must retain at
least one eligible pair. Within a run, weights are renormalized over members
with available predictions; if none are available, predictions remain
\code{NA}. Calibration and validation diagnostics are retained for
unavailable or excluded members where calculable.

Single-algorithm ensembles return only the retained member weights.
Mixed-algorithm ensembles also retain named zero weights for evaluated
members with usable Full fits and predictions that fail the weight
selection rule; members with undefined weights or unavailable Full results
are omitted. This distinction matters for
\code{\link{ecospat.ESM.VarContrib}}.
}
\section{Algorithm-level and mixed ensembles}{
Each algorithm-level ensemble is evaluated separately on the held-out
observations of each run. AUC is direction-preserving (values below 0.5
are retained and ties receive half credit); SomersD is signed
(2 AUC minus 1). AUC standard errors use the rank-based definition.

For these ensemble-level scores, the validation cutoff maximizes
sensitivity plus specificity (\code{MaxSens+Spec}); Kappa is evaluated
at that same cutoff, rather than at its own optimum. These are descriptive
held-out evaluation scores, not scores using a cutoff independently
selected on calibration data. This differs from the bivariate TSS and
Kappa weighting procedure described above.

When multiple algorithms are selected, the mean available per-run score
for the selected weighting metric determines each algorithm's weight.
Nonfinite, nonpositive and below-or-equal-threshold weights are excluded
(set to zero); construction stops if no positive algorithm weight remains.
The final ensemble averages available algorithm-level predictions, with
weights matched by algorithm identity and renormalized at each observation.
}
\section{Pooled evaluation}{
By default, \code{\link{ecospat.ESM.EnsembleEvaluation}} is called after
selection, weighting and per-run evaluation, using AUC, SomersD, Boyce,
MaxTSS and MaxKappa. It averages held-out predictions across runs for
each observation before scoring, excluding observations never held out.
This evaluation does not refit models, draw additional random numbers,
replace per-run scores or determine weights.

Pooled MaxTSS and MaxKappa each optimize their cutoff on the pooled
observations. The mixed-ensemble assessment pools each algorithm first,
then combines their pooled predictions using the stored algorithm weights.
Set \code{pooled.evaluation = FALSE} to disable automatic pooling.
\code{\link{ecospat.CCV.modeling}} uses per-run evaluation without
automatic ESM pooling. Call the standalone evaluator to choose different
metrics or also evaluate the individual small models.
}
\value{
A list containing:
\item{species}{The species name.}
\item{ESM.fit}{A data frame containing the observed binary response
(\code{resp.var}) and rounded ensemble predictions on the 0--1000 scale.
Each run's predictions cover all modeling observations; \code{Full} columns
contain algorithm-level predictions from full-data fits. Run columns use
sequential labels \code{RUN1}, \code{RUN2}, etc.}
\item{ESM.evaluations}{A data frame of held-out ensemble scores for each
algorithm and run (and \code{EF} for mixed ensembles), including AUC, SomersD,
TSS, Kappa and Boyce. The \code{threshold} column is on the 0--1000 scale.
Full-data fits have no evaluation row.}
\item{weights}{Named bivariate-model weights based on the selected metric;
the stored values are not normalized to sum to one.}
\item{weights.EF}{Two-column table of algorithm identities and their
weights, included when multiple algorithms are selected.}
\item{failed}{Bivariate fitting, convergence or prediction failure records;
successful pairs have \code{"none"} entries.}
\item{bivariate.evaluations}{A data frame of calibration and validation
scores for the selected metric, retaining original pair and run identities
(and algorithm identities when the modeling result includes multiple
algorithms). Full-data records have no validation score.}
\item{pooled.evaluation}{A list with three components:
\describe{
\item{status}{\code{"computed"} for complete pooled results;
\code{"partial"} for incomplete coverage or undefined metrics;
\code{"unavailable"} when no usable pooled evaluation exists; or
\code{"disabled"} when pooling is disabled.}
\item{result}{Pooled scores and predictions in the format returned by
\code{\link{ecospat.ESM.EnsembleEvaluation}}, or \code{NULL} when unavailable or disabled.}
\item{reason}{An explanation of the status, or \code{NULL} for computed results.}
}}
The per-run mixed \code{EF} predictions are included in \code{ESM.fit},
but there is no Full combined-EF column. For projection onto new environments,
combine the projected members using the stored weights with
\code{\link{ecospat.ESM.EnsembleProjection}}. No member prediction files
are required when using the default in-memory projection workflow.
}
\section{Files and side effects}{
With an explicit modeling \code{outdir}, saves the complete returned list as \code{output} in an RData-format \code{.out}
file in \code{ESM.modeling.output$wd}. Filenames begin with
\code{ESM_EnsembleModeling} and include the weighting score, threshold and
modeling identifier. Existing files with the same name are overwritten.
With the default \code{outdir = NULL}, no archive is written. Save the returned
list explicitly with \code{saveRDS} to retain it across sessions.
}
\author{
Frank Breiner \email{frank.breiner@wsl.ch},
with contributions from Olivier Broennimann \email{olivier.broennimann@unil.ch},
Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
}
\references{

Lomba, A., L. Pellissier, C.F. Randin, J. Vicente, F. Moreira, J. Honrado and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant. \emph{Biological Conservation}, \bold{143},2647-2657.

Breiner F.T., A. Guisan, A. Bergamini and M.P. Nobis. 2015. Overcoming limitations of modelling rare species by using ensembles of small models. \emph{Methods in Ecology and Evolution}, \bold{6},1210-1218.

Breiner F.T., Nobis M.P., Bergamini A., Guisan A. 2018. Optimizing ensembles of small models for predicting the distribution of species with few occurrences. \emph{Methods in Ecology and Evolution}. \doi{10.1111/2041-210X.12957}
}

\seealso{
\code{\link{ecospat.ESM.Modeling}} (including a complete modeling and
evaluation example), \code{\link{ecospat.ESM.EnsembleEvaluation}},
\code{\link{ecospat.ESM.EnsembleProjection}},
\code{\link{ecospat.ESM.VarContrib}},
\code{\link{ecospat.ESM.threshold}}

}
