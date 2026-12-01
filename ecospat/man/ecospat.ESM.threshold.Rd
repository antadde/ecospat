\name{ecospat.ESM.threshold}
\alias{ecospat.ESM.threshold}

\title{Full-Data Evaluation and Binary Thresholds for Ensembles of Small Models}
\description{
Calculates training-data evaluation scores and probability thresholds for
turning algorithm-level ESM projections into binary presence--absence
predictions.
}
\usage{
    ecospat.ESM.threshold( ESM.EnsembleModeling.output,
                           PEplot = FALSE)
}
\arguments{
    \item{ESM.EnsembleModeling.output}{An ensemble result list returned by \code{\link[ecospat]{ecospat.ESM.EnsembleModeling}}.}
    \item{PEplot}{Logical indicating whether to plot the predicted-to-expected ratios used for the Boyce index. Defaults to \code{FALSE}; see \code{\link[ecospat]{ecospat.boyce}}.}

}
\details{
The function evaluates the Full-data predictions in \code{ESM.fit}, using
the observed binary response (\code{resp.var}). These are predictions at
the observations used to fit the Full models. The scores are training-data
diagnostics, not independent validation or pooled scores. For held-out
evaluation, see \code{\link{ecospat.ESM.EnsembleModeling}} and
\code{\link{ecospat.ESM.EnsembleEvaluation}}.

For multiple algorithms, one row is returned per Full algorithm prediction
column. No threshold is calculated for the final mixed \code{EF} ensemble,
because \code{ESM.fit} does not contain a Full combined-EF prediction.

Predictions are divided by 1,000 before evaluation. All returned cutoffs
use the 0--1 scale, unlike the 0--1000 ensemble projections. Divide the
projections by 1,000 or multiply the threshold by 1,000 before applying it.
}
\section{Thresholds and evaluation scores}{
\describe{
  \item{\code{TSS.th}}{The cutoff maximizing sensitivity plus specificity,
  calculated by \code{PresenceAbsence::optimal.thresholds} on a grid from
  0 to 1 in steps of 0.01, with the arithmetic mean of tied optimal
  cutoffs. Sensitivity, specificity, Kappa and TSS are evaluated at this
  cutoff. PresenceAbsence classifies predictions strictly greater than
  the cutoff as present, except at zero where equality is included.}
  \item{\code{MPA1.0}, \code{MPA0.95}, \code{MPA0.90}}{Minimum predicted
  area (MPA) cutoffs based only on predictions at observed presences:
  the minimum, 5th percentile and 10th percentile, respectively.
  Their intended retained fractions of observed presences are 1, 0.95
  and 0.90; these are probability cutoffs, not spatial area estimates.
  Default R quantile interpolation and rounding to three decimals mean
  that finite-sample retained fractions need not equal these values exactly.}
  \item{\code{Boyce.th.min}, \code{Boyce.th.max}}{Cutoffs derived from the
  predicted-to-expected (P/E) ratio curve described below.}
}
AUC is direction-preserving (half credit for ties and values below 0.5
retained); SomersD is signed (2 AUC minus 1). AUC standard errors use
the rank-based definition.
}
\section{Boyce index and P/E thresholds}{
The Boyce index uses \code{\link{ecospat.boyce}} with its default moving
windows, duplicate handling and Spearman correlation. All Full predictions
represent the available suitability values, and predictions at presences
represent the observed values. A P/E ratio greater than one indicates
that presences are more frequent than expected in that suitability window.

Boyce thresholds are midpoints of adjacent window centers that bracket an
upward crossing of P/E = 1. If all finite ratios at most one precede all
finite ratios greater than one, both cutoffs use the last window at or below
one and the first above one. Otherwise, the minimum cutoff uses the first
window above one and its preceding window; the maximum cutoff uses the
last window at or below one and its following window. Each bracket must
contain adjacent, finite ratios and window centers, with an upward crossing.
An undefined Boyce correlation does not by itself invalidate a valid bracket.

Set \code{PEplot = TRUE} to display the P/E plot when sufficient finite
windows are available. An unavailable plot is skipped with a warning.
}
\section{Unavailable diagnostics}{
Accuracy metrics require complete finite predictions and both binary
response classes. MPA requires valid binary responses and finite
predictions at observed presences; missing absence predictions do not
invalidate MPA. Boyce additionally requires finite predictions at all
observations. Without presences, MPA and Boyce are undefined.

Unavailable diagnostics return \code{NA} with model-specific warnings.
A missing Boyce crossing bracket invalidates only its corresponding
threshold. Constant predictions can yield valid accuracy and MPA results
even when Boyce is undefined.
}
\value{
A data frame with one row per Full prediction column and the following fields:
\item{model}{The prediction-column identifier.}
\item{sensitivity, specificity, Kappa, TSS}{Accuracy measures at the
sensitivity-plus-specificity cutoff.}
\item{AUC, SomersD}{Direction-preserving AUC and signed SomersD.}
\item{sensitivity.sd, specificity.sd, Kappa.sd, AUC.sd}{Standard errors of
the corresponding measures.}
\item{Boyce}{The Boyce index.}
\item{TSS.th}{The sensitivity-plus-specificity cutoff.}
\item{MPA1.0, MPA0.95, MPA0.90}{Thresholds based on the minimum, 5th percentile
and 10th percentile of presence predictions.}
\item{Boyce.th.min, Boyce.th.max}{Thresholds based on predicted-to-expected
ratio crossings, as described above.}
All thresholds use the 0--1 scale. Undefined diagnostics are \code{NA};
with no Full prediction columns, the result is \code{NULL}.
}

\section{Example workflow}{
After running the example in \code{\link{ecospat.ESM.Modeling}}:
\preformatted{
cutoffs <- ecospat.ESM.threshold(ensemble)
cutoffs[, c("model", "TSS.th", "MPA0.95")]
}
For example, convert a GLM ensemble prediction to the 0--1 scale before
applying a cutoff from its Full GLM row. Do not apply a cutoff from one
algorithm to a different algorithm or directly to the mixed EF prediction.
}
\author{
Frank Breiner \email{frank.breiner@unil.ch},
with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
}
\references{
Hirzel, Alexandre H., et al. Evaluating the ability of habitat suitability models to predict species presences. \emph{Ecological modelling}, \bold{199.2} (2006): 142-152.

Engler, Robin, Antoine Guisan, and Luca Rechsteiner. An improved approach for predicting the distribution of rare and endangered species from occurrence and pseudo-absence data. \emph{Journal of applied ecology}, \bold{41.2} (2004): 263-274.

Fielding, Alan H., and John F. Bell. A review of methods for the assessment of prediction errors in conservation presence/absence models. \emph{Environmental conservation}, \bold{24.1} (1997): 38-49.
          }

\seealso{
\code{\link{ecospat.ESM.Modeling}},
\code{\link{ecospat.ESM.EnsembleModeling}},
\code{\link{ecospat.ESM.EnsembleEvaluation}},
\code{\link{ecospat.ESM.EnsembleProjection}},
\code{\link{ecospat.boyce}}, \code{\link{ecospat.mpa}}
}
