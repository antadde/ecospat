\name{ecospat.boyce}
\alias{ecospat.boyce}
\title{Boyce Index for Presence-Only Model Evaluation}
\description{
Evaluate how well predicted suitability is associated with observed
presences relative to the available background predictions. Absence records are not
required. The default continuous Boyce index uses moving windows and
Spearman rank correlation. Fixed suitability classes and alternative
correlation methods are also available.
}
\usage{
ecospat.boyce(fit, obs, nclass = 0, window.w = "default", res = 100,
             PEplot = TRUE, rm.duplicate = TRUE, method = "spearman")
}
\arguments{
  \item{fit}{Background suitability values: a nonempty finite numeric vector
  without dimensions, or a single-layer \code{SpatRaster} from \pkg{terra}.
  Missing raster cells (NA/NaN) are excluded; infinite values and rasters
  with no usable values are rejected.}
  \item{obs}{Suitability values at presence sites, supplied as a finite
  numeric vector without dimensions, not presence/absence labels. If
  \code{fit} is a \code{SpatRaster}, a two-column numeric matrix or
  data.frame of x/y coordinates may also be supplied. Coordinates must be
  finite, in the raster's CRS, and each must extract a finite suitability
  value from within the raster. No CRS transformation is performed.
  Repeated records are retained. Empty numeric vectors and valid zero-row
  coordinate tables are allowed.}
  \item{nclass}{\code{0} for moving windows (default); a positive integer
  for that number of equally spaced fixed classes; or a vector of at least
  two distinct, finite interior thresholds to define classes manually.
  Thresholds are sorted and must lie strictly inside the combined suitability
  range. A scalar is always a class count, not a threshold.}
  \item{window.w}{Moving-window width: \code{"default"} uses one tenth of
  the \code{fit} range. An explicit width must be a finite positive numeric
  scalar no greater than the combined suitability range. Ignored for fixed
  classes. See Details for constant predictions.}
  \item{res}{A finite positive integer specifying the number of steps between
  moving-window positions. Normally, \code{res} steps give \code{res + 1}
  windows (101 by default). Ignored for fixed classes.}
  \item{PEplot}{Whether to draw the predicted-to-expected (P/E) ratio against
  suitability. A single logical value; numeric 0/1 is also accepted.}
  \item{rm.duplicate}{Whether to retain only the last position in each run
  of exactly equal consecutive P/E ratios when calculating the correlation.
  A single logical value; numeric 0/1 is also accepted.}
  \item{method}{Correlation method: \code{"spearman"} (default),
  \code{"pearson"} or \code{"kendall"}. Unambiguous abbreviations are
  accepted. The method is validated even when the score is undefined.}
}
\details{
Boyce et al. (2002) evaluated presence frequencies relative to availability
across ordered suitability classes. Hirzel et al. (2006) developed the
continuous Boyce index using constant-width moving windows and Spearman
rank correlation.

\strong{Workflow:}
\enumerate{
  \item Supply predicted suitability values for the background (\code{fit})
  and at observed presence sites (\code{obs}).
  \item Define suitability intervals using moving windows (default) or
  fixed classes.
  \item Calculate the P/E ratio for each informative interval.
  \item Calculate the correlation between suitability and P/E, after
  optional removal of consecutive duplicate ratios.
  \item Examine both the index and the P/E curve.
}
}
\section{Scientific interpretation}{
For each suitability interval \eqn{W}, this function calculates the
observed presence frequency and the expected frequency based on the
background:
\deqn{P(W) = N_{\mathrm{obs}}(W) / N_{\mathrm{obs}}, \qquad
       E(W) = N_{\mathrm{fit}}(W) / N_{\mathrm{fit}}.}{P(W) = N_obs(W) / N_obs; E(W) = N_fit(W) / N_fit.}
The numerators count presence records and background values within the
interval; the denominators are their respective totals. Both frequencies
are proportions. In the historical predicted-to-expected (P/E) terminology,
\eqn{P} is based on predicted suitability values at observed presence sites,
not on presences predicted by the model. No binary threshold is needed.

Relative to the background, \eqn{P/E} is greater than one for
overrepresented presences, equal to one when the frequencies match,
and less than one for underrepresented presences. For example, if 20 of
100 observed presences and 100 of 1000 background values fall within an
interval, \eqn{P = 0.2}, \eqn{E = 0.1} and \eqn{P/E = 2}. Presences are
then twice as frequent in this interval as expected from the background.

The index summarizes the association between suitability and P/E.
Defined values range from -1 to 1:
\itemize{
  \item Positive values indicate that presences tend to be increasingly
  represented, relative to the background, towards higher suitability.
  \item Negative values indicate the opposite tendency.
  \item Values near zero indicate little association according to the
  chosen correlation; they do not establish that the predictions are random.
}
A high index does not establish probability calibration. Background choice
and sampling bias affect interpretation. Raster cells are counted equally,
without cell-area weights. Use independent evaluation presences whenever
possible.
}
\section{Moving windows and fixed classes}{
The suitability range extends from the minimum to the maximum of the
combined \code{fit} and \code{obs} values. Moving windows begin at the lower
boundary and the final window reaches the upper boundary. Each window
includes both endpoints. With overlapping windows, a record may contribute
to multiple intervals, so frequencies across windows need not sum to one.
The width controls the smoothing of the P/E curve, while \code{res} controls
the spacing between window positions. Neither is adjusted automatically.

A positive window width equal to the full combined range gives one interval.
A zero default width is allowed only when all suitability values are
identical. If the \code{fit} range is zero but the combined range is not,
specify a positive width.

With fixed classes, \code{nclass = k} defines exactly \code{k}
nondegenerate classes using \code{k + 1} ordered boundaries.
Manual thresholds and the two range endpoints define the full partition.
Classes include their lower boundary and exclude their upper boundary,
except that the final class includes the maximum. Each value belongs to
one class. Fixed classes require a nonzero suitability range.
}
\section{Correlation and duplicate handling}{
Spearman rank correlation is the conventional continuous Boyce measure.
Pearson measures linear association, whereas Kendall assesses rank
concordance. Pearson uses the returned interval midpoints (\code{HS});
Spearman and Kendall retain the lower-boundary rank convention.
The change from lower boundaries to midpoints for Pearson can affect
scores for unequal-width classes. For equal-width intervals, it leaves
Pearson correlations unchanged in ordinary numerical conditions.
At extreme offsets or very small interval spacing, floating-point
rounding can cause differences, ties or undefined midpoint correlations.

P/E ratios are rounded to ten decimal places before duplicate handling.
With \code{rm.duplicate = TRUE}, only the last position in each consecutive
run of equal retained ratios is used for correlation. For example, for
ratios 0.5, 1, 1, 2, the first, third and fourth positions are used.
Nonconsecutive repeats remain. This changes the influence of repeated
values on the score, not the returned P/E curve.

These interval discretization and duplicate-handling conventions, and the
additional correlations, are implementation choices in ecospat.
}
\section{Input checks and undefined results}{
Numeric inputs are validated without filtering, imputation or coercion.
Suitability values need not be probabilities: negative values and the
0--1000 scale are supported. Invalid presence coordinates or extracted
values cause errors, not silent removal of records.

An interval with \eqn{P=0} and \eqn{E>0} has a valid zero ratio.
Intervals with \eqn{P=E=0} are excluded. If \eqn{P>0} and \eqn{E=0},
the index is undefined: a warning is emitted, \code{cor = NA} is returned,
and the infinite ratio and its midpoint are retained for diagnosis.

Moving windows can leave gaps if their spacing is large relative to their
width. If any background or presence values fall outside all windows,
a warning reports the two counts and recommends increasing \code{res} or
\code{window.w}. The correlation is undefined (\code{NA}), but the P/E
ratios, frequency denominators and interval midpoints are preserved.
Gaps alone do not invalidate a score if all input values are covered.
Fixed classes are unaffected.

Presence suitability values outside the sampled background range trigger
a warning but remain in the combined range and calculation. Such values
do not necessarily invalidate the index, provided the informative intervals
have positive expected frequencies and all other conditions for correlation
are met.

Empty observations, fewer than two selected pairs, or constant ratios or
correlation coordinates yield an undefined correlation (\code{NA}).
R's correlation routine may warn about zero standard deviation.
}
\section{The P/E plot}{
The curve complements the index by showing where presences are
overrepresented or underrepresented along the suitability gradient.
Declining portions reveal departures from the expected increasing
relationship, while flat portions may indicate limited differentiation
between suitability levels. Different curve shapes can have the same
rank correlation.

Points are drawn at interval midpoints. In ordinary plots, grey points
show all retained ratios and black points mark those selected for
correlation after duplicate handling. For unsupported or uncovered evaluations,
finite diagnostic points are displayed where possible, with an undefined
index label; infinite ratios are not plotted. Empty diagnostics
produce a labelled empty frame.
}
\value{
A list with three components, in this order:
\item{F.ratio}{Numeric vector of P/E ratios, rounded to ten decimal places
and ordered by interval position. Intervals with P=E=0 are excluded;
valid zeros and diagnostic infinities are retained.}
\item{cor}{The selected correlation coefficient, rounded to three decimal
places, or \code{NA} when undefined.}
\item{HS}{Numeric vector of interval midpoints (habitat suitability), aligned
with \code{F.ratio}. Duplicate handling does not shorten either vector.
Empty observations give empty vectors.}
}
\author{Blaise Petitpierre \email{bpetitpierre@gmail.com} and Frank Breiner
\email{frank.breiner@unil.ch}, with updates by Flavien Collart and
Antoine Adde \email{antoine.adde@unil.ch}.}
\references{
Boyce, M.S., P.R. Vernier, S.E. Nielsen and F.K.A. Schmiegelow. 2002.
Evaluating resource selection functions. \emph{Ecol. Model.},
\bold{157}, 281--300.
\url{https://doi.org/10.1016/S0304-3800(02)00200-4}.

Hirzel, A.H., G. Le Lay, V. Helfer, C. Randin and A. Guisan. 2006.
Evaluating the ability of habitat suitability models to predict species
presences. \emph{Ecol. Model.}, \bold{199}, 142--152.
\url{https://doi.org/10.1016/j.ecolmodel.2006.05.017}.
}
\seealso{
\code{\link{ecospat.ESM.EnsembleEvaluation}},
\code{\link{ecospat.ESM.threshold}}
}
\examples{
data("ecospat.testData")
# Stored GLM predictions illustrate evaluation without refitting a model.
fit <- ecospat.testData$glm_Saxifraga_oppositifolia
obs <- fit[ecospat.testData$Saxifraga_oppositifolia == 1]

# Moving windows reveal how presence representation changes with suitability.
# P/E > 1 indicates more presences than expected from this background.
boyce <- ecospat.boyce(fit = fit, obs = obs)
boyce$cor
head(data.frame(HS = boyce$HS, PE = boyce$F.ratio))

# Five disjoint classes provide a coarser view of the same relationship.
# A different score reflects a different grouping of the suitability values.
classes <- ecospat.boyce(fit = fit, obs = obs, nclass = 5)
classes$cor
data.frame(HS = classes$HS, PE = classes$F.ratio)

# Raster input: extract suitability at observed presence coordinates.
# The masked cell (NA) is excluded from the background.
suitability <- terra::rast(nrows = 2, ncols = 3, xmin = 0, xmax = 3,
  ymin = 0, ymax = 2, crs = "EPSG:4326", vals = c(0, 0.25, 0.5, 0.75, 1, NA))
xy <- terra::xyFromCell(suitability, c(3, 5))
raster_boyce <- ecospat.boyce(fit = suitability, obs = xy,
  nclass = 2, PEplot = FALSE)
raster_boyce$cor
}
