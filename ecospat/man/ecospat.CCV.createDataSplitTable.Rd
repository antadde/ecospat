\name{ecospat.CCV.createDataSplitTable}
\alias{ecospat.CCV.createDataSplitTable}
\title{Create Shared Community Cross-Validation Partitions}
\description{Creates shared calibration and evaluation site partitions for
community cross-validation (CCV), optionally accounting for species presence
and absence counts in the calibration subsets.}
\usage{
ecospat.CCV.createDataSplitTable(NbRunEval, DataSplit, validation.method,
  NbSites, sp.data = NULL, minNbPresences = NULL, minNbAbsences = NULL,
  maxNbTry = 1000)
}
\arguments{
  \item{NbRunEval}{Positive integer number of calibration/evaluation runs.}
  \item{DataSplit}{Target percentage of sites used for calibration, from
  50 to 100. Choose a percentage and number of runs that leave evaluation
  sites in each run (see Details).}
  \item{validation.method}{Partition method: \code{"cross-validation"} or
  \code{"split-sample"}.}
  \item{NbSites}{Number of sites; ignored when \code{sp.data} is supplied.}
  \item{sp.data}{Optional data frame of complete numeric or logical 0/1
  responses, with sites in rows and distinctly named species in columns.}
  \item{minNbPresences, minNbAbsences}{Minimum numbers of presences and
  absences, respectively, required for each species in every calibration
  subset. Both must be supplied and nonnegative when \code{sp.data} is supplied.}
  \item{maxNbTry}{Maximum number of partition candidates considered when
  \code{sp.data} is supplied; must be positive and less than \eqn{10^9}.}
}
\details{
The same site partition is used for all species in each run, so species
predictions can be evaluated together at the community level.

\strong{Partition methods:}
\describe{
  \item{\code{"split-sample"}}{Independently samples
  \code{round(DataSplit * NbSites / 100)} calibration sites without
  replacement in each run; the remaining sites are used for evaluation.
  Evaluation subsets can overlap across runs. When \code{sp.data} is
  supplied, its number of rows replaces \code{NbSites}.}
  \item{\code{"cross-validation"}}{Randomly assigns sites to
  \code{NbRunEval} groups. Each run uses a rotating combination of
  \code{round(DataSplit * NbRunEval / 100)} groups for calibration and the
  remaining groups for evaluation. For example, five runs with
  \code{DataSplit = 80} use four groups for calibration and one for
  evaluation. Other settings may hold out more than one group per run.}
}
Rounding and group sizes can affect the realized calibration percentage.
In particular, even a percentage below 100 can result in no held-out
sites. Check that each run contains both calibration and evaluation
sites before passing the matrix to \code{\link{ecospat.CCV.modeling}}.
The partitions are random rather than spatially defined. Use
\code{set.seed} before generating partitions for reproducibility.

\strong{Optional species constraints:}
When \code{sp.data} is supplied, the function searches for a shared partition
that satisfies the minimum presence and absence counts for as many species
as possible in every calibration run. The first candidate with the highest
number of eligible species is retained. The search stops when all species
meet the constraints or \code{maxNbTry} is reached. Species not meeting
the constraints in the returned partition are reported.

These constraints apply only to calibration data and do not guarantee
adequate presence or absence counts in the evaluation subsets. To align
them with the modeling requirements, use \code{minNbPredictors} times the
number of predictors for SDMs, or twice \code{minNbPredictors} for bivariate
ESMs. Final species eligibility is determined by
\code{\link{ecospat.CCV.modeling}}.
}
\value{
A logical matrix with sites in rows and runs in columns. \code{TRUE}
denotes calibration and \code{FALSE} evaluation. Rows follow input site
order. Without species constraints, columns are named \code{_allData_RUN1},
etc.; when \code{sp.data} is supplied, columns are unnamed and can be
named explicitly.

The matrix can be supplied as \code{DataSplitTable} to
\code{\link{ecospat.CCV.modeling}} to reuse the same partitions.
}
\seealso{\code{\link{ecospat.CCV.modeling}},
\code{\link{ecospat.CCV.communityEvaluation.bin}},
\code{\link{ecospat.CCV.communityEvaluation.prob}}}
\author{
Daniel Scherrer, with contributions from Antoine Adde \email{antoine.adde@unil.ch}
and the ecospat contributors.
}
\examples{
set.seed(42)
folds <- ecospat.CCV.createDataSplitTable(
  NbRunEval = 2, DataSplit = 75, validation.method = "split-sample",
  NbSites = 40)

# Calibration and evaluation site counts in each run.
colSums(folds)
colSums(!folds)
}
