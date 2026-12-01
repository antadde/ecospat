\name{ecospat.ESM.VarContrib}
\alias{ecospat.ESM.VarContrib}

\title{Relative Predictor Contribution in Ensembles of Small Models}
\description{
Compares the weights of bivariate models that contain or exclude a
predictor, for each selected algorithm.
}
\usage{
    ecospat.ESM.VarContrib(ESM.modeling.output,
                           ESM_EF.output)
}

\arguments{
    \item{ESM.modeling.output}{A modeling result list returned by \code{\link[ecospat]{ecospat.ESM.Modeling}}.}
    \item{ESM_EF.output}{The corresponding ensemble result list returned by \code{\link[ecospat]{ecospat.ESM.EnsembleModeling}}.}
}
\details{
For each predictor and algorithm, contribution is calculated as the ratio
of the mean weight of bivariate members containing that predictor to the
mean weight of members not containing it:
\describe{
  \item{Ratio greater than 1}{Members containing the predictor have
  higher mean weights than those excluding it.}
  \item{Ratio equal to 1}{Both groups have equal mean weights.}
  \item{Ratio below 1}{Members containing the predictor have lower mean
  weights than those excluding it.}
}
The ratio is dimensionless, not a percentage; contributions need not sum
to one and are not restricted to the interval 0--1. They describe the
association between predictor membership and the evaluation-based weights,
not permutation importance, causal effects or isolated predictor effects.
Correlations among predictors and the other predictor in each pair can
influence the ratio.

\strong{Which members enter the comparison?} Single-algorithm ensembles
use the retained members only. Mixed-algorithm ensembles include known
zero weights assigned to evaluated members excluded during selection;
these zeros enter both the sums and group counts. Unavailable member
weights are not treated as zeros. Mixed calculations require all
predictor pairs, so incomplete pair coverage or missing weights give
undefined contributions.

For mixed ensembles, \code{EF} is the algorithm-weighted mean of the
algorithm-specific ratios, omitting missing ratios and matching weights
by name. At least three predictors and nonempty comparison groups are
needed to calculate the ratio. An empty group, missing required weights
or a zero denominator gives \code{NA}. Undefined contributions and
nonfinite aggregate results are reported with warnings.

The calculation uses the native modeling and ensemble result lists,
without refitting. It differs from the ESM contribution measure returned
by \code{\link{ecospat.CCV.modeling}}, which uses a difference of mean
weights rescaled to 0--1 rather than this ratio.
}
\value{
A data frame with environmental predictors in rows, selected algorithms
in columns and an additional \code{EF} column for mixed-algorithm
ensembles. Undefined contributions are \code{NA}.

}
\section{Example workflow}{
After running the example in \code{\link{ecospat.ESM.Modeling}}:
\preformatted{
contributions <- ecospat.ESM.VarContrib(modeling, ensemble)
contributions
}
}
\author{
Olivier Broennimann <Olivier.Broennimann@unil.ch>,
with contributions from Heidi Mod \email{Heidi.mod1@gmail.com},
Daniel Scherrer \email{daniel.j.a.scherrer@gmail.com} and Antoine Adde \email{antoine.adde@unil.ch}.
}

\seealso{
\code{\link{ecospat.ESM.Modeling}},
\code{\link{ecospat.ESM.EnsembleModeling}},
\code{\link{ecospat.ESM.responsePlot}},
\code{\link{ecospat.CCV.modeling}}
}
