\name{ecospat.ESM.responsePlot}
\alias{ecospat.ESM.responsePlot}

\title{Plot Fixed-Reference Responses for Ensembles of Small Models}
\description{
Plots how predicted suitability varies along each environmental predictor,
holding the other predictors at fixed reference values (evaluation strips).
}
\usage{
    ecospat.ESM.responsePlot( ESM.EnsembleModeling.output,
                              ESM.modeling.output,
                              fixed.var.metric = 'median')
}
\arguments{
    \item{ESM.EnsembleModeling.output}{The corresponding ensemble result list returned by \code{\link[ecospat]{ecospat.ESM.EnsembleModeling}}, including named member and algorithm weights.}
    \item{ESM.modeling.output}{A modeling result list returned by \code{\link[ecospat]{ecospat.ESM.Modeling}}.}
    \item{fixed.var.metric}{Summary function or function name, such as \code{"median"} (the default), \code{"mean"}, \code{"min"} or \code{"max"}. It must return one finite numeric reference value per predictor.}
}

\details{
For each predictor, an environmental table of 1,000 rows varies that
predictor from its observed minimum to maximum and holds all other
predictors at the values determined by \code{fixed.var.metric}
(default: medians of the complete modeling data). Constant predictors
retain their constant value.

Full-data bivariate models are projected on the table and combined using
the stored member and algorithm weights. Pairs not containing the focal
predictor contribute a constant component; they are not removed.
The resulting curves describe the response of the full ensemble to a
fixed-reference environmental gradient, not a partial-dependence curve
averaged across observed environments. Correlated predictors can make
the constructed combinations unrepresentative even within the observed
ranges. These curves should not be interpreted as causal effects.

The function supports the four native algorithms and uses only those
selected by ensemble modeling. Positive-weight members must have usable
Full models and stored predictor-pair identities. Ineligible zero or
nonfinite member weights are not used. If a required model is unavailable,
the function reports an error.

Member predictions use the rounded 0--1000 scale of the projection
workflow. Weighted ensemble predictions may be fractional. Curves use
fitted response probabilities, including degenerate GLM/GAM fits.
Divide prediction columns by 1,000 for the 0--1 scale.

One panel is drawn per predictor with the same prediction-axis limits
across panels. A sole algorithm or mixed \code{EF} ensemble is shown in
red; for multiple algorithms, the individual curves are shown in
different colors, with a legend and a rug of observed predictor values.
Nonfinite predictions are excluded from plotting limits; an entirely
nonfinite result causes an error. Graphical parameters are restored on exit.
}
\value{
A list named by predictor. Each element is a data frame with 1,000 rows:
the first column (\code{data.fixed[, i]}) contains the environmental
gradient; the remaining columns contain algorithm predictions and, for
mixed ensembles, \code{EF}, on the 0--1000 scale. Nonfinite values are
retained in the returned data. Response curves are drawn on the current
graphics device.
}
\section{Files and side effects}{
Draws on the current graphics device without saving a figure or member
prediction files, including when the modeling object has an export directory.
}
\section{Example workflow}{
After running the example in \code{\link{ecospat.ESM.Modeling}}:
\preformatted{
curves <- ecospat.ESM.responsePlot(ensemble, modeling,
  fixed.var.metric = "median")
head(curves[[1]])
}
The returned tables can also be used to construct custom response plots.
}
\author{
Frank Breiner \email{frank.breiner@unil.ch},
with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
}
\references{
Elith, J., Ferrier, S., Huettmann, F. & Leathwick, J. R. (2005). The evaluation strip: A new and robust method for plotting predicted responses from species distribution models. \emph{Ecological Modelling}, \bold{186}, 280--289. \doi{10.1016/j.ecolmodel.2004.12.007}
  }

\seealso{
\code{\link{ecospat.ESM.Modeling}},
\code{\link{ecospat.ESM.EnsembleModeling}},
\code{\link{ecospat.ESM.VarContrib}},
\code{\link{ecospat.ESM.EnsembleProjection}}
}
