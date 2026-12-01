\name{ecospat.ESM.EnsembleProjection}
\alias{ecospat.ESM.EnsembleProjection}

\title{Combine Projected Bivariate Models into Ensembles of Small Models}
\description{
Combines projected bivariate predictions using the previously calculated
ensemble weights, for tabular or spatial predictions in new environments.
}
\usage{
    ecospat.ESM.EnsembleProjection( ESM.prediction.output,
                                    ESM.EnsembleModeling.output,
                                    chosen.models = 'all')
}
\arguments{
    \item{ESM.prediction.output}{A projection result list returned by \code{\link[ecospat]{ecospat.ESM.Projection}}.}
    \item{ESM.EnsembleModeling.output}{The corresponding ensemble result list returned by \code{\link[ecospat]{ecospat.ESM.EnsembleModeling}}.}
     \item{chosen.models}{Distinct algorithms available in both input results,
for example \code{c("GLM", "GBM")}, or \code{"all"} (the default) to
project all algorithms selected by ensemble modeling.}
}

\details{
Use this function after \code{\link{ecospat.ESM.Projection}}, with the
corresponding result from \code{\link{ecospat.ESM.EnsembleModeling}}.
Bivariate projections are derived from models fitted to all observations
(\code{Full}); their weights are derived from evaluation runs. No new
models are fitted and no new evaluation weights are calculated.

\strong{Aggregation:} within each selected algorithm, projected members
are combined by their finite positive weights. If more than one algorithm
is selected and algorithm-level weights are available, a final
\code{EF} ensemble is calculated using the finite positive algorithm
weights. Selected algorithms with zero algorithm-level weight can still
have their own algorithm-level prediction, but do not contribute to
\code{EF}. At each row or raster cell, weights are renormalized over
available predictions; locations with no eligible predictions remain
missing. Thus missing environmental data need not mask an ensemble
prediction if other eligible pairs can predict the location.

\strong{Member availability:} predictions are matched to weights by
algorithm and original predictor-pair identity, not by their position.
All positive-weight bivariate members for the selected algorithms must
be available as prediction objects or, for older path-only results,
readable files. Missing, duplicate or invalid required members cause an
error; unused or zero-weight members are not required. Native projection
metadata also checks observation identities, tabular missingness against
the required-predictor mask, and raster geometry. A member may have
missing predictions at individual locations without being unavailable as
a whole.

Member predictions are rounded to the 0--1000 scale; weighted means can
retain fractional values on that scale. Divide the returned predictions
by 1,000 to obtain probabilities on the 0--1 scale.
}
\value{
A data frame or \code{SpatRaster} with one column or layer per selected
algorithm and, for mixed ensembles with algorithm weights, an additional
\code{EF} ensemble. Predictions use the 0--1000 scale and may contain
fractional values. A single-algorithm raster has one prediction layer;
its name need not be the algorithm name. Floating-point raster storage
can introduce small precision differences.
}
\section{Files and side effects}{
Uses returned \code{member.predictions} from
\code{\link{ecospat.ESM.Projection}}, without requiring file exports.
Older projection objects lacking \code{member.predictions} use referenced
member files, which must be retained. Final ensemble results are not
automatically saved. Use \code{saveRDS} for tabular results and
\code{terra::writeRaster} for raster predictions that must remain available
across sessions.
}
\section{Example workflow}{
After running the example in \code{\link{ecospat.ESM.Modeling}}, the
following returns predicted probabilities at the observation sites
without creating output files:
\preformatted{
members <- ecospat.ESM.Projection(modeling, species_data$predictors)
predictions <- ecospat.ESM.EnsembleProjection(members, ensemble)
head(predictions / 1000)
}
Use a named environmental \code{SpatRaster} in the first projection call
to obtain a spatial ensemble prediction.
}
\author{
Frank Breiner \email{frank.breiner@wsl.ch},
with contributions from Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
}
\references{

Lomba, A., L. Pellissier, C.F. Randin, J. Vicente, F. Moreira, J. Honrado and A. Guisan. 2010. Overcoming the rare species modelling paradox: A novel hierarchical framework applied to an Iberian endemic plant. \emph{Biological Conservation}, \bold{143},2647-2657.

Breiner F.T., A. Guisan, A. Bergamini and M.P. Nobis. 2015. Overcoming limitations of modelling rare species by using ensembles of small models. \emph{Methods in Ecology and Evolution}, \bold{6},1210-1218.

Breiner F.T., Nobis M.P., Bergamini A., Guisan A. 2018. Optimizing ensembles of small models for predicting the distribution of species with few occurrences. \emph{Methods in Ecology and Evolution}. \doi{10.1111/2041-210X.12957}
}

\seealso{
\code{\link{ecospat.ESM.Modeling}},
\code{\link{ecospat.ESM.Projection}},
\code{\link{ecospat.ESM.EnsembleModeling}},
\code{\link{ecospat.ESM.threshold}}
}
