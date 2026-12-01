\name{ecospat.ESM.Projection}
\alias{ecospat.ESM.Projection}

\title{Project Bivariate Models onto New Environments}
\description{
Projects fitted bivariate models onto new environmental observations or
rasters for ensembles of small models (ESMs).
}
\usage{
    ecospat.ESM.Projection(ESM.modeling.output,
                           new.env,
                           name.env = NULL,
                           models = NULL,
                           parallel = FALSE,
                           cleanup = FALSE)
}
\arguments{
    \item{ESM.modeling.output}{A fitted-model list returned by \code{\link{ecospat.ESM.Modeling}}.}
    \item{new.env}{Projection predictors as a numeric \code{data.frame},
\code{matrix} or \code{SpatRaster}. Column or layer names must include
all predictors in the fitted pairs. Required raster layer names must
be unique. Predictor order need not match the fitting data.
Missing values are allowed; required tabular predictors must not
contain infinite values.}
    \item{name.env}{Environment identifier, for example \code{"current"} or
\code{"future"}. \code{NULL} uses \code{"projection"}. If exporting
multiple projections to the same directory, use distinct names.}
    \item{models}{One or more distinct fitted algorithms from \code{GLM}, \code{GAM}, \code{RF} and \code{GBM}. \code{NULL} selects all fitted algorithms.}
    \item{parallel}{Logical; must be \code{FALSE}. Projection is sequential.}
    \item{cleanup}{Retained for compatibility; must be \code{FALSE}.}
}
\details{
Projection uses only the models fitted to all observations (\code{Full})
by \code{\link{ecospat.ESM.Modeling}}, not the models fitted to calibration
subsets. It predicts each available bivariate member of the requested
algorithms, without weighting or combining the predictions. Use
\code{\link{ecospat.ESM.EnsembleProjection}} afterwards with the matching
ensemble weights.

The required predictors must have the same meaning and units as in the
fitting data. Each member selects its two predictors by name.
Missing values in either predictor give missing member predictions,
independently of the values in unrelated predictors.

Member predictions are probabilities multiplied by 1,000 and rounded.
GLM and GAM use fitted response probabilities, including null-deviance
fits; RF and GBM use the fitting-specific prediction settings described
in \code{\link{ecospat.ESM.Modeling}}. Raster prediction uses terra's block
processing and preserves extent, resolution, coordinate reference system
and cell order.

At least one member must be projectable. Unavailable Full models and
projection failures are recorded in the \code{native.projection}
attribute. A member must return one finite probability between 0 and 1
for each row or raster cell with both required predictors available.
Each selected positive-weight member must be recoverable when constructing
the final ensemble; failure of an excluded member need not prevent
ensemble projection.
}
\value{
A list for use with \code{\link{ecospat.ESM.EnsembleProjection}}, containing:
\item{member.predictions}{Named list of member predictions on the rounded
0--1000 scale, indexed by algorithm and original pair identity (e.g.,
\code{GLM.ESM.BIOMOD.1}). Elements are named numeric vectors for tabular
inputs or single-layer \code{SpatRaster} objects for raster inputs.
Ensemble projection uses these values directly.}
\item{pred.biva}{Paths to the bivariate predictions: GeoTIFF files for raster
inputs, or RData files containing named \code{map} vectors for tabular inputs.
Empty when no export directory is requested.}
\item{proj.name, name.env}{The projection identifier and environment name.}
\item{modeling.id, models, which.biva}{The modeling identifier, projected
algorithms and selected predictor-pair indices.}
\item{NbRunEval}{The number of evaluation runs in the modeling result.}
\item{new.env.raster}{Whether the projection uses raster predictors.}
\item{wd}{The export directory, or \code{NULL} when no exports are requested.}
The \code{native.projection} attribute records observation identities
or raster geometry, unavailable members, and rows with missing required
predictors in tabular projections.
}
\section{Files and side effects}{
By default, no persistent files are created. Raster predictions may use
temporary backing files managed by terra.

If \code{outdir} was supplied to \code{ecospat.ESM.Modeling}, member
predictions are also saved as GeoTIFFs (rasters) or RData files containing
named \code{map} vectors (tabular predictions); paths are returned in
\code{pred.biva}. Raster projection metadata is saved in
\code{ESM_Projections.<name>.<id>.out}, an RData-format archive
containing file references rather than the returned raster objects.
Tabular metadata is returned only. Existing files of the same name are
overwritten. These exports are optional, not required for the default
projection workflow.

Use \code{saveRDS} to retain returned tabular predictions across sessions,
or \code{terra::writeRaster} to save durable raster outputs.
}
\section{Example workflow}{
After running the example in \code{\link{ecospat.ESM.Modeling}}, project the
Full models at the observation sites:
\preformatted{
members <- ecospat.ESM.Projection(modeling, species_data$predictors)
head(members$member.predictions[[1]] / 1000)
}
For a spatial projection, supply a \code{SpatRaster} with the required named
predictor layers instead of the predictor table. Combine either type of
projection using \code{\link{ecospat.ESM.EnsembleProjection}}.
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
\code{\link{ecospat.ESM.Modeling}},
\code{\link{ecospat.ESM.EnsembleModeling}},
\code{\link{ecospat.ESM.EnsembleProjection}}
}
