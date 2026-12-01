\name{ecospat.recstrat_regl}
\alias{ecospat.recstrat_regl}

\title{
  Stratified sampling with equal class quotas
}
\description{
  This function randomly takes an equal number of samples per class in the stratification layer. 
}
\usage{
  ecospat.recstrat_regl(in_grid, sample_no)
}
\arguments{
  \item{in_grid}{
    The stratification grid (SpatRaster) to be sampled.
  }
  \item{sample_no}{
    Requested total number of sample cells; rounding and per-class availability can change the returned total.
  }
}
\details{
  The number of classes in the stratification layer is determined automatically from the integer input map. 
  If the number of pixels in a class is higher than the number of samples, 
  then a random selection without replacement is performed,
  otherwise all pixels of that class are selected.
}
\value{
  Returns a matrix with the selected cells, their coordinates and their strata.
}
\author{
Achilleas Psomas \email{achilleas.psomas@wsl.ch} and Niklaus E. Zimmermann \email{niklaus.zimmermann@wsl.ch},
with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
}

\seealso{
  \code{\link{ecospat.recstrat_prop}}
  \code{\link{ecospat.rcls.grd}}
}
\examples{
# Two synthetic gradients on the same small grid.
climate <- terra::rast(nrows = 12, ncols = 12, nlyrs = 2,
                       xmin = 0, xmax = 12, ymin = 0, ymax = 12,
                       crs = "EPSG:2056")
terra::values(climate) <- cbind(rep((1:12)^2, 12), rep(1:12, each = 12))
names(climate) <- c("gradient", "trend")
class.x <- ecospat.rcls.grd(climate[[1]], 3)
class.y <- ecospat.rcls.grd(climate[[2]], 3)
strata <- 10 * class.x + class.y

set.seed(4827)
# The returned count depends on the existing per-stratum quotas.
samples <- ecospat.recstrat_regl(strata, 30)
terra::plot(strata)
points(samples[, "x"], samples[, "y"], pch = 16, cex = 0.6,
       col = samples[, "class"])
}
