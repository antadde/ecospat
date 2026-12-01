\name{ecospat.recstrat_prop}
\alias{ecospat.recstrat_prop}

\title{
  Ecologically stratified sampling with size-dependent quotas
}
\description{
  Samples cells within strata using logarithmic class-size-dependent quotas.
}
\usage{
  ecospat.recstrat_prop(in_grid, sample_no)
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
Classes are identified from the integer stratification raster. Let \eqn{n_j} be
the number of valid cells in class \eqn{j}, \eqn{L} the largest class size,
\eqn{N} the total number of valid cells and \eqn{s} the requested sample count.
The quota calculation is
\deqn{q = \mathrm{round}(L s / N)}
\deqn{q_j = \mathrm{ceiling}(\log(n_j) / \log(L) \; q).}
Zero quotas are skipped; positive quotas are capped at the number of available
cells in the class. Cells are sampled without replacement within each class.
Allocation is not simply proportional to class size, and the returned total
need not equal \code{sample_no}.

The logarithmic denominator requires \eqn{L > 1}. When all strata contain one
cell, the formula is undefined and the current implementation does not robustly
support that case. A valid empty result is also not guaranteed if every quota
is zero.
}
\value{
  Returns a dataframe with the selected cells, their coordinates and their strata.
}
\author{
Achilleas Psomas \email{achilleas.psomas@wsl.ch} and Niklaus E. Zimmermann \email{niklaus.zimmermann@wsl.ch},
with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
}

\seealso{
  \code{\link{ecospat.recstrat_regl}}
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
samples <- ecospat.recstrat_prop(strata, 30)
terra::plot(strata)
points(samples[, "x"], samples[, "y"], pch = 16, cex = 0.6,
       col = samples[, "class"])
}
