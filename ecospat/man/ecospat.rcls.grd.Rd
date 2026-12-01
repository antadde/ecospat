\name{ecospat.rcls.grd}
\alias{ecospat.rcls.grd}

\title{Reclassify a raster into equal-width classes}

\description{Function for reclassifying grid files to get a combined stratification from more than one grid}

\usage{ecospat.rcls.grd(in_grid,no.classes)
}
\arguments{
    \item{in_grid}{A SpatRaster to be reclassified.}
    \item{no.classes}{The number of desired new classes.}
}
\details{
This function reclassifies the input grid into a number of new classes that the user defines. The boundaries of each class are decided automatically by splitting the range of values of the input grid into the user defined number of classes.
}

\value{
Returns a reclassified SpatRaster object
}
\author{
Achilleas Psomas \email{achilleas.psomas@wsl.ch} and Niklaus E. Zimmermann \email{niklaus.zimmermann@wsl.ch},
with contributions from Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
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

terra::hist(strata, breaks = 30, col = "grey")
terra::plot(strata, col = rev(rainbow(9)), main = "Stratified map")
}
