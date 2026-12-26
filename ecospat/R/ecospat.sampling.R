# @ ecospat.rcls.grd This function was written by Achilleas Psomas for reclassifying grids
# The purpose is to get a combined statification from more than one grid
# written by achilleas.psomas@wsl.ch
# adapted by Flavien Collart

### THIS FUNCTION REQUIRES THAT THE PACKAGE 'classInt' is installed

#' @name rcls_grd
#' @usage rcls_grd(in_grid, no.classes)
#'
#' ecospat.rcls.grd(in_grid, no.classes)
#' @title Reclassify a raster into equal-width classes
#' @description Function for reclassifying grid files to get a combined stratification from more than one grid
#' @param in_grid A SpatRaster to be reclassified.
#' @param no.classes The number of desired new classes.
#' @details This function reclassifies the input grid into a number of new classes that the user defines. The boundaries of each class are decided automatically by splitting the range of values of the input grid into the user defined number of classes.
#' @returns Returns a reclassified SpatRaster object
#' @author Achilleas Psomas \email{achilleas.psomas@wsl.ch} and Niklaus E. Zimmermann \email{niklaus.zimmermann@wsl.ch},
#' with contributions from Flavien Collart and Antoine Adde \email{antoine.adde@unil.ch}.
#' @examples # Two synthetic gradients on the same small grid.
#' climate <- terra::rast(nrows = 12, ncols = 12, nlyrs = 2,
#'                        xmin = 0, xmax = 12, ymin = 0, ymax = 12,
#'                        crs = "EPSG:2056")
#' terra::values(climate) <- cbind(rep((1:12)^2, 12), rep(1:12, each = 12))
#' names(climate) <- c("gradient", "trend")
#' class.x <- rcls_grd(climate[[1]], 3)
#' class.y <- rcls_grd(climate[[2]], 3)
#' strata <- 10 * class.x + class.y
#'
#' terra::hist(strata, breaks = 30, col = "grey")
#' terra::plot(strata, col = rev(rainbow(9)), main = "Stratified map")
#' @export ecospat.rcls.grd
ecospat.rcls.grd <- function(in_grid, no.classes) {
  new_classes <- classInt::classIntervals(na.omit(terra::values(in_grid)), no.classes, style = "equal")
  # new_classes <-classIntervals(getValues(in_grid), no.classes , style = 'sd')
  new_classes_breaks <- new_classes$brks
  new_classes_limits <- matrix(ncol = 3, nrow = no.classes)
  classes <- 1:no.classes
  for (i in 1:no.classes) {
    new_classes_limits[i, 1] <- new_classes_breaks[i]
    new_classes_limits[i, 2] <- new_classes_breaks[i + 1]
    new_classes_limits[i, 3] <- classes[i]
  }
  in_grid_reclass <- terra::classify(in_grid, new_classes_limits, include.lowest = TRUE)
  return(in_grid_reclass)
}


# ---------------------------------------------------------------------------#
# @ ecospat.recstrat_prop                                                    #
# Purpose: Random Ecologically Stratified Sampling of propotional numbers    #
# Authors: Achilleas Psomas, Niklaus E. Zimmermann                           #
# Date:    23.9.2009                                                   	     #
# Contact: achilleas.psomas(at)wsl.ch, nez(at)wsl.ch                   	     #
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -  	     #
# This function randomly collects a user-defined total number of samples     #
# from the stratification layer. The number of samples per class             #
# are determined proportional to the abundance of each class.                #
# The number of classes in the stratification layer are determined 	         #
# automatically from the integer input map.                                  #
# If the proportion of samples for a certain class is below 1 then no        #
# samples are collected for this class.                                      #
# REQUIRED INPUT:                                                      	     #
#   in_grid   = The stratification grid to be sampled                        #
#   sample_no = The total number of pixels to be sampled                     #
# ---------------------------------------------------------------------------#

#' @name recstrat_prop
#' @usage recstrat_prop(in_grid, sample_no)
#'
#' ecospat.recstrat_prop(in_grid, sample_no)
#' @title Ecologically stratified sampling with size-dependent quotas
#' @description Samples cells within strata using logarithmic class-size-dependent quotas.
#' @param in_grid The stratification grid (SpatRaster) to be sampled.
#' @param sample_no Requested total number of sample cells; rounding and per-class availability can change the returned total.
#' @details Classes are identified from the integer stratification raster. Let \eqn{n_j} be
#' the number of valid cells in class \eqn{j}, \eqn{L} the largest class size,
#' \eqn{N} the total number of valid cells and \eqn{s} the requested sample count.
#' The quota calculation is
#' \deqn{q = \mathrm{round}(L s / N)}
#' \deqn{q_j = \mathrm{ceiling}(\log(n_j) / \log(L) \; q).}
#' Zero quotas are skipped; positive quotas are capped at the number of available
#' cells in the class. Cells are sampled without replacement within each class.
#' Allocation is not simply proportional to class size, and the returned total
#' need not equal \code{sample_no}.
#'
#' The logarithmic denominator requires \eqn{L > 1}. When all strata contain one
#' cell, the formula is undefined and the current implementation does not robustly
#' support that case. A valid empty result is also not guaranteed if every quota
#' is zero.
#' @returns Returns a dataframe with the selected cells, their coordinates and their strata.
#' @author Achilleas Psomas \email{achilleas.psomas@wsl.ch} and Niklaus E. Zimmermann \email{niklaus.zimmermann@wsl.ch},
#' with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
#' @seealso \code{\link{recstrat_regl}}
#'   \code{\link{rcls_grd}}
#' @examples # Two synthetic gradients on the same small grid.
#' climate <- terra::rast(nrows = 12, ncols = 12, nlyrs = 2,
#'                        xmin = 0, xmax = 12, ymin = 0, ymax = 12,
#'                        crs = "EPSG:2056")
#' terra::values(climate) <- cbind(rep((1:12)^2, 12), rep(1:12, each = 12))
#' names(climate) <- c("gradient", "trend")
#' class.x <- rcls_grd(climate[[1]], 3)
#' class.y <- rcls_grd(climate[[2]], 3)
#' strata <- 10 * class.x + class.y
#'
#' set.seed(4827)
#' # The returned count depends on the existing per-stratum quotas.
#' samples <- recstrat_prop(strata, 30)
#' terra::plot(strata)
#' points(samples[, "x"], samples[, "y"], pch = 16, cex = 0.6,
#'        col = samples[, "class"])
#' @export ecospat.recstrat_prop
ecospat.recstrat_prop <- function(in_grid, sample_no) {
  strata <- as.numeric(na.omit(unique(terra::values(in_grid))))
  strata_no <- length(strata)
  in_grid_SPixels <- terra::as.points(in_grid)
  total_pixels <- nrow(in_grid_SPixels)

  strata_stats <- table(in_grid_SPixels[[1]])

  strata_stats_sorted <- as.data.frame(sort(strata_stats, decreasing = TRUE))
  pixels_largest_strata <- max(strata_stats_sorted$Freq)
  proportion_largest_strata <- round((pixels_largest_strata * sample_no)/total_pixels)

  result_list <- list()
  for (j in 1:length(strata)) {
    grid_sel <- in_grid_SPixels[in_grid_SPixels[[1]] == strata[j], ]
    proportion <- ceiling(log(nrow(grid_sel))/log(pixels_largest_strata) * proportion_largest_strata)
    if(proportion==0){ ##Avoid Warnings
      next
    }
    optimal_samples_per_class <- ifelse(proportion < nrow(grid_sel), proportion, nrow(grid_sel))
    sp_points <- grid_sel[sample(1:nrow(grid_sel), optimal_samples_per_class, replace = FALSE), ]
    sample_points <- cbind(terra::crds(sp_points), class = strata[j])
    result_list[[j]] <- sample_points
  }
  result <- data.frame(do.call("rbind", result_list))
  names(result) <- c("x", "y", "class")
  return(result)
}


  # -------------------------------------------------------------------- #
  # @ recstrat_equal                                                     #
  # Purpose: Random Ecologically Stratified Sampling of equal numbers    #
  # Authors: Achilleas Psomas, Niklaus E. Zimmermann                     #
  # Date:    23.9.2009                                                   #
  # Contact: achilleas.psomas(at)wsl.ch, nez(at)wsl.ch                   #
  # - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -  #
  # This function randomly takes an equal number of samples per class    #
  # in the stratification layer. The number of classes in the stratifi-  #
  # cation layer is determined automatically from the integer input map. #
  # If the number of pixels in a class is higher than the number of sam- #
  # ples, then  a random selection without re-substitution is performed, #
  # otherwise all pixels of that class are selected.                     #
  # REQUIRED INPUT:                                                      #
  #   in_grid   = The stratification grid to be sampled                  #
  #   sample_no = The total number of pixels to be sampled               #
  # -------------------------------------------------------------------- #

#' @name recstrat_regl
#' @usage recstrat_regl(in_grid, sample_no)
#'
#' ecospat.recstrat_regl(in_grid, sample_no)
#' @title Stratified sampling with equal class quotas
#' @description This function randomly takes an equal number of samples per class in the stratification layer.
#' @param in_grid The stratification grid (SpatRaster) to be sampled.
#' @param sample_no Requested total number of sample cells; rounding and per-class availability can change the returned total.
#' @details The number of classes in the stratification layer is determined automatically from the integer input map.
#'   If the number of pixels in a class is higher than the number of samples,
#'   then a random selection without replacement is performed,
#'   otherwise all pixels of that class are selected.
#' @returns Returns a matrix with the selected cells, their coordinates and their strata.
#' @author Achilleas Psomas \email{achilleas.psomas@wsl.ch} and Niklaus E. Zimmermann \email{niklaus.zimmermann@wsl.ch},
#' with contributions from Antoine Adde \email{antoine.adde@unil.ch}.
#' @seealso \code{\link{recstrat_prop}}
#'   \code{\link{rcls_grd}}
#' @examples # Two synthetic gradients on the same small grid.
#' climate <- terra::rast(nrows = 12, ncols = 12, nlyrs = 2,
#'                        xmin = 0, xmax = 12, ymin = 0, ymax = 12,
#'                        crs = "EPSG:2056")
#' terra::values(climate) <- cbind(rep((1:12)^2, 12), rep(1:12, each = 12))
#' names(climate) <- c("gradient", "trend")
#' class.x <- rcls_grd(climate[[1]], 3)
#' class.y <- rcls_grd(climate[[2]], 3)
#' strata <- 10 * class.x + class.y
#'
#' set.seed(4827)
#' # The returned count depends on the existing per-stratum quotas.
#' samples <- recstrat_regl(strata, 30)
#' terra::plot(strata)
#' points(samples[, "x"], samples[, "y"], pch = 16, cex = 0.6,
#'        col = samples[, "class"])
#' @export ecospat.recstrat_regl
ecospat.recstrat_regl <- function(in_grid, sample_no) {
  strata <- as.numeric(na.omit(unique(terra::values(in_grid))))
  strata_no <- length(strata)
  if (sample_no < strata_no) {
    stop("Stoping Execution: The number of samples is lower the total number of unique classes")
  } else {
    samples_per_class <- round(sample_no/strata_no)
  }

  in_grid_SPixels <-  terra::as.points(in_grid)

  result_list <- list()
  for (j in 1:length(strata)) {
    grid_sel <- in_grid_SPixels[in_grid_SPixels[[1]] == strata[j], ]
    lon <- nrow(grid_sel)
    optimal_samples_per_class <- ifelse(lon > samples_per_class, samples_per_class,
      lon)
    sp_points <- grid_sel[sample(1:nrow(grid_sel), optimal_samples_per_class, replace = FALSE), ]
    result_list[[j]] <- cbind(terra::crds(sp_points), class = strata[j])
  }
  result <- do.call("rbind", result_list)
  names(result) <- c("x", "y", "class")
  return(result)
}
